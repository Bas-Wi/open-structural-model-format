"""Connectors of the component based finite element method (CBFEM): welds and bolts as springs.

A Spring (its Property or the element row with `dofs`) with the extension `osmf_solver.connector` gets a law for its
three translations from this module; its rotations keep their DOF Behaviours. The spring axes are those of the
element (`x_axis`, `y_axis`, else along the spring).

weld  { "type": "weld", "f_w": f_u / (beta_w gamma_M2) in Pa, "throat": a, "length": l, "k": [kx, ky, kz],
        "hardening": h / k (default 1e-4), "strain_limit": 0.05 }
      x is along the weld line. Elastic-plastic with the directional method of EN 1993-1-8 4.5.3.2 as yield
      condition on the forces: 3 fx^2 + 2 fy^2 + 2 fz^2 <= (f_w a l)^2. For a fillet weld at 45 degrees the
      transverse forces give sigma_perp = tau_perp = F / (a l sqrt 2) whatever their direction, the longitudinal
      force tau_par = F / (a l). Associated flow; the equivalent plastic strain is the plastic work over (f_w a l a).

bolt  { "type": "bolt", "F_t_Rd", "F_v_Rd", "k_t", "k_v", "c1", "c2", optional "F_v_lim", "F_b_Rd", "B_p_Rd",
        "F_s_Rd", "F_p_C" }
      x is the bolt axis. Tension only (compression goes through the plates in contact): linear up to
      F_t,el = F_t,Rd / (c1 c2 - c1 + 1), then the slope c1 k_t up to F_t,Rd at c2 u_el (Fig. 3.5.1 of the
      IDEA StatiCa verification book, after ISO 898-1). Shear on the resultant of y and z: linear up to
      2/3 F_v,lim, then up to F_v,lim at three times the elastic deformation (Wald et al. 2002); F_v,lim is F_v,Rd unless
      given lower (bearing). With F_s_Rd (a
      preloaded bolt in a slip resistant connection) the shear is stiff up to the slip resistance
      F_s,Rd (F_p,C - 0.8 F_t) / F_p,C and the bolt slides at that force.
      The utilisation is the largest of F_t / F_t,Rd, F_t / B_p,Rd, F_v / F_b,Rd and F_v / F_v,Rd + F_t / (1.4 F_t,Rd)
      (EN 1993-1-8 Table 3.4), or F_v / F_s,Rd for a slip resistant bolt.

Both laws are written as the result `connector_check` (utilisation, plastic strain, axial and shear force).
"""
from __future__ import annotations

import math

import numpy as np


class Weld:
    kind = "weld"

    def __init__(self, c):
        self.Fy = float(c["f_w"]) * float(c["throat"]) * float(c["length"])
        self.a = float(c["throat"])
        self.k = np.array(c["k"], float)
        self.h = float(c.get("hardening", 1e-4))
        self.m = np.array([3.0, 2.0, 2.0])
        self.limit = float(c.get("strain_limit", 0.05))
        self.dp = np.zeros(3)
        self.alpha = 0.0
        self.trial = (self.dp, self.alpha)

    def _q(self, f):
        return math.sqrt(float(self.m @ (f * f)))

    def _return(self, d):
        """Force for total deformation d from the committed state, without storing anything."""
        ftr = self.k * (d - self.dp)
        q = self._q(ftr)
        H = self.h * float(np.mean(self.k)) * self.a       # hardening of F_y per unit of alpha (alpha in m)
        F0 = self.Fy + H * self.alpha
        if q <= F0:
            return ftr, self.dp, self.alpha, False
        # f_i = ftr_i / (1 + mu k_i m_i); find mu with q(f) (1 - H mu) = F0 (dalpha = mu q), by Newton from 0
        km = self.k * self.m
        mu = 0.0
        for _ in range(60):
            den = 1.0 + mu * km
            f = ftr / den
            qf = self._q(f)
            g = qf * (1.0 - H * mu) - F0
            if abs(g) <= 1e-12 * F0:
                break
            dq = -float(self.m @ (f * f * km / den)) / qf
            mu = max(mu - g / (dq * (1.0 - H * mu) - H * qf), 0.5 * mu)
        hi = mu
        f = ftr / (1.0 + hi * km)
        qf = self._q(f)
        dp = self.dp + hi * self.m * f
        return f, dp, self.alpha + hi * qf, True

    def state(self, d, tangent=True):
        f, dp, alpha, plastic = self._return(d)
        self.trial = (dp, alpha)
        if not tangent:
            return f, None
        if not plastic:
            return f, np.diag(self.k)
        K = np.zeros((3, 3))
        h = 1e-7 * max(float(np.abs(d).max()), self.Fy / float(np.min(self.k)))
        for j in range(3):
            e = np.zeros(3)
            e[j] = h
            K[:, j] = (self._return(d + e)[0] - self._return(d - e)[0]) / (2 * h)
        return f, 0.5 * (K + K.T)

    def commit(self):
        self.dp, self.alpha = self.trial

    def reset(self):
        self.dp, self.alpha = np.zeros(3), 0.0
        self.trial = (self.dp, self.alpha)

    def check(self, f):
        """(stress utilisation of the throat, equivalent plastic strain)"""
        return self._q(f) / self.Fy, self.trial[1] / self.a

    def ratio(self, f):
        """Ratio to the limit of the weld: its plastic strain against the strain limit (the stresses redistribute)."""
        return self.trial[1] / self.a / self.limit


class Bolt:
    kind = "bolt"

    def __init__(self, c):
        self.c = c
        self.FtRd = float(c["F_t_Rd"])
        self.FvRd = float(c["F_v_Rd"])
        self.Fvlim = float(c.get("F_v_lim", self.FvRd))            # plateau of the shear law (bearing, if lower)
        self.kt = float(c["k_t"])
        self.kv = float(c["k_v"])
        c1, c2 = float(c.get("c1", 0.03)), float(c.get("c2", 9.5))
        self.Ftel = self.FtRd / (c1 * c2 - c1 + 1.0)
        self.uel = self.Ftel / self.kt
        self.utRd = c2 * self.uel
        self.kt2 = c1 * self.kt
        self.FbRd = c.get("F_b_Rd")
        self.BpRd = c.get("B_p_Rd")
        self.FsRd = c.get("F_s_Rd")
        self.FpC = c.get("F_p_C")
        self.trial = None

    def _tension(self, d):
        if d <= 0:
            return 0.0, 0.0
        if d <= self.uel:
            return self.kt * d, self.kt
        if d <= self.utRd:
            return self.Ftel + self.kt2 * (d - self.uel), self.kt2
        return self.FtRd + 1e-4 * self.kt * (d - self.utRd), 1e-4 * self.kt

    def _shear(self, s, Ft):
        if self.FsRd is not None:
            lim = float(self.FsRd) * max(0.0, (float(self.FpC) - 0.8 * Ft) / float(self.FpC)) if self.FpC else float(self.FsRd)
            k = self.kv
            if k * s <= lim:
                return k * s, k, 0.0
            return lim + 1e-4 * k * (s - lim / k), 1e-4 * k, -0.8 * float(self.FsRd) / float(self.FpC) if self.FpC and lim > 0 else 0.0
        Fel = 2.0 / 3.0 * self.Fvlim
        de = Fel / self.kv
        if s <= de:
            return self.kv * s, self.kv, 0.0
        ks = (self.Fvlim - Fel) / (2 * de)
        if s <= 3 * de:
            return Fel + ks * (s - de), ks, 0.0
        return self.Fvlim + 1e-4 * self.kv * (s - 3 * de), 1e-4 * self.kv, 0.0

    def state(self, d, tangent=True):
        Ft, kt = self._tension(d[0])
        s = float(np.hypot(d[1], d[2]))
        Fs, ks, dFs_dFt = self._shear(s, Ft)
        f = np.array([Ft, 0.0, 0.0])
        K = np.zeros((3, 3))
        K[0, 0] = kt
        if s > 1e-14:
            n = np.array([d[1], d[2]]) / s
            f[1:] = Fs * n
            K[1:, 1:] = ks * np.outer(n, n) + (Fs / s) * (np.eye(2) - np.outer(n, n))
            K[1:, 0] = dFs_dFt * kt * n
        else:
            K[1, 1] = K[2, 2] = ks
        return f, (K if tangent else None)

    def commit(self):
        pass

    def reset(self):
        pass

    def check(self, f):
        Ft, Fv = max(f[0], 0.0), float(np.hypot(f[1], f[2]))
        if self.FsRd is not None:
            lim = float(self.FsRd) * max(0.0, (float(self.FpC) - 0.8 * Ft) / float(self.FpC)) if self.FpC else float(self.FsRd)
            u = [Fv / lim if lim > 0 else math.inf, Ft / self.FtRd]
        else:
            u = [Ft / self.FtRd, Fv / self.FvRd + Ft / (1.4 * self.FtRd)]
        if self.FbRd:
            u.append(Fv / float(self.FbRd))
        if self.BpRd:
            u.append(Ft / float(self.BpRd))
        return max(u), 0.0

    def ratio(self, f):
        return self.check(f)[0]


def make(c):
    t = c.get("type")
    if t == "weld":
        return Weld(c)
    if t == "bolt":
        return Bolt(c)
    raise ValueError(f"connector type {t!r}")
