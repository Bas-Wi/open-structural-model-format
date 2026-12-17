"""Reinforced and prestressed concrete cross-section in bending with normal force (EN 1992-1-1:2004).

A building block for design checks, not part of an Analysis Type: plane sections, concrete without tension, the
parabola-rectangle diagram of 3.1.7 for concrete and a bilinear diagram with a horizontal top branch for steel
(3.2.7 (2) b). Units: m, N, Pa. z is measured upwards from any reference level; a positive moment compresses
the top; strain and stress are positive in tension; N is positive in tension.

    sec = Section.rectangle(b=0.3, h=0.5, fck=30e6)
    sec.bar(z=0.05, area=1.2e-3, fyk=500e6)
    M = sec.ultimate_moment(N=0.0)
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import brentq


def concrete_law(fck, gamma_c=1.5, alpha_cc=1.0):
    """(fcd, eps_c2, eps_cu2, n) of table 3.1; strains as positive numbers."""
    f = fck / 1e6
    if f <= 50:
        ec2, ecu2, n = 2.0e-3, 3.5e-3, 2.0
    else:
        ec2 = (2.0 + 0.085 * (f - 50) ** 0.53) * 1e-3
        ecu2 = (2.6 + 35 * ((90 - f) / 100) ** 4) * 1e-3
        n = 1.4 + 23.4 * ((90 - f) / 100) ** 4
    return alpha_cc * fck / gamma_c, ec2, ecu2, n


@dataclass
class Section:
    z: np.ndarray                 # edges of the concrete strips, ascending
    b: np.ndarray                 # width at the edges
    fck: float
    gamma_c: float = 1.5
    alpha_cc: float = 1.0
    bars: list = field(default_factory=list)      # (z, area, Es, fyd, prestrain)

    @classmethod
    def rectangle(cls, b, h, fck, **kw):
        return cls(np.array([0.0, h]), np.array([b, b]), fck, **kw)

    @classmethod
    def strips(cls, z, b, fck, **kw):
        """Any section symmetric about the z axis: widths b at the levels z (linear in between)."""
        return cls(np.asarray(z, float), np.asarray(b, float), fck, **kw)

    def bar(self, z, area, fyk=500e6, Es=200e9, gamma_s=1.15, prestrain=0.0):
        """Reinforcement, or a tendon with `prestrain` (its strain at zero concrete strain) and fyk = fp0,1k."""
        self.bars.append((z, area, Es, fyk / gamma_s, prestrain))
        return self

    # ------------------------------------------------------------------ stresses
    def sigma_c(self, eps):
        fcd, ec2, ecu2, n = concrete_law(self.fck, self.gamma_c, self.alpha_cc)
        e = np.clip(-np.asarray(eps, float), 0.0, None)          # compression as a positive strain
        return -fcd * np.where(e < ec2, 1 - (1 - np.minimum(e, ec2) / ec2) ** n, 1.0)

    def forces(self, eps0, kappa, zref=None, n_gauss=24):
        """(N, M) for the strain eps(z) = eps0 - kappa (z - zref); M about zref (default mid-height)."""
        zref = 0.5 * (self.z[0] + self.z[-1]) if zref is None else zref
        xg, wg = np.polynomial.legendre.leggauss(n_gauss)
        N = M = 0.0
        # split every strip at the neutral axis and at the end of the parabola, so that Gauss is exact enough
        _, ec2, _, _ = concrete_law(self.fck, self.gamma_c, self.alpha_cc)
        cuts = []
        if abs(kappa) > 1e-14:
            cuts = [zref + eps0 / kappa, zref + (eps0 + ec2) / kappa]
        for za, zb, ba, bb in zip(self.z[:-1], self.z[1:], self.b[:-1], self.b[1:]):
            edges = sorted({za, zb} | {c for c in cuts if za < c < zb})
            for a, c in zip(edges[:-1], edges[1:]):
                zz = 0.5 * (a + c) + 0.5 * (c - a) * xg
                w = 0.5 * (c - a) * wg
                width = ba + (bb - ba) * (zz - za) / (zb - za)
                s = self.sigma_c(eps0 - kappa * (zz - zref))
                N += float((w * width * s).sum())
                M += float((w * width * s * -(zz - zref)).sum())
        for z, area, Es, fyd, pre in self.bars:
            s = float(np.clip(Es * (eps0 - kappa * (z - zref) + pre), -fyd, fyd))
            N += area * s
            M += area * s * -(z - zref)
        return N, M

    # ------------------------------------------------------------------ analyses
    def moment_curvature(self, N, kappas, zref=None):
        """M for each curvature at the normal force N."""
        h = self.z[-1] - self.z[0]
        out = []
        for k in kappas:
            f = lambda e0: self.forces(e0, k, zref)[0] - N
            e0 = brentq(f, -0.02 - abs(k) * h, 0.2 + abs(k) * h, xtol=1e-14)
            out.append(self.forces(e0, k, zref)[1])
        return np.array(out)

    def ultimate_moment(self, N=0.0, zref=None, details=False):
        """Bending resistance with the top fibre at eps_cu2 (sagging). Returns M_Rd, or (M_Rd, x, kappa)."""
        _, _, ecu2, _ = concrete_law(self.fck, self.gamma_c, self.alpha_cc)
        zref = 0.5 * (self.z[0] + self.z[-1]) if zref is None else zref
        top, h = self.z[-1], self.z[-1] - self.z[0]

        def state(x):                     # neutral axis depth x from the top
            kappa = ecu2 / x
            eps0 = -ecu2 + kappa * (top - zref)
            return self.forces(eps0, kappa, zref), kappa
        f = lambda x: state(x)[0][0] - N
        x = brentq(f, 1e-6 * h, 50 * h, xtol=1e-14)
        (_, M), kappa = state(x)
        return (M, x, kappa) if details else M

    def cracked_elastic(self, Ec, zref=None):
        """Neutral axis depth from the top and second moment of area of the cracked section in pure bending,
        with linear concrete in compression (modulus Ec) and no concrete in tension. For a rectangle."""
        b, top = self.b[-1], self.z[-1]
        f = lambda x: b * x * x / 2 - sum(Es / Ec * a * ((top - z) - x) for z, a, Es, _, _ in self.bars)
        x = brentq(f, 1e-9, top - self.z[0])
        I = b * x ** 3 / 3 + sum(Es / Ec * a * ((top - z) - x) ** 2 for z, a, Es, _, _ in self.bars)
        return x, I
