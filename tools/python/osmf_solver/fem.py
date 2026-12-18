"""Finite element system of one OSMF Analysis Model: elements, loads, constraints and assembly."""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp

from .beam import BeamElement, condense, geometric_stiffness, skew
from .package import DOFS
from .sections import active_section, section_properties
from . import warping as wp

DI = {d: i for i, d in enumerate(DOFS)}
FKEYS = ("fx", "fy", "fz", "mx", "my", "mz")


def default_axes(x, rotation=0.0):
    """Local axes by conventions.md §4 [B25]: rows x, y, z."""
    x = x / np.linalg.norm(x)
    Z = np.array([0.0, 0.0, 1.0])
    y = np.cross(Z, x)
    if np.linalg.norm(y) < 1e-6:
        y = np.array([0.0, 1.0, 0.0])
    y /= np.linalg.norm(y)
    z = np.cross(x, y)
    if rotation:
        a = math.radians(rotation)
        y, z = math.cos(a) * y + math.sin(a) * z, -math.sin(a) * y + math.cos(a) * z
    return np.array([x, y, z])


def axes_from(row, fallback=None):
    if "x_axis" in row and "y_axis" in row:
        x = np.array(row["x_axis"], float)
        y = np.array(row["y_axis"], float)
        x /= np.linalg.norm(x)
        y -= (y @ x) * x
        y /= np.linalg.norm(y)
        return np.array([x, y, np.cross(x, y)])
    return fallback if fallback is not None else np.eye(3)


def dof_law(beh, d, k_fixed):
    """Force and tangent of one DOF Behaviour at deformation d (springs.md §4.1)."""
    if beh is None or beh in ("free", "released"):
        return 0.0, 0.0
    if beh in ("fixed", "connected", "coupled"):
        return k_fixed * d, k_fixed
    b = beh["behaviour"]
    if b == "free":
        return 0.0, 0.0
    if b == "fixed":
        return k_fixed * d, k_fixed
    k = beh.get("k", 0.0)
    if b == "linear":
        return k * d, k
    if b == "compression_only":
        return (k * d, k) if d <= 0 else (0.0, 0.0)
    if b == "tension_only":
        return (k * d, k) if d >= 0 else (0.0, 0.0)
    if b == "gap":
        gp, gn = beh.get("gap_pos", 0.0), beh.get("gap_neg", 0.0)
        if d > gp:
            return k * (d - gp), k
        if d <= -gn:
            return k * (d + gn), k
        return 0.0, 0.0
    if b == "elastic_plastic":
        f = k * (d - beh.get("_dp", 0.0))
        yp, yn = beh.get("yield_pos", math.inf), beh.get("yield_neg", math.inf)
        if f > yp:
            return yp, 0.0
        if f < -yn:
            return -yn, 0.0
        return f, k
    if b == "curve":
        pts = beh["_points"]
        xs = [p[0] for p in pts]
        fs = [p[1] for p in pts]
        if d <= xs[0] or d >= xs[-1]:
            i = 0 if d <= xs[0] else len(xs) - 2
            if beh.get("_out_of_range", "hold") == "hold":
                return (fs[0] if d <= xs[0] else fs[-1]), 0.0
        else:
            i = max(j for j in range(len(xs) - 1) if xs[j] <= d)
        s = (fs[i + 1] - fs[i]) / (xs[i + 1] - xs[i])
        return fs[i] + s * (d - xs[i]), s
    raise ValueError(f"DOF behaviour {b!r}")


def is_nonlinear(beh):
    return isinstance(beh, dict) and beh.get("behaviour") not in ("free", "fixed", "linear")


class Beam:
    kind = "beam"

    def __init__(self, sys, row, k):
        pkg, am = sys.pkg, sys.am
        self.row, self.index = row, k
        self.nodes = [am.node_index[u] for u in row["nodes"]]
        self.prop = prop = pkg.obj(row["property"])
        self.mat = mat = pkg.obj(prop["material"])["properties"]
        E = mat["elastic_modulus"]
        G = mat.get("shear_modulus") or E / (2 * (1 + mat["poisson_ratio"]))
        self.E, self.G = E, G
        et = prop["element_type"]
        self.axial_only = et in ("bar", "strut", "tie", "cable")
        self.one_way = {"strut": -1, "tie": 1}.get(et, 0)
        ratio = lambda m: 1.0 if m is None else pkg.obj(m)["properties"]["elastic_modulus"] / E
        states = getattr(pkg, "active_states", ())
        si = section_properties(active_section(pkg.obj(prop["section_i"]), states), sys.warn, ratio)
        sj = section_properties(active_section(pkg.obj(prop["section_j"]), states), sys.warn, ratio) if prop.get("section_j") and prop["section_j"] != prop["section_i"] else None
        self.sec_i, self.sec_j = si, sj
        shear = et == "beam"
        xi, xj = sys.xyz[self.nodes[0]], sys.xyz[self.nodes[1]]
        ax = axes_from(row, None)
        if ax is None or "x_axis" not in row:
            ax = default_axes(xj - xi, prop.get("rotation", 0.0))
        else:   # keep the stored y, but follow the (possibly imperfect) node line
            x = (xj - xi) / np.linalg.norm(xj - xi)
            y = ax[1] - (ax[1] @ x) * x
            y /= np.linalg.norm(y)
            ax = np.array([x, y, np.cross(x, y)])
        oi, oj = prop.get("offset_i") or [0, 0], prop.get("offset_j") or [0, 0]
        # the member axis passes through the Section origin [B23]; the element lies on the centroid
        ci, cj = si.get("centroid") or (0, 0), (sj or si).get("centroid") or (0, 0)
        oi, oj = [oi[0] + ci[0], oi[1] + ci[1]], [oj[0] + cj[0], oj[1] + cj[1]]
        self.o = [oi[0] * ax[1] + oi[1] * ax[2], oj[0] * ax[1] + oj[1] * ax[2]]
        pi, pj = xi + self.o[0], xj + self.o[1]
        self.L_node = np.linalg.norm(xj - xi)
        self.L = L = np.linalg.norm(pj - pi)
        self.cable = None
        if et == "cable":
            # elastic catenary [B28, B29]: unstressed length L0, own weight w along gravity
            from . import cable as cb
            ea = E * si["area"]
            wv = mat.get("density", 0.0) * si["area"] * np.asarray(pkg.gravity, float)
            w = float(np.linalg.norm(wv))
            d = xj - xi
            c = row.get("cable") or {}
            if "unstressed_length" in c:
                L0 = c["unstressed_length"]
            elif "pretension" in c:
                L0 = cb.length_for_pretension(d, wv, c["pretension"], ea)
            else:
                L0 = L
            T0 = cb.mean_tension(d, wv, L0, ea)
            l_h = float(np.linalg.norm(d - (d @ wv) / w ** 2 * wv)) if w else 0.0
            self.cable = dict(L0=L0, EA=ea, w=wv, T0=T0, q={}, e={}, t0=None)
            E_eq = cb.ernst_modulus(E, si["area"], w, l_h, T0) if w else (E if T0 > 0 else 0.0)
            if E_eq <= 0:
                sys.warn(f"element {row.get('number')}: a cable without tension in its reference state has no stiffness in a linear calculation")
                E_eq = 1e-9 * E
            self.E_linear = E_eq
            E = E_eq       # the linear stiffness of the bar; the catenary keeps the E of the Material
        xm = (pj - pi) / L
        ym = ax[1] - (ax[1] @ xm) * xm
        ym /= np.linalg.norm(ym)
        self.R = R = np.array([xm, ym, np.cross(xm, ym)])

        def stiff(x, si=si, sj=sj):
            if sj is None:
                p = si
            else:
                t = x / L
                p = {key: (None if si[key] is None or sj[key] is None else si[key] * (1 - t) + sj[key] * t) for key in si}
            return (E * p["area"], G * p["shear_area_y"] if shear and p["shear_area_y"] else None,
                    G * p["shear_area_z"] if shear and p["shear_area_z"] else None,
                    G * p["i_t"] if p["i_t"] else None, E * p["i_y"], E * p["i_z"])
        self.el = BeamElement(L, stiff, self.axial_only, tapered=sj is not None)
        # global node DOFs -> local member end DOFs
        A = np.zeros((12, 12))
        for e in (0, 1):
            s = slice(6 * e, 6 * e + 3)
            r = slice(6 * e + 3, 6 * e + 6)
            A[s, s] = R
            A[s, r] = -R @ skew(self.o[e])
            A[r, r] = R
        self.A = A
        # releases
        rel = []
        self.w_released = [False, False]
        if not self.axial_only:
            pos = row.get("positions") or [0.0, 1.0]
            for e, key in ((0, "releases_i"), (1, "releases_j")):
                r = row.get(key)
                if r is None:
                    ends = "source" not in row or "positions" not in row or (e == 0 and pos[0] == 0) or (e == 1 and pos[1] == 1)
                    r = prop.get(key) if ends else None
                for d, v in (r or {}).items():
                    if d == "w":
                        if v in ("released", "free"):
                            self.w_released[e] = True       # free warping at this end: its own warping DOF [B30]
                        continue
                    if v in ("released", "free") or (isinstance(v, dict) and v.get("behaviour") == "free"):
                        rel.append(6 * e + DI[d])
                    elif isinstance(v, dict) and v.get("behaviour") != "fixed":
                        sys.warn(f"element {row.get('number')}: a DOF Behaviour in a release is expected as a spring2 [B24]; treated as connected")
        self.released = rel
        self.K0 = self.el.stiffness()
        self.Kc, _, self.T, _ = condense(self.K0, np.zeros(12), rel)
        self.dofs = np.concatenate([6 * self.nodes[0] + np.arange(6), 6 * self.nodes[1] + np.arange(6)])
        self.warp = False
        if prop.get("warping") and not self.axial_only and not self.cable:
            self._setup_warping(sys, si, sj, E, G)
        self.loads = {}       # loadcase -> list of local loads
        am = lambda q: q.get("area_mass") or q["area"]       # without the bars and the modulus weighting
        self.area_mid = am(si) if sj is None else 0.5 * (am(si) + am(sj))
        self.active = True    # one-way members

    # -------------------------------------------------------------- warping [B30]
    def _setup_warping(self, sys, si, sj, E, G):
        if not getattr(sys, "warping", True):
            sys.warn("warping of Beams is not used in nonlinear and staged calculations: St Venant torsion only")
            return
        iw = si.get("i_w")
        if not iw:
            sys.warn(f"Beam Property {self.prop.get('name', self.prop['id'])}: warping without i_w in its Section; St Venant torsion only")
            return
        if sj is not None:
            sys.warn(f"Beam Property {self.prop.get('name', self.prop['id'])}: warping of a tapered Beam uses the Section at I")
        self.warp = True
        self.gj, self.eiw = G * (si.get("i_t") or 0.0), E * iw
        self.ys, self.zs = si.get("shear_centre") or (0.0, 0.0)
        self.r0sq = ((si.get("i_y") or 0.0) + (si.get("i_z") or 0.0)) / si["area"] + self.ys ** 2 + self.zs ** 2
        self.rho_iw = self.mat.get("density", 0.0) * iw
        self.tw = wp.Twist(self.L, self.gj, self.eiw)
        self.S = wp.shear_centre_map(self.ys, self.zs)
        Ks = np.zeros((14, 14))
        Ks[:12, :12] = self.K0
        for t in (3, 9):
            Ks[t, :] = 0.0
            Ks[:, t] = 0.0
        Ks[np.ix_(wp.TORSION, wp.TORSION)] += wp.torsion_stiffness(self.tw, self.gj, self.eiw)
        self.K14 = self.S.T @ Ks @ self.S
        self.Kc, _, self.T, _ = condense(self.K14, np.zeros(14), self.released)
        A = np.zeros((14, 14))
        A[:12, :12] = self.A
        A[12, 12] = A[13, 13] = 1.0
        self.A = A
        self.wdof = [None, None]             # set by the System [B31]

    def _fixed_end_warping(self, loads):
        f = np.zeros(14)
        if loads:
            f[:12] = self.el.fixed_end(loads)
            f[3] = f[9] = 0.0
            f[wp.TORSION] -= wp.torque_loads(self.tw, loads, self.ys, self.zs)
        return self.S.T @ f

    def warping_results(self, u, loads, positions):
        """[b, mt_sv, mt_w, w] at the positions: bimoment, St Venant and warping torque about the shear centre,
        rate of twist. The end bimoments come from the end forces (exact for this element); between them the
        bimoment is the exact solution of B'' - k^2 B = -m for the torques along the element."""
        f = np.linalg.solve(self.S.T, self.end_forces(u, loads))       # end forces on the shear-centre DOFs
        B0, BL = f[12], -f[13]
        L, k = self.L, self.tw.k
        sf = self.forces(u, loads, positions)
        h = 1e-6 * L
        out = np.zeros((len(positions), 4))
        for i, s in enumerate(positions):
            x = min(max(s, 0.0), 1.0) * L
            b = wp.bimoment(k, L, B0, BL, loads, self.ys, self.zs, x)
            xa, xb = max(x - h, 0.0), min(x + h, L)
            mtw = (wp.bimoment(k, L, B0, BL, loads, self.ys, self.zs, xb) - wp.bimoment(k, L, B0, BL, loads, self.ys, self.zs, xa)) / (xb - xa)
            mt_s = sf[i, 3] - (self.ys * sf[i, 2] - self.zs * sf[i, 1])
            mtsv = mt_s - mtw
            out[i] = [b, mtsv, mtw, mtsv / self.gj if self.gj else 0.0]
        return out

    def Kg_state(self, u, loads):
        """Geometric stiffness of a Beam with warping from its axial force and bending moments (lateral
        torsional buckling)."""
        xs = np.linspace(0.0, 1.0, 21)
        sf = self.forces(u, loads, xs)
        N = self.axial(u, loads)
        L = self.L
        My = lambda x: np.interp(x / L, xs, sf[:, 4])
        Mz = lambda x: np.interp(x / L, xs, sf[:, 5])
        kg = self.S.T @ wp.geometric(self.tw, L, N, My, Mz, self.r0sq) @ self.S
        return self.A.T @ (self.T.T @ kg @ self.T) @ self.A

    def Ke(self):
        return self.A.T @ self.Kc @ self.A

    def Kg(self, N):
        kg = geometric_stiffness(self.L, N, self.axial_only)
        return self.A.T @ (self.T.T @ kg @ self.T) @ self.A

    def local_loads(self, factors):
        out = []
        for lc, f in factors.items():
            for ld in self.loads.get(lc, []):
                c = dict(ld)
                for key in ("p", "q0", "q1", "e"):
                    if key in c:
                        c[key] = c[key] * f
                out.append(c)
        return out

    def fixed_end(self, loads):
        """Clamped end forces (local, condensed) and the released displacements with held nodes."""
        if self.warp:
            _, fc, _, u0 = condense(self.K14, self._fixed_end_warping(loads), self.released)
            return fc, u0
        f = self.el.fixed_end(loads)
        _, fc, _, u0 = condense(self.K0, f, self.released)
        return fc, u0

    def feq(self, loads):
        return -self.A.T @ self.fixed_end(loads)[0]

    def end_forces(self, u, loads):
        fc, _ = self.fixed_end(loads)
        return self.Kc @ (self.A @ u[self.dofs]) + fc

    def forces(self, u, loads, positions):
        return self.el.section_forces(self.end_forces(u, loads)[:12], loads, positions)

    def axial(self, u, loads):
        f = self.end_forces(u, loads)
        return 0.5 * (-f[0] + f[6])

    def mass(self, rho=None):
        rho = self.mat.get("density", 0.0) if rho is None else rho
        return rho * self.area_mid * (self.cable["L0"] if self.cable else self.L)

    def Me(self):
        """Consistent mass matrix on the node DOFs (cubic shape functions, with rotary inertia)."""
        L = self.L
        m = self.mass() * self.prop.get("mass_factor", 1.0)
        M = np.zeros((12, 12))
        if self.axial_only:
            for a in range(3):
                M[a, a] = M[6 + a, 6 + a] = m / 3
                M[a, 6 + a] = M[6 + a, a] = m / 6
            return self.A.T @ M @ self.A
        rho = self.mat.get("density", 0.0) * self.prop.get("mass_factor", 1.0)
        si = self.sec_i
        iy, iz = si.get("i_y") or 0.0, si.get("i_z") or 0.0
        M[0, 0] = M[6, 6] = m / 3
        M[0, 6] = M[6, 0] = m / 6
        jp = rho * (iy + iz) * L
        M[3, 3] = M[9, 9] = jp / 3
        M[3, 9] = M[9, 3] = jp / 6
        tr = m / 420 * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L * L, 13 * L, -3 * L * L],
                                 [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L * L, -22 * L, 4 * L * L]])
        ro = np.array([[36, 3 * L, -36, 3 * L], [3 * L, 4 * L * L, -3 * L, -L * L],
                       [-36, -3 * L, 36, -3 * L], [3 * L, -L * L, -3 * L, 4 * L * L]]) / (30 * L)
        # bending in the x-y plane: v and rz (inertia i_z); in the x-z plane: w and ry with ry = -dw/dx (i_y)
        for idx, sgn, ii in (((1, 5, 7, 11), 1.0, iz), ((2, 4, 8, 10), -1.0, iy)):
            S = np.diag([1, sgn, 1, sgn])
            blk = S @ (tr + rho * ii * ro) @ S
            M[np.ix_(idx, idx)] = blk
        if self.warp:
            M14 = np.zeros((14, 14))
            M14[:12, :12] = M
            Mw = np.zeros((14, 14))
            for x, w in self.tw.points():
                n1 = wp.rows_t(self.tw, x, 1)
                Mw += w * self.rho_iw * self.prop.get("mass_factor", 1.0) * np.outer(n1, n1)
            M = M14 + self.S.T @ Mw @ self.S
        return self.A.T @ M @ self.A


class SpringEl:
    """spring2 (two nodes) or ground_spring1 (one node)."""
    kind = "spring"

    def __init__(self, sys, row, k):
        pkg, am = sys.pkg, sys.am
        self.row, self.index = row, k
        self.nodes = [am.node_index[u] for u in row["nodes"]]
        self.ground = row["shape"] == "ground_spring1"
        self.factor = row.get("factor", 1.0)
        if "dofs" in row:
            beh = row["dofs"]
        else:
            beh = pkg.obj(row["property"])
        self.beh = []
        for d in DOFS:
            b = beh.get(d)
            if isinstance(b, dict) and b.get("behaviour") == "curve":
                c = pkg.obj(b["curve"])
                b = dict(b, _points=c["points"], _out_of_range=c.get("out_of_range", "hold"))
            self.beh.append(b)
        if self.ground:
            self.R = axes_from(row, np.eye(3))
            self.dofs = 6 * self.nodes[0] + np.arange(6)
            R6 = np.zeros((6, 6))
            R6[:3, :3] = R6[3:, 3:] = self.R
            self.Bm = R6
        else:
            xi, xj = sys.xyz[self.nodes[0]], sys.xyz[self.nodes[1]]
            fb = np.eye(3) if np.linalg.norm(xj - xi) < 1e-6 else default_axes(xj - xi, row.get("rotation", 0.0))
            self.R = axes_from(row, fb)
            self.dofs = np.concatenate([6 * self.nodes[0] + np.arange(6), 6 * self.nodes[1] + np.arange(6)])
            R6 = np.zeros((6, 6))
            R6[:3, :3] = R6[3:, 3:] = self.R
            self.Bm = np.hstack([-R6, R6])
        self.nonlinear = any(is_nonlinear(b) for b in self.beh)
        self.ground_shift = {}     # loadcase -> imposed ground displacement (local)
        # Coulomb friction (extension osmf_solver.friction = {mu}): x is the normal, y and z slide when their
        # force exceeds mu times the compression in x
        ext = ((row.get("extensions") or {}).get("osmf_solver") or {}) if "dofs" in row else \
            ((pkg.obj(row["property"]).get("extensions") or {}).get("osmf_solver") or {})
        fr = ext.get("friction")
        self.mu = float(fr["mu"]) if fr else None
        self.slip = np.zeros(2)
        self.slip_trial = np.zeros(2)
        self.sliding = False
        if self.mu is not None:
            self.nonlinear = True

    def deformation(self, u, shift=None):
        d = self.Bm @ u[self.dofs]
        return d - shift if shift is not None else d

    def state(self, d, k_fixed):
        f = np.zeros(6)
        kt = np.zeros(6)
        for i, b in enumerate(self.beh):
            fi, ki = dof_law(b, d[i], k_fixed)
            f[i], kt[i] = fi * self.factor, ki * self.factor
        return f, kt

    def Ke(self, kt):
        return self.Bm.T @ (kt[:, None] * self.Bm)

    def friction_state(self, d, k_fixed):
        """Force and local tangent (6 x 6) with Coulomb friction between the normal x and the tangents y, z."""
        f, kt = self.state(d, k_fixed)
        K = np.diag(kt)
        k = kt[1:3].copy()
        _, k0 = self.state(np.zeros(6), k_fixed)
        k = np.where(k > 0, k, k0[1:3])
        N = max(0.0, -f[0])
        self.sliding = False
        if not np.all(k > 0):
            return f, K
        trial = k * (d[1:3] - self.slip)
        nt = float(np.hypot(*trial))
        lim = self.mu * N
        if nt <= lim or nt == 0.0:
            f[1:3] = trial
            K[1, 1], K[2, 2] = k
            self.slip_trial = self.slip.copy()
        else:
            n = trial / nt
            f[1:3] = lim * n
            self.slip_trial = d[1:3] - f[1:3] / k
            # a small part of the stick stiffness stays in the tangent, so that a body that only slides is not singular
            K[1:3, 1:3] = (lim / nt) * (np.eye(2) - np.outer(n, n)) * k[None, :] + 1.0e-6 * np.diag(k)
            if N > 0:
                K[1:3, 0] = -self.mu * kt[0] * n          # more compression, more friction
            self.sliding = True
        return f, K

    def commit(self):
        self.slip = self.slip_trial.copy()


class System:
    """All elements and constraints of one Analysis Model, optionally in one Structural State and with offsets."""

    def __init__(self, pkg, am, offsets=None, positions=None, warn=None, active=None, warping=True):
        self.pkg, self.am = pkg, am
        self.warnings = []
        self._warn = warn
        self.xyz = am.xyz.copy() if offsets is None else am.xyz + offsets
        self.n = am.n_nodes
        self.ndof = 6 * self.n
        self.warping = warping
        self.beams, self.springs, self.continua = [], [], []
        from . import continuum, mitc, shells, solids, solidshell  # noqa: F401 (registers the shapes)
        for k, row in enumerate(am.elements):
            if active is not None and not active(row):
                continue
            sh = row["shape"]
            if sh == "beam2":
                self.beams.append(Beam(self, row, k))
            elif sh in ("spring2", "ground_spring1"):
                self.springs.append(SpringEl(self, row, k))
            elif sh in continuum.SHAPES:
                self.continua.append(continuum.make(self, row, k))
            else:
                self.warn(f"element shape {sh!r} is not supported and is skipped")
        from . import contact
        contact.build(self)                 # surface contacts become contact elements among the springs
        self._warping_dofs()
        # fixed DOFs
        fixed = np.zeros(self.ndof, bool)
        self.support_dofs = np.zeros(self.ndof, bool)
        for d, v in am.global_restraints.items():
            if v == "fixed" and d in DI:
                fixed[DI[d]:6 * self.n:6] = True
        for i, s in enumerate(am.supports):
            for d, v in s.items():
                if d == "w":
                    if v == "fixed":                 # warping restrained at every Beam end with warping here [AM17]
                        for j in self.warp_at.get(i, ()):
                            self.support_dofs[j] = fixed[j] = True
                    continue
                if v == "fixed":
                    j = 6 * i + DI[d]
                    if not fixed[j]:
                        self.support_dofs[j] = True
                    fixed[j] = True
        self.fixed = fixed
        self.global_fixed = fixed & ~self.support_dofs
        self._build_loads()
        self._build_constraints()

    def _warping_dofs(self):
        """The warping DOFs after the node DOFs: one per group of Beam ends with warping at a Node whose axes are
        collinear within 1e-3 rad; a Beam end with warping released has its own [B31]."""
        ends = {}
        for b in self.beams:
            if b.warp:
                for e in (0, 1):
                    ends.setdefault(b.nodes[e], []).append((b, e))
        nxt = 6 * self.n
        self.warp_at = {}
        cos = math.cos(1e-3)
        for nd, lst in ends.items():
            groups = []
            for b, e in lst:
                g = None
                if not b.w_released[e]:
                    for grp in groups:
                        b2, e2 = grp[0]
                        if not b2.w_released[e2] and abs(b.R[0] @ b2.R[0]) > cos:
                            g = grp
                            break
                if g is None:
                    g = []
                    groups.append(g)
                g.append((b, e))
            for g in groups:
                for b, e in g:
                    b.wdof[e] = nxt
                if not any(b.w_released[e] for b, e in g):
                    self.warp_at.setdefault(nd, []).append(nxt)
                nxt += 1
        self.ndof = nxt
        for b in self.beams:
            if b.warp:
                b.dofs = np.concatenate([b.dofs[:12], b.wdof])

    def nodal(self, u):
        """The node DOFs of a vector over all DOFs, as rows of six."""
        return u[: 6 * self.n].reshape(-1, 6)

    def warn(self, msg):
        if msg not in self.warnings:
            self.warnings.append(msg)
            if self._warn:
                self._warn(msg)

    # ---------------------------------------------------------------- loads
    def _build_loads(self):
        pkg, am = self.pkg, self.am
        self.P = {}            # loadcase -> nodal load vector
        self.prescribed = {}   # loadcase -> {dof: value}
        bi = {b.row["id"]: b for b in self.beams}
        ci = {c.row["id"]: c for c in self.continua}
        si = {s.row["id"]: s for s in self.springs if s.row is not None}
        g = pkg.gravity
        for lc in pkg.structural.get("loadcases", []):
            self.P[lc["id"]] = np.zeros(self.ndof)
            f = lc.get("self_weight_factor", 0.0)
            if f:
                only = None
                if lc.get("self_weight_state"):
                    # only what becomes active in that State [L12]
                    st = pkg.by_id.get(lc["self_weight_state"]) or {}
                    only = {d["object"] for d in st.get("deltas", []) if d["kind"] == "add"}
                mine = lambda row: only is None or row["id"] in only or row.get("source") in only
                for b in self.beams:
                    w = b.mat.get("density", 0.0) * f
                    if w and mine(b.row):
                        ma = lambda q: q.get("area_mass") or q["area"]
                        qi = w * ma(b.sec_i) * (b.R @ g)
                        qj = w * ma(b.sec_j or b.sec_i) * (b.R @ g)
                        b.loads.setdefault(lc["id"], []).append(dict(kind="line", a0=0.0, a1=b.L, q0=np.r_[qi, 0, 0, 0], q1=np.r_[qj, 0, 0, 0]))
                        if b.cable:
                            b.cable["q"][lc["id"]] = b.cable["q"].get(lc["id"], 0.0) + f * b.cable["w"]
                for c in self.continua:
                    if mine(c.row):
                        c.add_body(lc["id"], g * f, self_weight=True)
        for ld in am.loads:
            lc = ld["loadcase"]
            t = ld["type"]
            P = self.P.setdefault(lc, np.zeros(self.ndof))
            if t == "NodeLoad":
                i = am.node_index[ld["node"]]
                for kk, key in enumerate(FKEYS):
                    P[6 * i + kk] += ld["values"].get(key, 0.0)
            elif t.startswith("Beam"):
                b = bi.get(ld["beam"])
                if b is None:
                    self.warn(f"{t} on an element that is not an active beam2 is skipped")
                    continue
                self._beam_load(b, ld, lc)
            elif t == "SupportDisplacementLoad":
                vals = ld["values"]
                keys = ("ux", "uy", "uz", "rx", "ry", "rz")
                if "node" in ld:
                    i = am.node_index[ld["node"]]
                    pr = self.prescribed.setdefault(lc, {})
                    for kk, key in enumerate(keys):
                        if vals.get(key):
                            pr[6 * i + kk] = pr.get(6 * i + kk, 0.0) + vals[key]
                else:
                    s = si.get(ld["ground_spring"])
                    if s is not None:
                        s.ground_shift[lc] = s.ground_shift.get(lc, np.zeros(6)) + np.array([vals.get(key, 0.0) for key in keys])
            elif t.startswith("Shell") or t.startswith("Solid"):
                c = ci.get(ld.get("shell") or ld.get("solid"))
                if c is None:
                    self.warn(f"{t} on an unknown or unsupported element is skipped")
                    continue
                c.add_load(ld, lc, self)
            else:
                self.warn(f"Load type {t} is not supported and is skipped")
        if (pkg.structural or {}).get("free_loads"):
            from .traffic import apply_free_loads
            apply_free_loads(self)

    def _beam_load(self, b, ld, lc):
        t = ld["type"]
        L, Ln = b.L, b.L_node
        rel = ld.get("positions", "relative") == "relative"
        pos = lambda v: (v if rel else v / Ln) * L
        store = b.loads.setdefault(lc, [])
        if b.cable:
            # the catenary of a nonlinear calculation: uniform forces and a change of the unstressed length
            c, v = b.cable, ld.get("values", ld.get("values_start", {}))
            if t == "BeamLineLoad":
                f = np.array([v.get(k, 0.0) for k in ("fx", "fy", "fz")])
                if ld.get("coordinate_system", "global") != "global":
                    f = b.R.T @ f
                if ld.get("values_end", ld["values_start"]) != ld["values_start"] or ld.get("start", 0.0) or "end" in ld:
                    self.warn("a Beam Line Load on a cable acts as a uniform load over its full length [B28]")
                c["q"][lc] = c["q"].get(lc, 0.0) + f * b.L_node / c["L0"]
            elif t == "BeamThermalLoad":
                c["e"][lc] = c["e"].get(lc, 0.0) + b.mat.get("thermal_expansion", 0.0) * v.get("dt", 0.0)
            elif t == "BeamStrainLoad":
                c["e"][lc] = c["e"].get(lc, 0.0) + v.get("ex", 0.0)

        def vec(vals, line):
            v = np.array([vals.get(k, 0.0) for k in FKEYS])
            if ld.get("coordinate_system", "global") == "global":
                if line and ld.get("projection") == "projected":
                    for k in range(3):
                        v[k] *= math.sqrt(max(0.0, 1 - b.R[0, k] ** 2))
                v = np.r_[b.R @ v[:3], b.R @ v[3:]]
            return v
        if t == "BeamLineLoad":
            a0 = pos(ld.get("start", 0.0))
            a1 = pos(ld["end"]) if "end" in ld else L
            a1 = min(a1, L)
            q0 = vec(ld["values_start"], True) * (Ln / L)
            q1 = vec(ld.get("values_end", ld["values_start"]), True) * (Ln / L)
            if b.axial_only:
                # a bar carries its transverse load to its nodes as a simply supported span
                self._bar_load(b, lc, dict(kind="line", a0=a0, a1=a1, q0=q0, q1=q1))
            else:
                store.append(dict(kind="line", a0=a0, a1=a1, q0=q0, q1=q1))
        elif t == "BeamPointLoad":
            c = dict(kind="point", a=min(pos(ld["position"]), L), p=vec(ld["values"], False))
            if b.axial_only:
                self._bar_load(b, lc, c)
            else:
                store.append(c)
        elif t in ("BeamThermalLoad", "BeamStrainLoad", "BeamInitialForceLoad"):
            v = ld.get("values", {})
            e = np.zeros(6)
            if t == "BeamThermalLoad":
                al = b.mat.get("thermal_expansion", 0.0)
                e[0], e[4], e[5] = al * v.get("dt", 0.0), al * v.get("dt_z", 0.0), -al * v.get("dt_y", 0.0)
                if ld.get("profile_y") or ld.get("profile_z"):
                    self.warn("temperature profiles on Beams are not supported; only dt and gradients are applied")
            elif t == "BeamStrainLoad":
                e[0], e[4], e[5] = v.get("ex", 0.0), v.get("ky", 0.0), v.get("kz", 0.0)
            else:
                ea, _, _, _, eiy, eiz = b.el.stiff(0.5 * L)
                e[0], e[4], e[5] = -v.get("n", 0.0) / ea, -v.get("my", 0.0) / eiy, -v.get("mz", 0.0) / eiz
            a0 = pos(ld.get("start", 0.0))
            a1 = pos(ld["end"]) if "end" in ld else L
            store.append(dict(kind="strain", a0=a0, a1=a1, e=e))
        else:
            self.warn(f"Load type {t} is not supported and is skipped")

    def _bar_load(self, b, lc, c):
        """Statically equivalent node forces of a load on an axial-only member (no moments)."""
        from .beam import load_resultant
        r = load_resultant([c], 0.0, b.L, 0.0)
        F = r[:3]
        # transverse forces split by lever rule, axial force half-half
        fj = np.array([F[0] / 2, r[5] / b.L, -r[4] / b.L])
        fi = F - fj
        P = self.P.setdefault(lc, np.zeros(self.ndof))
        P[6 * b.nodes[0]:6 * b.nodes[0] + 3] += b.R.T @ fi
        P[6 * b.nodes[1]:6 * b.nodes[1] + 3] += b.R.T @ fj

    # ---------------------------------------------------------- constraints
    def _build_constraints(self):
        """Couplings as u = T u_m (master-slave elimination of linear constraint rows)."""
        am = self.am
        rows = []
        self.coupling_springs = []
        for c in am.couplings:
            t = am.node_index[c["target_node"]]
            src = [(am.node_index[s["node"]], s.get("weight", 1.0)) for s in c["source_nodes"]]
            R = axes_from(c, np.eye(3))
            for d, v in c["dofs"].items():
                if v != "coupled":
                    if isinstance(v, dict):
                        self.warn("DOF Behaviours in couplings are expected as spring2 elements [C12]; skipped")
                    continue
                k = DI[d]
                a = R[k % 3]
                row = {}
                off = 0 if k < 3 else 3
                for j in range(3):
                    if a[j]:
                        row[6 * t + off + j] = row.get(6 * t + off + j, 0.0) + a[j]
                for s, w in src:
                    for j in range(3):
                        if a[j]:
                            row[6 * s + off + j] = row.get(6 * s + off + j, 0.0) - w * a[j]
                    if k < 3 and c["coupling"] == "rigid":
                        # u_t = u_s + theta_s x r  ->  a.(theta x r) = (r x a).theta
                        r = self.xyz[t] - self.xyz[s]
                        ra = np.cross(r, a)
                        for j in range(3):
                            if ra[j]:
                                row[6 * s + 3 + j] = row.get(6 * s + 3 + j, 0.0) - w * ra[j]
                rows.append(row)
        self.constraint_rows = rows
        slaves = {}
        for row in rows:
            row = self._substitute(row, slaves)
            cand = [(abs(v), d) for d, v in row.items() if not self.fixed[d] and abs(v) > 1e-12]
            if not cand:
                continue
            # prefer a target DOF: the first key of the row
            first = next(iter(row))
            p = first if (not self.fixed[first] and abs(row.get(first, 0)) > 1e-6) else max(cand)[1]
            piv = row.pop(p)
            expr = {d: -v / piv for d, v in row.items() if abs(v) > 1e-14}
            for s, ex in slaves.items():
                if p in ex:
                    c0 = ex.pop(p)
                    for d, v in expr.items():
                        ex[d] = ex.get(d, 0.0) + c0 * v
            slaves[p] = expr
        self.slaves = slaves
        free = ~self.fixed
        for s in slaves:
            free[s] = False
        self.free_idx = np.flatnonzero(free)
        col = -np.ones(self.ndof, int)
        col[self.free_idx] = np.arange(len(self.free_idx))
        ii, jj, vv = list(self.free_idx), list(range(len(self.free_idx))), [1.0] * len(self.free_idx)
        for s, ex in slaves.items():
            for d, v in ex.items():
                if col[d] >= 0:
                    ii.append(s)
                    jj.append(col[d])
                    vv.append(v)
        self.T = sp.csr_matrix((vv, (ii, jj)), shape=(self.ndof, len(self.free_idx)))
        # the same with the fixed DOFs as masters too: carries the forces of couplings to the supports
        ii, jj, vv = [], [], []
        for d in range(self.ndof):
            if d not in slaves:
                ii.append(d), jj.append(d), vv.append(1.0)
        for s_, ex in slaves.items():
            for d, v in ex.items():
                ii.append(s_), jj.append(d), vv.append(v)
        self.T_all = sp.csr_matrix((vv, (ii, jj)), shape=(self.ndof, self.ndof))

    @staticmethod
    def _substitute(row, slaves):
        out = {}
        for d, v in row.items():
            if d in slaves:
                for d2, v2 in slaves[d].items():
                    out[d2] = out.get(d2, 0.0) + v * v2
            else:
                out[d] = out.get(d, 0.0) + v
        return out

    # -------------------------------------------------------------- assembly
    def assemble(self, mats):
        """mats: iterable of (dofs, dense matrix). Returns a CSR matrix on all DOFs."""
        ii, jj, vv = [], [], []
        for dofs, K in mats:
            n = len(dofs)
            ii.append(np.repeat(dofs, n))
            jj.append(np.tile(dofs, n))
            vv.append(np.asarray(K).ravel())
        if not ii:
            return sp.csr_matrix((self.ndof, self.ndof))
        return sp.coo_matrix((np.concatenate(vv), (np.concatenate(ii), np.concatenate(jj))), shape=(self.ndof, self.ndof)).tocsr()

    def K_linear(self):
        if getattr(self, "_Klin", None) is None:
            mats = [(b.dofs, b.Ke()) for b in self.beams if b.active]
            mats += [(c.dofs, c.Ke()) for c in self.continua]
            self._Klin = self.assemble(mats)
            d = self._Klin.diagonal()
            self.k_fixed = 1e6 * (d.max() if d.size and d.max() > 0 else 1e9)
        return self._Klin

    def invalidate(self):
        self._Klin = None

    def load_vector(self, factors, strain=True, cables=True):
        """strain=False leaves out the equivalent forces of imposed strains on Solids (the nonlinear solver
        takes those strains into the stresses)."""
        P = np.zeros(self.ndof)
        for lc, f in factors.items():
            if lc in self.P:
                P += f * self.P[lc]
        for b in self.beams:
            if b.active and any(lc in b.loads for lc in factors) and (cables or not b.cable):
                np.add.at(P, b.dofs, b.feq(b.local_loads(factors)))
        for c in self.continua:
            if c.kind == "solid":
                c.add_feq(P, factors, strain)
            else:
                c.add_feq(P, factors)
        return P

    def prescribed_vector(self, factors):
        """Prescribed displacements of supported DOFs; a coupled DOF whose source is prescribed follows it."""
        up = np.zeros(self.ndof)
        for lc, f in factors.items():
            for d, v in self.prescribed.get(lc, {}).items():
                up[d] += f * v
        if getattr(self, "slaves", None) and up.any():
            up = self.T_all @ up
        return up

    def element_mass(self):
        """Whether the elements give mass from their density: not when the Analysis Model carries generated
        Mass, which is that same mass at the nodes [S4]."""
        return not any(m.get("origin") == "generated" for m in self.am.masses)

    def lumped_mass(self):
        m = np.zeros(self.ndof)
        if self.element_mass():
            for b in self.beams:
                mm = b.mass() / 2
                for nd in b.nodes:
                    m[6 * nd:6 * nd + 3] += mm
            for c in self.continua:
                c.add_mass(m)
        for ms in self.am.masses:
            i = self.am.node_index[ms["node"]]
            m[6 * i:6 * i + 3] += ms["value"]
        return m

    def mass_matrix(self, consistent=True):
        """Mass matrix on all DOFs: consistent (Beams with rotary inertia, Shells with rotary inertia, Solids) or
        lumped (Beams half per node, Shells and Solids HRZ, translations only). Mass objects sit at their node."""
        if not consistent or not self.element_mass():
            return sp.diags(self.lumped_mass()).tocsr()
        m = np.zeros(self.ndof)
        for ms in self.am.masses:
            i = self.am.node_index[ms["node"]]
            m[6 * i:6 * i + 3] += ms["value"]
        mats = [(b.dofs, b.Me()) for b in self.beams] + [(c.dofs, c.Me()) for c in self.continua]
        return (self.assemble(mats) + sp.diags(m)).tocsr()
