"""Nonlinear static analysis with load steps (cables as exact elastic catenaries [B28]): large displacements and rotations, plasticity of Solids,
nonlinear springs; load control, displacement control and arc length [R31].

Solids: total Lagrangian (Green-Lagrange strain, second Piola-Kirchhoff stress), von Mises plasticity.
Beams and Shells: corotational, with their linear local stiffness (small strains). Beams have plasticity in
fibres over the cross-section (fibre.py); Shells have von Mises plasticity in layers through the thickness
(plane stress per layer, elastic transverse shear).
Springs and couplings keep their small-displacement kinematics.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse.linalg as spla

import os

from . import analysis
from .corot import Corot, expm, logm


DEBUG = bool(os.environ.get("OSMF_DEBUG"))
LINESEARCH = bool(os.environ.get("OSMF_LINESEARCH"))


class NLSolution:
    geometric = True
    Kg = None

    def __init__(self, sys, factors):
        self.sys, self.factors = sys, factors
        self.u = np.zeros(sys.ndof)
        self.Rn = np.tile(np.eye(3), (sys.n, 1, 1))
        self.load_factor = 0.0
        self.max_load_factor = 0.0
        self.completion = "complete"
        self.springs_nonlinear = 0
        self.iterations = 0
        self.path = []
        self.steps = 0
        self.residual = None
        self.beam_ends = {}
        self.cables = {}
        self.shell_nl = {}
        self.fibres = {}
        self.cont = {}


class Model:
    """The elements of a System in their nonlinear form."""

    def __init__(self, sys, geometric, material):
        self.sys, self.geometric, self.material = sys, geometric, material
        self.cor = {}
        if geometric:
            for b in sys.beams:
                if b.cable:
                    continue
                self.cor[id(b)] = Corot(sys.xyz[b.nodes], b.R, b.Kc, "beam", off=np.array(b.o))
            for c in sys.continua:
                if c.kind == "shell":
                    nn = c.nn
                    R6 = np.zeros((6, 6))
                    R6[:3, :3] = R6[3:, 3:] = c.R
                    Ecc = c.T[:6, :6] @ R6.T
                    post = np.kron(np.eye(nn), Ecc) if abs(Ecc - np.eye(6)).max() > 0 else None
                    self.cor[id(c)] = Corot(c.X, c.R, c.Kl, "tri" if c.sh.name.startswith("tri") else "quad", post=post)
            if sys.slaves:
                sys.warn("couplings keep their small-rotation form in a large-displacement calculation")
        if material:
            from . import fibre
            self.fib = {id(b): fb for b in sys.beams for fb in [fibre.make(b, sys.pkg)] if fb is not None}
            if len(self.fib) < len(sys.beams):
                sys.warn("Beams without a yield strength f_y (or concrete without bars in its Section), with an explicit Section, with releases or a taper, bars and cables stay elastic")
            if not any(c.plastic for c in sys.continua):
                sys.warn("material nonlinearity asked, but no Material of a Shell or Solid has a yield strength f_y")
        if any(b.one_way for b in sys.beams):
            sys.warn("struts and ties act in both directions in a calculation with load steps")
        self.hist = {id(c): c.nl_new() for c in sys.continua if c.kind == "solid" or (material and c.plastic)}
        self.fib = getattr(self, "fib", {})
        for b in sys.beams:
            if id(b) in self.fib:
                self.hist[id(b)] = self.fib[id(b)].new()
        self.trial = {}
        # Solids evaluated together: same class, shape, Material law and elastic matrix
        from .solids import Solid, SolidBatch
        groups = {}
        for c in sys.continua:
            if type(c) is Solid:
                pl = c.plastic if material else None
                if not geometric and not pl:
                    continue
                law = None if not pl else (pl["f_y"], pl["hardening"], pl.get("finite"), repr(pl.get("fracture")),
                                          None if "curve" not in pl else (pl["curve"][0].tobytes(), pl["curve"][1].tobytes()))
                groups.setdefault((c.sh.name, bool(c.enh), law, c.D.tobytes()), []).append(c)
        self.batches = [SolidBatch(cs) for cs in groups.values()]
        self.batched = {id(c) for b in self.batches for c in b.cs}
        # plastic Shells in a geometrically linear calculation: evaluated together
        from .shells import Shell, ShellBatch
        sg = {}
        if material and not geometric:
            for c in sys.continua:
                if isinstance(c, Shell) and c.plastic and type(c).nl_local is Shell.nl_local:
                    sg.setdefault(ShellBatch.key(c), []).append(c)
        self.sbatches = [ShellBatch(cs) for cs in sg.values() if len(cs) > 1]
        self.batched |= {id(c) for b in self.sbatches for c in b.cs}

    def evaluate(self, u, Rn, factors, tangent=True, sol=None, cable_factors=None):
        """Internal forces (ndof) and tangent stiffness at the state (u, Rn) under the factored loads."""
        sys = self.sys
        f = np.zeros(sys.ndof)
        mats = []
        self.fscale = 0.0       # size of the forces inside prestressed fibre Beams, which cancel in the assembly
        ut = u.reshape(-1, 6)[:, :3]
        for b in sys.beams:
            if b.cable:
                fe, Ke = self._cable(b, ut, cable_factors or factors, sol)
            elif id(b) in self.fib:
                box = {}

                def law(d, b=b, box=box):
                    fl, Kt, box["new"] = self.fib[id(b)].law(d, self.hist[id(b)], tangent)
                    return fl, Kt
                if self.geometric:
                    d, fl, fe, Ke = self.cor[id(b)].state(sys.xyz[b.nodes] + ut[b.nodes], Rn[b.nodes], tangent, law=law)
                else:
                    fl, Kt = law(b.A @ u[b.dofs])
                    fe, Ke = b.A.T @ fl, (b.A.T @ Kt @ b.A if tangent else None)
                self.trial[id(b)] = box["new"]
                self.fscale = max(self.fscale, box["new"]["scale"])
                if sol is not None:
                    sol.fibres[id(b)] = box["new"]
                    sol.beam_ends[id(b)] = fl
            elif self.geometric:
                d, fl, fe, Ke = self.cor[id(b)].state(sys.xyz[b.nodes] + ut[b.nodes], Rn[b.nodes], tangent)
                if sol is not None:
                    sol.beam_ends[id(b)] = fl
            else:
                Ke = b.Ke()
                fe = Ke @ u[b.dofs]
                if sol is not None:
                    sol.beam_ends[id(b)] = b.Kc @ (b.A @ u[b.dofs])
            np.add.at(f, b.dofs, fe)
            if tangent:
                mats.append((b.dofs, Ke))
        for bt in self.batches:
            c0 = bt.cs[0]
            pl = c0.plastic if self.material else None
            fe, Ke, news = bt.state(ut[bt.nodes], factors, self.geometric, pl, [self.hist[id(c)] for c in bt.cs], tangent)
            for c, new in zip(bt.cs, news):
                self.trial[id(c)] = new
            np.add.at(f, bt.dofs.ravel(), fe.ravel())
            if tangent:
                mats.append((bt.dofs, Ke))
        for bt in self.sbatches:
            fe, Ke, news, dl = bt.state(u, [self.hist[id(c)] for c in bt.cs], tangent)
            for k, (c, new) in enumerate(zip(bt.cs, news)):
                self.trial[id(c)] = new
                if sol is not None:
                    sol.cont[id(c)] = dl[k]
                    sol.shell_nl[id(c)] = new
            np.add.at(f, bt.dofs.ravel(), fe.ravel())
            if tangent:
                mats.append((bt.dofs, Ke))
        for c in sys.continua:
            if id(c) in self.batched:
                continue
            if c.kind == "solid":
                pl = c.plastic if self.material else None
                if not self.geometric and not pl and sol is None:
                    # linear element: its stiffness and the forces of its imposed strains, as in the linear solver
                    Ke = getattr(c, "_Ke_lin", None)
                    if Ke is None:
                        Ke = c._Ke_lin = c.Ke()
                    fe = Ke @ u[c.dofs]
                    for lc, fac in factors.items():
                        if lc in c.feq_strain:
                            fe = fe - fac * c.feq_strain[lc]
                else:
                    fe, Ke, new = c.nl_state(ut[c.nodes], factors, self.geometric, pl, self.hist[id(c)], tangent)
                    self.trial[id(c)] = new
            elif self.material and c.plastic:
                box = {}

                def law(d, c=c, box=box):
                    fl, Kt, box["new"] = c.nl_local(d, self.hist[id(c)], tangent)
                    return fl, Kt
                if self.geometric:
                    d, fl, fe, Ke = self.cor[id(c)].state(sys.xyz[c.nodes] + ut[c.nodes], Rn[c.nodes], tangent, law=law)
                else:
                    d = c.T @ u[c.dofs]
                    fl, Kt = law(d)
                    fe, Ke = c.T.T @ fl, (c.T.T @ Kt @ c.T if tangent else None)
                self.trial[id(c)] = box["new"]
                if sol is not None:
                    sol.cont[id(c)] = d
                    sol.shell_nl[id(c)] = box["new"]
            elif self.geometric:
                d, fl, fe, Ke = self.cor[id(c)].state(sys.xyz[c.nodes] + ut[c.nodes], Rn[c.nodes], tangent)
                if sol is not None:
                    sol.cont[id(c)] = d
            else:
                Ke = c.Ke()
                fe = Ke @ u[c.dofs]
            np.add.at(f, c.dofs, fe)
            if tangent:
                mats.append((c.dofs, Ke))
        fs, Ks, nonlin = analysis.spring_state(sys, u, factors)
        K = sys.assemble(mats) + Ks if tangent else None
        return f + fs, K, nonlin

    def _cable(self, b, ut, factors, sol):
        """Exact elastic catenary [B28]: its weight and loads are part of the element, not of the load vector."""
        from . import cable as cb
        c = b.cable
        q = sum((f * c["q"][lc] for lc, f in factors.items() if lc in c["q"]), np.zeros(3))
        L0 = c["L0"] * (1 + sum(f * c["e"][lc] for lc, f in factors.items() if lc in c["e"]))
        i, j = b.nodes
        d = self.sys.xyz[j] + ut[j] - self.sys.xyz[i] - ut[i]
        try:
            t0, K3 = cb.solve(d, q, L0, c["EA"], c["t0"])
        except RuntimeError:
            t0, K3 = cb.solve(d, q, L0, c["EA"])
        c["t0"] = t0
        fe = np.zeros(12)
        fe[0:3], fe[6:9] = -t0, t0 - q * L0
        Ke = np.zeros((12, 12))
        Ke[0:3, 0:3] = Ke[6:9, 6:9] = K3
        Ke[0:3, 6:9] = Ke[6:9, 0:3] = -K3
        if sol is not None:
            sol.cables[id(b)] = (t0, q, L0)
        return fe, Ke

    def commit(self):
        for sp in self.sys.springs:
            if sp.mu is not None:
                sp.commit()
            if sp.conn is not None:
                sp.conn.commit()
        for k, new in self.trial.items():
            self.hist[k] = {key: new[key] for key in ("ep", "peeq", "a", "dmg", "eta") if key in new}


def _apply(u, Rn, du):
    """u + du with rotations composed: R <- exp(dtheta) R."""
    u = u.copy()
    d = du.reshape(-1, 6)
    v = u.reshape(-1, 6)
    v[:, :3] += d[:, :3]
    rot = np.flatnonzero(np.abs(d[:, 3:]).max(axis=1) > 0)
    if rot.size:
        Rn = Rn.copy()
        Rn[rot] = expm(d[rot, 3:]) @ Rn[rot]
        for i in rot:
            v[i, 3:] = logm(Rn[i])
    return u, Rn


def solve_nonlinear(sys, factors, geometric=True, material=False, steps=1, path=None, tol=1e-8, max_iter=30, grow_iter=6, line_search=False, min_step=None,
                    control=None, on_step=None, start=None, limit=None):
    """Follows the equilibrium path from lambda = 0 to 1.

    path     None or a Path Following object {method, node, dof, target, max_steps}
    control  DOF index of the control DOF (for displacement control and for the stored path)
    on_step  called as on_step(sol) after every converged step
    start    the solution of an earlier call: the path then runs from its loads and state to `factors`
             (a load history; lambda is the fraction of this part)
    limit    {plastic_strain, connector, deformation, tolerance}: the path stops where the largest equivalent
             plastic strain of the Shells and Solids, the largest utilisation of a connector (connector.py) or the
             relative displacement of two DOFs ({value, dofs: [i, j]}, e.g. 3 % b0 of a hollow section chord face)
             reaches its limit; the
             last step is shortened until the governing ratio lies within the tolerance below 1 (CBFEM)
    """
    method = (path or {}).get("method", "load")
    model = start.model if start is not None else Model(sys, geometric, material)
    sys.K_linear()          # sets k_fixed
    sol = NLSolution(sys, factors)
    f0 = dict(start.factors) if start is not None else {}
    from . import contact
    if start is None:
        for sp in sys.springs:
            sp.slip = np.zeros(2)
            if sp.conn is not None:
                sp.conn.reset()
        contact.reset(sys)
    has_cable = any(b.cable for b in sys.beams)
    friction = any(sp.mu is not None for sp in sys.springs)
    for b in sys.beams:
        if b.cable:
            b.cable["t0"] = None
    sol.geometric = geometric
    P0 = sys.load_vector(f0, strain=False, cables=False) if f0 else 0.0
    P1 = sys.load_vector(factors, strain=False, cables=False) - P0
    up1 = sys.prescribed_vector(factors) - (sys.prescribed_vector(f0) if f0 else 0.0)
    T = sys.T
    tmask = np.zeros(sys.ndof, bool)
    for k in range(3):
        tmask[k::6] = True
    if start is not None:
        sol.u, sol.Rn = start.u.copy(), start.Rn.copy()
    u, Rn, lam = sol.u, sol.Rn, 0.0
    if control is not None:
        sol.path.append((0.0, 0.0))
    max_steps = (path or {}).get("max_steps", 50 * steps) if method != "load" else None
    target = (path or {}).get("target")
    dl = None                 # arc length
    du_prev = None
    lam_max = 0.0
    step = 0
    dlam_load = 1.0 / steps
    cuts = 0
    finishing = False         # last step under load control to lambda = 1
    dstep = 1.0               # displacement control: fraction of a nominal step
    tgt_prev = (start.u[control] if start is not None and control is not None else 0.0)
    r_prev = 0.0              # governing ratio of the limit after the last accepted step
    r_old = 0.0
    tries = 0

    def scaled(l):
        if not f0:
            return {lc: f * l for lc, f in factors.items()}
        return {lc: f0.get(lc, 0.0) + l * (factors.get(lc, 0.0) - f0.get(lc, 0.0)) for lc in set(f0) | set(factors)}

    def solver(K):
        Kr, dead = analysis._stabilise((T.T @ K @ T).tocsc())
        lu = analysis.factor(Kr)
        return lambda r: T @ lu.solve(np.where(dead, 0.0, T.T @ r))

    while True:
        step += 1
        u0, Rn0, lam0 = u, Rn, lam
        Du = np.zeros(sys.ndof)
        converged = False
        mode = "load" if finishing else method
        for it in range(1, max_iter + 1):
            # a slack cable without weight has no stiffness: under load control its weight and loads are at the
            # value of the end of the step from the first iteration on
            cf = scaled(min(lam0 + dlam_load, 1.0)) if has_cable and mode == "load" and it == 1 else None
            contact.update(sys, u, it)            # finite sliding: the pairing follows the deformation
            try:
                fint, K, nonlin = model.evaluate(u, Rn, scaled(lam), cable_factors=cf)
            except (np.linalg.LinAlgError, FloatingPointError) as err:
                if DEBUG:
                    print(f"step {step} it {it}: {err}", flush=True)
                break                              # an element turned inside out: a shorter step
            if not np.all(np.isfinite(fint)):
                break
            r = P0 + lam * P1 - fint
            ref = max(np.linalg.norm(fint), np.linalg.norm(P0 + lam * P1), 1e-3 * model.fscale, 1e-30)
            rn = np.linalg.norm(T.T @ r)
            if DEBUG:
                where = ""
                if os.environ.get("OSMF_DEBUG") == "2":
                    rr = np.abs(T @ (T.T @ r)).reshape(-1, 6)[:, :3].max(axis=1)
                    k = int(np.argmax(rr))
                    where = f" largest at {np.round(np.asarray(sys.xyz)[k] * 1e3, 2).tolist()} mm ({rr[k]:.3e} N)"
                print(f"step {step} it {it} lam {lam:.4f} residual {rn / ref:.3e}{where}", flush=True)
            if it > 1 and rn <= tol * ref and dnorm <= 1e-6 * max(np.linalg.norm(u[tmask]), 1e-30) + 1e-14:
                converged = True
                break
            try:
                sv = solver(K)
            except RuntimeError as err:
                if DEBUG:
                    print(f"step {step} it {it}: {err}", flush=True)
                break
            du1 = sv(r)
            du2 = up1 + sv(P1 - K @ up1)
            if mode == "load":
                dlam = (min(lam0 + dlam_load, 1.0) - lam) if it == 1 else 0.0
            elif mode == "displacement":
                tgt = tgt_prev + dstep * target / steps
                if abs(tgt) > abs(target):
                    tgt = target
                if abs(du2[control]) < 1e-300:
                    break
                dlam = (tgt - u[control] - du1[control]) / du2[control]
            else:
                if it == 1:
                    n2 = np.linalg.norm(du2[tmask])
                    if dl is None:
                        dl = n2 / steps
                    sign = 1.0 if du_prev is None else np.sign(du_prev[tmask] @ du2[tmask]) or 1.0
                    dlam = sign * dl / n2
                else:
                    den = Du[tmask] @ du2[tmask]
                    dlam = -(Du[tmask] @ du1[tmask]) / den if den else 0.0
            du = du1 + dlam * du2
            if not np.all(np.isfinite(du)):
                break
            if (friction or line_search or (LINESEARCH and nonlin)) and mode == "load" and it > 1:
                # contact with friction: shorten the step while the residual does not go down
                alpha, best = 1.0, None
                for _ in range(5):
                    ut_, Rn_ = _apply(u, Rn, alpha * du)
                    try:
                        f_, _, _ = model.evaluate(ut_, Rn_, scaled(lam + dlam), tangent=False)
                        rn_ = np.linalg.norm(T.T @ (P0 + (lam + dlam) * P1 - f_))
                    except (np.linalg.LinAlgError, FloatingPointError):
                        rn_ = np.inf
                    if best is None or rn_ < best[0]:
                        best = (rn_, alpha)
                    if rn_ < rn or (line_search == "inversion" and np.isfinite(rn_)):
                        break
                    alpha *= 0.5
                du = best[1] * du
            dnorm = np.linalg.norm(du[tmask])
            u, Rn = _apply(u, Rn, du)
            Du += du
            lam += dlam
        sol.iterations += it
        if not converged:
            u, Rn, lam = u0, Rn0, lam0
            model.trial = {}
            step -= 1
            cuts += 1
            if cuts > 8:
                sol.completion = "limit_point" if lam_max > lam + 1e-12 else "not_converged"
                break
            if mode == "load":
                dlam_load /= 2
                if limit and dlam_load < 1e-4:
                    # the load no longer rises: a plastic mechanism (limit point) under load control
                    sol.completion = "limit_point"
                    break
                if min_step is not None and dlam_load < min_step / steps:
                    sol.completion = "not_converged"         # the step became smaller than the smallest allowed
                    break
            elif mode == "arc_length":
                dl /= 2
            else:
                sol.completion = "not_converged"
                break
            continue
        if limit:
            ratio, what = limit_ratio(model, sys, u, limit)
            tl = limit.get("tolerance", 0.02)
            if ratio > 1.0 + 1e-9 and tries < 12:
                # past the limit: the same step, shorter, by the secant of the ratio
                frac = min(max((1.0 - tl / 2 - r_prev) / max(ratio - r_prev, 1e-12), 0.05), 0.9)
                u, Rn, lam = u0, Rn0, lam0
                model.trial = {}
                step -= 1
                tries += 1
                if mode == "load":
                    dlam_load *= frac
                elif mode == "arc_length":
                    dl *= frac
                else:
                    dstep *= frac
                continue
            tries = 0
            r_old, r_prev = r_prev, ratio
            sol.limit_ratio, sol.limit_what = ratio, what
            if ratio >= 1.0 - tl:
                sol.stopped = what
        if mode == "arc_length" and lam > 1.0 + 1e-12:
            # shorten the last step so that the stored results are at lambda = 1
            u, Rn, lam = u0, Rn0, lam0
            model.trial = {}
            step -= 1
            finishing = True
            dlam_load = 1.0 - lam0
            continue
        cuts = 0
        if abs(lam - 1.0) < 1e-9:
            lam = 1.0
        model.commit()
        contact.committed(sys, u)
        du_prev = Du
        lam_max = max(lam_max, lam)
        sol.u, sol.Rn, sol.load_factor, sol.max_load_factor, sol.steps = u, Rn, lam, lam_max, step
        sol.springs_nonlinear = max(sol.springs_nonlinear, nonlin)
        if control is not None:
            sol.path.append((lam, u[control]))
        if mode == "displacement":
            tgt_prev = u[control]
        if on_step:
            on_step(sol)
        if lam >= 1.0 - 1e-12:
            break
        if getattr(sol, "stopped", None):
            sol.completion = "incomplete"
            break
        if mode == "load" and dlam_load < 1.0 / steps and it <= grow_iter:
            if not (limit and r_prev > 0.9):
                dlam_load = min(2 * dlam_load, 1.0 / steps)
            elif r_prev - r_old < 0.25 * (1.0 - limit.get("tolerance", 0.02) / 2 - r_prev):
                # close to the limit, but the last step moved the ratio little: a longer step (by the secant)
                dlam_load = min(2 * dlam_load, 1.0 / steps)
        if mode == "load" and step >= 50 * steps:
            sol.completion = "incomplete"
            break
        if mode == "arc_length":
            dl *= min(max(np.sqrt(5.0 / max(it - 1, 1)), 0.5), 1.5) if (path or {}).get("adaptive", True) else 1.0
        if mode == "displacement" and abs(tgt_prev) >= abs(target) * (1 - 1e-9):
            sol.completion = "incomplete"
            break
        if max_steps is not None and step >= max_steps:
            sol.completion = "limit_point" if lam_max > lam + 1e-9 else "incomplete"
            break
    # final state: residual for the reactions and the element results
    lam = sol.load_factor
    fint, _, _ = model.evaluate(sol.u, sol.Rn, scaled(lam), tangent=False, sol=sol)
    sol.residual = fint - (P0 + lam * P1)
    sol.model = model
    sol.factors = scaled(lam)
    return sol


def limit_ratio(model, sys, u, limit):
    """Largest ratio of a CBFEM limit at the trial state of the model, and what it is."""
    best, what = 0.0, None
    ps = limit.get("plastic_strain")
    if ps:
        for c in sys.continua:
            new = model.trial.get(id(c))
            if new is not None and "peeq" in new:
                r = float(np.max(new["peeq"])) / ps
                if r > best:
                    best, what = r, f"plastic strain {ps:g} in element {c.row['id']}"
    dl = limit.get("deformation")
    if dl:
        dofs = dl["dofs"]
        d = abs(u[dofs[0]] - (u[dofs[1]] if len(dofs) > 1 else 0.0))
        r = d / dl["value"]
        if r > best:
            best, what = r, f"deformation {dl['value']:g}"
    cl = limit.get("connector", 1.0)
    if cl:
        for s in sys.springs:
            if s.conn is None:
                continue
            f, _ = s.connector_state(s.deformation(u), sys.k_fixed, tangent=False)
            r = s.conn.ratio(f[:3]) / cl
            if r > best:
                best, what = r, f"{s.conn.kind} {s.row['id'] if s.row is not None else ''}"
    return best, what
