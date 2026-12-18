"""Analysis Types: linear and nonlinear static, linear buckling and modal."""
from __future__ import annotations

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

DENSE_LIMIT = 1500


class Solution:
    def __init__(self, sys, u, factors, geometric=False, Kg=None, completion="complete", springs_nonlinear=0, iterations=1):
        self.sys, self.u, self.factors = sys, u, factors
        self.geometric, self.Kg = geometric, Kg
        self.completion, self.springs_nonlinear, self.iterations = completion, springs_nonlinear, iterations
        self.load_factor = 1.0



def factor(K):
    """LU factors of a stiffness matrix. A symmetric matrix is factored in symmetric mode with a minimum degree
    ordering of K + K^T and pivots on the diagonal: two to four times faster than the default (COLAMD, partial
    pivoting) on shell models, with half the fill. Without pivoting a nearly singular tangent can break down, so a
    solve that is not finite or whose residual is not small against the right-hand side is refined once and then
    repeated with the default factors. (The penalty of fixed DOFs, 1e6 times the stiffness, keeps the residual of
    any direct solve at about 1e-2 of the right-hand side; the check is meant for a breakdown, not for rounding.)"""
    K = K.tocsc()
    d = K - K.T
    if d.nnz == 0 or abs(d).max() <= 1e-12 * abs(K).max():
        try:
            return _Checked(K, spla.splu(K, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True)))
        except RuntimeError:
            pass
    return spla.splu(K)


class _Checked:
    def __init__(self, K, lu):
        self.K, self.lu, self.full = K, lu, None

    def solve(self, b):
        if self.full is not None:
            return self.full.solve(b)
        x = self.lu.solve(b)
        nb = np.linalg.norm(b)
        r = b - self.K @ x
        if not np.all(np.isfinite(x)) or np.linalg.norm(r) > 0.5 * nb:
            x = x + self.lu.solve(r)
            r = b - self.K @ x
            if not np.all(np.isfinite(x)) or np.linalg.norm(r) > 0.5 * nb:
                self.full = spla.splu(self.K)
                return self.full.solve(b)
        return x


def _reduce(sys, K):
    T = sys.T
    return (T.T @ K @ T).tocsc()


class SingularModel(RuntimeError):
    pass


def _stabilise(Kr):
    """Give DOFs without any stiffness (for example the rotations of a truss node) a unit stiffness."""
    d = Kr.diagonal()
    scale = np.abs(d).max() if d.size else 1.0
    rowsum = np.asarray(abs(Kr).sum(axis=1)).ravel()
    dead = rowsum <= 1e-14 * scale
    if dead.any():
        Kr = Kr + sp.diags(np.where(dead, scale, 0.0))
    return Kr.tocsc(), dead


def _solve(Kr, r):
    Kr, dead = _stabilise(Kr)
    r = np.where(dead, 0.0, r)
    if Kr.shape[0] == 0:
        return np.zeros(0)
    try:
        return spla.splu(Kr).solve(r)
    except RuntimeError as e:
        raise SingularModel("the stiffness matrix is singular: the model is a mechanism or is not supported enough "
                            "(check the supports, the releases and elements that are not connected)") from e


def spring_state(sys, u, factors):
    """Global internal force and tangent matrices of all springs at displacement u."""
    if getattr(sys, "_Klin", None) is None:
        sys.K_linear()                      # sets k_fixed
    kf = sys.k_fixed
    f = np.zeros(sys.ndof)
    mats = []
    nonlin = 0
    for s in sys.springs:
        shift = None
        if s.ground_shift:
            shift = sum((fac * s.ground_shift[lc] for lc, fac in factors.items() if lc in s.ground_shift), np.zeros(6))
        d = s.deformation(u, shift)
        if s.conn is not None:
            fl, Kl = s.connector_state(d, kf)
            np.add.at(f, s.dofs, s.Bm.T @ fl)
            mats.append((s.dofs, s.Bm.T @ Kl @ s.Bm))
            nonlin = 1
            continue
        if s.mu is not None:
            fl, Kl = s.friction_state(d, kf)
            kt = np.diag(Kl).copy()
            np.add.at(f, s.dofs, s.Bm.T @ fl)
            mats.append((s.dofs, s.Bm.T @ Kl @ s.Bm))
            if s.sliding:
                nonlin = 1
        else:
            fl, kt = s.state(d, kf)
            np.add.at(f, s.dofs, s.Bm.T @ fl)
            mats.append((s.dofs, s.Ke(kt)))
        if s.nonlinear:
            _, k0 = s.state(np.zeros(6), kf)
            # not acting with its stiffness k: compare with the linear law
            for i, b in enumerate(s.beh):
                if isinstance(b, dict) and b.get("behaviour") not in ("free", "fixed", "linear"):
                    k = b.get("k", k0[i] / max(s.factor, 1e-300)) * s.factor
                    if abs(fl[i] - k * d[i]) > 1e-9 * max(1.0, abs(k * d[i])):
                        nonlin = 1
    return f, sys.assemble(mats), nonlin


def geometric_matrix(sys, u, factors):
    mats = []
    for b in sys.beams:
        if not b.active:
            continue
        N = b.axial(u, b.local_loads(factors))
        if N:
            mats.append((b.dofs, b.Kg(N)))
    for c in sys.continua:
        kg = c.Kg(u, factors)
        if kg is not None:
            mats.append((c.dofs, kg))
    return sys.assemble(mats)


def solve_static(sys, factors, geometric=False, tol=1e-9, max_iter=60, u0=None):
    """Static equilibrium. Nonlinear DOF behaviours and one-way members are always iterated [R32];
    `geometric` adds second-order theory: the geometric stiffness of the axial forces, iterated."""
    P = sys.load_vector(factors)
    up = sys.prescribed_vector(factors)
    for s in sys.springs:
        s.slip = np.zeros(2)                 # friction: every static Case starts without slip
        if s.conn is not None:
            s.conn.reset()
    from . import contact
    contact.reset(sys)
    u = up.copy() if u0 is None else u0.copy()
    T = sys.T
    Kg = sp.csr_matrix((sys.ndof, sys.ndof))
    completion = "complete"
    nonlin = 0
    need_iter = geometric or any(s.nonlinear for s in sys.springs) or any(b.one_way for b in sys.beams)
    friction = any(s.mu is not None for s in sys.springs)
    it = 0
    for it in range(1, max_iter + 1):
        K = sys.K_linear()
        contact.update(sys, u, it, last=25)      # finite sliding: the pairing follows the deformation
        fs, Ks, nonlin = spring_state(sys, u, factors)
        Kt = K + Ks + Kg
        # total form: the spring law is affine around u (fs = Ks u + f0), which avoids the round-off of P - K u
        rhs = P - (fs - Ks @ u) - Kt @ up
        u_new = up + T @ _solve(_reduce(sys, Kt), T.T @ rhs)
        du = u_new - u
        if friction and it > 1:
            # contact with friction: shorten the step while the residual does not go down
            def resid(v):
                return np.linalg.norm(T.T @ (P - (K + Kg) @ v - spring_state(sys, v, factors)[0]))
            r0, alpha, best = resid(u), 1.0, None
            for _ in range(6):
                rn = resid(u + alpha * du)
                if best is None or rn < best[0]:
                    best = (rn, alpha)
                if rn <= r0 * (1 + 1e-9):            # not worse: a point that goes from sliding back to sticking
                    break
                alpha *= 0.5
            du = best[1] * du
            u_new = u + du
        u = u_new
        changed = False
        for b in sys.beams:                      # strut and tie
            if b.one_way:
                if b.active:
                    N = b.axial(u, b.local_loads(factors))
                    act = N * b.one_way >= 0
                else:
                    e = b.A @ u[b.dofs]
                    act = (e[6] - e[0]) * b.one_way > 0
                if act != b.active:
                    b.active, changed = act, True
        if changed:
            sys.invalidate()
            nonlin = 1
        if geometric:
            Kg_new = geometric_matrix(sys, u, factors)
            dk = abs(Kg_new - Kg).max() if Kg_new.nnz or Kg.nnz else 0.0
            Kg = Kg_new
        if not need_iter:
            break
        nu = np.linalg.norm(u)
        if it > 1 and not changed and np.linalg.norm(du) <= tol * max(nu, 1e-30):
            if not geometric or dk <= 1e-9 * max(abs(Kt).max(), 1e-30):
                break
    else:
        completion = "not_converged"
    if geometric:
        # one more consistent solve is not needed: u and Kg belong together within the tolerance
        pass
    return Solution(sys, u, factors, geometric, Kg if geometric else None, completion, nonlin, it)


def _eig_largest(A, M, k):
    """Largest eigenvalues mu of A x = mu M x (M positive definite), with vectors."""
    n = A.shape[0]
    M, dead = _stabilise(M)
    if n <= DENSE_LIMIT or k >= n - 1:
        w, v = sla.eigh(A.toarray(), M.toarray())
        order = np.argsort(-w)
        return w[order], v[:, order]
    k_eff = min(max(2 * k, k + 4), n - 2)
    lu = spla.splu(M)
    op = spla.LinearOperator((n, n), matvec=lambda x: lu.solve(A @ x))
    w, v = spla.eigs(op, k=k_eff, which="LR")
    order = np.argsort(-w.real)
    return w.real[order], v.real[:, order]


def solve_buckling(sys, factors, modes):
    """Linear buckling: (K + lambda Kg) phi = 0 with Kg from the linear solution of the Case loads."""
    base = solve_static(sys, factors)
    Kg = geometric_matrix(sys, base.u, factors)
    _, Ks, _ = spring_state(sys, base.u, factors)
    Kr = _reduce(sys, sys.K_linear() + Ks)
    Gr = _reduce(sys, Kg)
    mu, vec = _eig_largest(-Gr, Kr, modes)
    out = []
    pos = [i for i in range(len(mu)) if mu[i] > 1e-12 * max(abs(mu).max(), 1e-300)]
    neg = [i for i in range(len(mu) - 1, -1, -1) if mu[i] < -1e-12 * max(abs(mu).max(), 1e-300)]
    for i in (pos + neg)[:modes]:
        phi = sys.T @ vec[:, i]
        out.append((1.0 / mu[i], _normalise(phi)))
    return base, out


def _mass(sys, consistent=True):
    return sys.mass_matrix(consistent)


def solve_modal(sys, modes, consistent=True, info=None):
    """Natural frequencies and modes: K phi = omega^2 M phi. A shift keeps the factorisation possible when the
    structure can move freely; such rigid-body modes come out with a frequency of (nearly) zero.
    Returns [(frequency in Hz, mode)], and fills `info` with the participation factors and effective masses."""
    _, Ks, _ = spring_state(sys, np.zeros(sys.ndof), {})
    M = _mass(sys, consistent)
    Kr = _reduce(sys, sys.K_linear() + Ks)
    Mr = _reduce(sys, M)
    kd, md = Kr.diagonal(), Mr.diagonal()
    pos = md > 0
    if not pos.any():
        return []
    sigma = 1e-7 * np.max(kd[pos] / md[pos]) if pos.any() else 0.0
    n_mass = int(np.linalg.matrix_rank(Mr.toarray())) if Mr.shape[0] <= DENSE_LIMIT else int(pos.sum())
    modes = min(modes, n_mass)
    mu, vec = _eig_largest(Mr, Kr + sigma * Mr, modes)
    out = []
    R = np.zeros((sys.ndof, 3))
    for k in range(3):
        R[k::6, k] = 1.0
    total = np.array([R[:, k] @ (M @ R[:, k]) for k in range(3)])
    for i in range(min(modes, len(mu))):
        if mu[i] <= 0:
            break
        w2 = max(1.0 / mu[i] - sigma, 0.0)
        phi = sys.T @ vec[:, i]
        phi = _normalise(phi)
        f = np.sqrt(w2) / (2 * np.pi)
        if f < 1e-3 * np.sqrt(sigma * 1e7) / (2 * np.pi) * 1e-2:
            f = 0.0
        out.append((f, phi))
        if info is not None:
            mg = phi @ (M @ phi)
            gam = np.array([phi @ (M @ R[:, k]) for k in range(3)]) / mg
            info.append(dict(frequency=f, modal_mass=mg, participation=gam, effective_mass=gam ** 2 * mg, total_mass=total))
    return out


def cqc_rho(w, zeta):
    """Correlation of the modes for equal damping (Der Kiureghian)."""
    r = w[None, :] / w[:, None]
    return 8 * zeta ** 2 * (1 + r) * r ** 1.5 / ((1 - r ** 2) ** 2 + 4 * zeta ** 2 * r * (1 + r) ** 2)


def spectrum_value(points, T):
    """Spectral acceleration at period T: linear between the points, constant outside [R26]."""
    p = np.asarray(points, float)
    return float(np.interp(T, p[:, 0], p[:, 1]))


def solve_transient(sys, factors, load_time, dt, steps, damping=(0.0, 0.0), consistent=True, u0=None, v0=None,
                    beta=0.25, gamma=0.5, record=None):
    """Linear time history by Newmark (constant average acceleration by default).

    load_time   function t -> factor on the loads of `factors`
    damping     Rayleigh (alpha, beta): C = alpha M + beta K
    record      function (step, t, u, v, a) called after every step
    Returns the last (u, v, a)."""
    P = sys.load_vector(factors)
    T = sys.T
    _, Ks, _ = spring_state(sys, np.zeros(sys.ndof), {})
    K = _reduce(sys, sys.K_linear() + Ks)
    M = _reduce(sys, _mass(sys, consistent))
    K, dead = _stabilise(K)
    C = damping[0] * M + damping[1] * K
    Pr = T.T @ P
    n = K.shape[0]
    u = np.zeros(n) if u0 is None else T.T @ u0
    v = np.zeros(n) if v0 is None else T.T @ v0
    Ms, _ = _stabilise(M + 1e-12 * K)
    a = spla.splu(Ms.tocsc()).solve(load_time(0.0) * Pr - C @ v - K @ u)
    lu = spla.splu((K + gamma / (beta * dt) * C + M / (beta * dt * dt)).tocsc())
    for k in range(1, steps + 1):
        t = k * dt
        rhs = (load_time(t) * Pr + M @ (u / (beta * dt * dt) + v / (beta * dt) + (0.5 / beta - 1) * a)
               + C @ (gamma / (beta * dt) * u + (gamma / beta - 1) * v + dt * (gamma / (2 * beta) - 1) * a))
        un = lu.solve(rhs)
        an = (un - u) / (beta * dt * dt) - v / (beta * dt) - (0.5 / beta - 1) * a
        v = v + dt * ((1 - gamma) * a + gamma * an)
        u, a = un, an
        if record:
            record(k, t, T @ u, T @ v, T @ a)
    return T @ u, T @ v, T @ a


def solve_harmonic(sys, factors, frequencies, damping=(0.0, 0.0), zeta=None, consistent=True):
    """Steady-state response to loads factors * sin(2 pi f t): complex amplitudes per frequency (direct solution).
    `zeta` gives structural damping as a complex stiffness K (1 + 2 i zeta)."""
    P = sys.load_vector(factors)
    T = sys.T
    _, Ks, _ = spring_state(sys, np.zeros(sys.ndof), {})
    K = _reduce(sys, sys.K_linear() + Ks)
    M = _reduce(sys, _mass(sys, consistent))
    K, dead = _stabilise(K)
    out = []
    for f in frequencies:
        w = 2 * np.pi * f
        Z = (K * (1 + (2j * zeta if zeta else 0)) - w * w * M + 1j * w * (damping[0] * M + damping[1] * K)).tocsc()
        out.append(T @ spla.splu(Z).solve((T.T @ P).astype(complex)))
    return np.array(out)


def _normalise(phi):
    """Largest translation 1, with a positive sign."""
    t = phi.reshape(-1, 6)[:, :3]
    nrm = np.linalg.norm(t, axis=1)
    i = np.argmax(nrm)
    if nrm[i] == 0:
        return phi
    j = np.argmax(abs(t[i]))
    return phi / nrm[i] * np.sign(t[i, j])
