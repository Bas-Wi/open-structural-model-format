"""Material nonlinearity of Beams: plasticity in fibres over the cross-section.

The elastic law of the Beam element stays as it is (its stiffness Kc on the local deformations d, with shear
deformation and taper where it has them). The fibres add what plasticity takes away:

    f = Kc d - sum over sections and fibres of B^T p a (E eps - sigma(eps))

with eps = u' - y v'' - z w'' the strain of a fibre at (y, z) from the Euler-Bernoulli kinematics of d, and
sigma the stress of a one-dimensional elastic-plastic law with linear isotropic hardening. Five Gauss-Lobatto
sections per element, so that the ends (where hinges form) are sections. Torsion and shear stay elastic.

Fibres are made for the parametric Sections rectangle, i_section and rectangular_hollow. Other Sections, Beams
with releases, tapered Beams, bars and cables stay elastic.
"""
from __future__ import annotations

import numpy as np

LOBATTO = (np.array([0.0, 0.5 - np.sqrt(21) / 14, 0.5, 0.5 + np.sqrt(21) / 14, 1.0]),
           np.array([1 / 20, 49 / 180, 32 / 90, 49 / 180, 1 / 20]))


def _rect(y0, y1, z0, z1, ny, nz):
    ys = y0 + (np.arange(ny) + 0.5) * (y1 - y0) / ny
    zs = z0 + (np.arange(nz) + 0.5) * (z1 - z0) / nz
    Y, Z = np.meshgrid(ys, zs)
    a = np.full(Y.size, (y1 - y0) / ny * (z1 - z0) / nz)
    return Y.ravel(), Z.ravel(), a


def fibres(section):
    """(y, z, area) of the fibres of a parametric Section, about its centroid; None when the shape is unknown."""
    if section.get("definition") != "parametric":
        return None
    s = section["shape"]
    k = s["kind"]
    if k == "rectangle":
        parts = [_rect(-s["b"] / 2, s["b"] / 2, -s["h"] / 2, s["h"] / 2, 12, 24)]
    elif k == "i_section":
        h, b, tw, tf = s["h"], s["b"], s["t_w"], s["t_f"]
        parts = [_rect(-b / 2, b / 2, h / 2 - tf, h / 2, 12, 4), _rect(-b / 2, b / 2, -h / 2, -h / 2 + tf, 12, 4),
                 _rect(-tw / 2, tw / 2, -h / 2 + tf, h / 2 - tf, 2, 24)]
    elif k == "rectangular_hollow":
        h, b, tw, tf = s["h"], s["b"], s["t_w"], s["t_f"]
        parts = [_rect(-b / 2, b / 2, h / 2 - tf, h / 2, 12, 3), _rect(-b / 2, b / 2, -h / 2, -h / 2 + tf, 12, 3),
                 _rect(-b / 2, -b / 2 + tw, -h / 2 + tf, h / 2 - tf, 3, 20), _rect(b / 2 - tw, b / 2, -h / 2 + tf, h / 2 - tf, 3, 20)]
    else:
        return None
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(3))


def strain_matrix(L, s):
    """B (3, 12): [u', v'', w''] at the relative position s from the local deformations of the two ends."""
    B = np.zeros((3, 12))
    B[0, 0], B[0, 6] = -1 / L, 1 / L
    n = [(-6 + 12 * s) / L ** 2, (-4 + 6 * s) / L, (6 - 12 * s) / L ** 2, (-2 + 6 * s) / L]
    B[1, 1], B[1, 5], B[1, 7], B[1, 11] = n                      # v, rz
    B[2, 2], B[2, 4], B[2, 8], B[2, 10] = n[0], -n[1], n[2], -n[3]   # w, -ry
    return B


class FibreBeam:
    def __init__(self, beam, section, f_y, hardening):
        self.b = beam
        self.E = beam.mat["elastic_modulus"]
        self.fy, self.H = f_y, hardening
        y, z, a = fibres(section)
        self.p = np.stack([np.ones_like(y), -y, -z], axis=1)          # (f, 3)
        self.a = a
        self.L = beam.L
        self.B = [strain_matrix(self.L, s) for s in LOBATTO[0]]
        self.w = LOBATTO[1] * self.L

    def new(self):
        g, f = len(self.B), len(self.a)
        return dict(ep=np.zeros((g, f)), peeq=np.zeros((g, f)), a=np.zeros(0))

    def law(self, d, hist, tangent=True):
        """Local forces (12), tangent and new history for the local deformations d."""
        b, E, H = self.b, self.E, self.H
        fl = b.Kc @ d
        Kt = b.Kc.copy() if tangent else None
        new = dict(ep=hist["ep"].copy(), peeq=hist["peeq"].copy(), a=hist["a"])
        for g, (B, w) in enumerate(zip(self.B, self.w)):
            e = B @ d
            eps = self.p @ e
            st = E * (eps - hist["ep"][g])
            over = np.abs(st) - (self.fy + H * hist["peeq"][g])
            pl = over > 0
            if not pl.any():
                continue
            dl = np.where(pl, over / (E + H), 0.0)
            sg = np.sign(st)
            sig = st - E * dl * sg
            new["ep"][g] = hist["ep"][g] + dl * sg
            new["peeq"][g] = hist["peeq"][g] + dl
            defect = (E * eps - sig) * self.a                           # what plasticity takes away
            fl = fl - w * (B.T @ (self.p.T @ defect))
            if tangent:
                dE = np.where(pl, E - E * H / (E + H), 0.0) * self.a
                Kt -= w * (B.T @ ((self.p.T * dE) @ self.p) @ B)
        return fl, Kt, new


def make(beam, pkg):
    """A FibreBeam for a Beam that can be plastic, else None."""
    if beam.axial_only or beam.cable or beam.released or beam.sec_j is not None:
        return None
    mobj = pkg.obj(beam.prop["material"])
    fy = (mobj.get("strength") or {}).get("f_y")
    if fy is None:
        return None
    sec = pkg.obj(beam.prop["section_i"])
    if fibres(sec) is None:
        return None
    return FibreBeam(beam, sec, fy, ((mobj.get("extensions") or {}).get("osmf_solver") or {}).get("hardening_modulus", 0.0))
