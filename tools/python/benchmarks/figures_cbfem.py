"""Figures of the CBFEM joints (chapters 4 to 12 of the IDEA StatiCa verification book): the joint in 3D with the plastic
strain on the deformed plates, the welds and bolts with their utilisation, and the load against the displacement of
the loaded end. Dutch captions, as all example documents."""
from __future__ import annotations

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                      # noqa: E402
from matplotlib import cm, colors                                    # noqa: E402
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection  # noqa: E402

from .figures import ACC, COMPRESSION, GREY, INK, _save             # noqa: E402

UNIT = {"fx": ("kN", 1e3), "fy": ("kN", 1e3), "fz": ("kN", 1e3), "mx": ("kNm", 1e3), "my": ("kNm", 1e3), "mz": ("kNm", 1e3)}
DUNIT = {"fx": ("mm", 1e3), "fy": ("mm", 1e3), "fz": ("mm", 1e3), "mx": ("mrad", 1e3), "my": ("mrad", 1e3), "mz": ("mrad", 1e3)}


def _data(k):
    run, J = k["run"], k["J"]
    c = run.case()
    am = run.am
    X = np.asarray(am.xyz, float)
    if c.u is None and c.subs:                   # a buckling case: the first mode, scaled to 1
        attrs, q, phi = c.subs[0]
        U = np.asarray(phi, float).reshape(-1, 6)[:, :3]
        U = U / max(float(np.abs(U).max()), 1e-30)
    else:
        U = c.u.reshape(-1, 6)[:, :3]
        q = c.quantities
    ps = q.get("shell_plastic_strain")
    eps = {eid: float(np.max(v)) for eid, v in zip(ps["rows"], ps["values"])} if ps else {}
    els = {e["id"]: e for e in am.elements}
    conn = {}
    if "connector_check" in q:
        cc = q["connector_check"]
        conn = {eid: v for eid, v in zip(cc["rows"], cc["values"])}
    return run, J, c, am, X, U, eps, els, conn


def view3d(k, folder, name, title, view=(22, -58), scale=None, caption=""):
    run, J, c, am, X, U, eps, els, conn = _data(k)
    size = float(np.ptp(X, axis=0).max())
    umax = float(np.abs(U).max()) or 1.0
    s = scale if scale is not None else 0.04 * size / umax
    Y = X + s * U
    polys, vals, tint = [], [], []
    tints = ["#dfe6ee", "#c9d6e3", "#e8e2d6", "#d5e3da"]
    for ip, p in enumerate(J.plates.values()):
        for eid in p.elements:
            idx = [am.node_index[n] for n in els[eid]["nodes"]]
            polys.append(Y[idx] * 1e3)
            vals.append(eps.get(eid, 0.0) * 100)
            tint.append(colors.to_rgba(tints[ip % len(tints)]))
    vals = np.array(vals)
    norm = colors.Normalize(0.0, 5.0)
    cmap = plt.get_cmap("YlOrRd")
    face = cmap(norm(np.minimum(vals, 5.0)))
    el = vals < 1e-4
    face[el] = np.array(tint)[el]
    fig = plt.figure(figsize=(7.4, 5.4))
    ax = fig.add_subplot(111, projection="3d")
    ax.computed_zorder = False                      # welds and bolts drawn over the plates
    ax.add_collection3d(Poly3DCollection(polys, facecolors=face, edgecolors="#6b7785", linewidths=0.08, zorder=1))
    # welds (by plastic strain) and bolts (by utilisation)
    wl, wc, bl, bc = [], [], [], []
    for w in J.welds:
        for eid in w["elements"]:
            a, b = (am.node_index[n] for n in els[eid]["nodes"])
            v = conn.get(eid)
            wl.append([Y[a] * 1e3, Y[b] * 1e3 + 1e-3])
            wc.append(0.0 if v is None else min(v[1] / 0.05, 1.0))
    for bt in J.bolts:
        for eid in bt["elements"]:
            e = els[eid]
            idx = [am.node_index[n] for n in e["nodes"]]
            v = conn.get(eid)
            u = 0.0 if v is None else min(v[0], 1.0)
            if len(idx) == 2:
                bl.append([Y[idx[0]] * 1e3, Y[idx[1]] * 1e3])
            else:
                nrm = np.asarray(e.get("x_axis", [0, 0, 1.0]))
                bl.append([Y[idx[0]] * 1e3, (Y[idx[0]] - 0.03 * nrm) * 1e3])
            bc.append(u)
    if wl:
        ax.add_collection3d(Line3DCollection(wl, colors=plt.get_cmap("cool")(np.array(wc)), linewidths=2.2, zorder=3))
    if bl:
        ax.add_collection3d(Line3DCollection(bl, colors=plt.get_cmap("viridis")(np.array(bc)), linewidths=3.5, zorder=4))
    lo, hi = Y.min(axis=0) * 1e3, Y.max(axis=0) * 1e3
    ext = hi - lo
    pad = 0.04 * ext.max()
    ext = np.maximum(ext, 0.12 * ext.max())          # a flat joint keeps some depth in the picture
    mid = (lo + hi) / 2
    ax.set_xlim(mid[0] - ext[0] / 2 - pad, mid[0] + ext[0] / 2 + pad)
    ax.set_ylim(mid[1] - ext[1] / 2 - pad, mid[1] + ext[1] / 2 + pad)
    ax.set_zlim(mid[2] - ext[2] / 2 - pad, mid[2] + ext[2] / 2 + pad)
    ax.set_box_aspect(tuple(ext + 2 * pad), zoom=1.15)
    for a_ in (ax.xaxis, ax.yaxis, ax.zaxis):
        a_.pane.set_visible(False)
        a_._axinfo["grid"]["color"] = (0.85, 0.85, 0.85, 0.6)
    ax.tick_params(labelsize=7)
    ax.view_init(*view)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_zlabel("z (mm)")
    ax.set_title(title)
    sm = cm.ScalarMappable(norm=norm, cmap=cmap)
    ax.set_position([0.0, 0.0, 0.84, 0.95])
    cax = fig.add_axes([0.93, 0.25, 0.015, 0.45])
    fig.colorbar(sm, cax=cax, label="plastische rek in de platen (%)")
    path = _save(fig, folder, name)
    cap = (f"{caption} Vervorming {s:.0f} keer vergroot, bij de ontwerpweerstand. De kleur van de platen is de grootste plastische rek "
           f"over de dikte (grijs- en blauwtinten per plaat: elastisch; geel tot rood: plastisch tot 5 %). " + ("Lassen zijn lijnen, van blauw (elastisch) naar paars (5 % plastische rek in de las). " if wl else "")
           + ("Bouten zijn dikke lijnen, van paars (onbelast) naar geel (100 % benut). " if bl else ""))
    return path, cap


def path_plot(ks, folder, name, title, refs=(), labels=None, caption=""):
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for i, k in enumerate(ks):
        c = k["run"].case()
        P = getattr(c, "path", None)
        if P is None or len(P) < 2:
            continue
        P = np.asarray(P)
        fu, ff = UNIT[k["comp"]]
        du, df = DUNIT[k["comp"]]
        sign = np.sign(k["F"]) or 1.0
        lab = labels[i] if labels else "rekenkern"
        ax.plot(sign * P[:, 1] * df, P[:, 0] * abs(k["F"]) / ff, "o-", ms=2.5, lw=1.2, color=[ACC, COMPRESSION, INK, GREY][i % 4], label=lab)
        ax.plot([sign * P[-1, 1] * df], [k["R"] / ff], "s", color=[ACC, COMPRESSION, INK, GREY][i % 4], ms=6)
    for val, text, st in refs:
        ax.axhline(val, color=INK, lw=0.9, ls=st)
        ax.text(ax.get_xlim()[1] if ax.lines else 0, val, " " + text, va="bottom", ha="right", fontsize=7)
    k0 = ks[0]
    fu, _ = UNIT[k0["comp"]]
    du, _ = DUNIT[k0["comp"]]
    ax.set_xlabel(f"verplaatsing van het belaste einde ({du})")
    ax.set_ylabel(f"belasting ({fu})")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.set_title(title)
    if labels and any(labels):
        ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    return _save(fig, folder, name), (caption + " Het vierkantje is de ontwerpweerstand: daar bereikt het eerste onderdeel zijn grens.").strip()


def weld_plot(k, folder, name, title, caption=""):
    """Plastic strain and stress utilisation along every weld."""
    run, J, c, am, X, U, eps, els, conn = _data(k)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    for i, w in enumerate(J.welds):
        if w.get("butt"):
            continue
        P = np.array([X[am.node_index[els[e]["nodes"][1]]] for e in w["elements"]])
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))] * 1e3
        v = np.array([conn[e] for e in w["elements"]])
        col = plt.get_cmap("tab10")(i % 10)
        a1.plot(s, v[:, 0] * 100, "-", color=col, lw=1.2, label=w["name"])
        a2.plot(s, v[:, 1] * 100, "-", color=col, lw=1.2)
    a1.set_xlabel("plaats langs de las (mm)")
    a1.set_ylabel("spanning / sterkte (%)")
    a1.set_ylim(0, 110)
    a2.set_xlabel("plaats langs de las (mm)")
    a2.set_ylabel("plastische rek in de las (%)")
    a2.axhline(5.0, color=INK, lw=0.8, ls="--")
    a2.set_ylim(bottom=0)
    a1.legend(fontsize=6)
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    return _save(fig, folder, name), (caption + " Links de spanning in de keel volgens de richtingsmethode als deel van f_u/(β_w γ_M2), "
                                      "rechts de plastische rek; de grens is 5 %.").strip()


def bolt_plot(k, folder, name, title, caption=""):
    run, J, c, am, X, U, eps, els, conn = _data(k)
    names, ten, she, ut = [], [], [], []
    for bt in J.bolts:
        for j, eid in enumerate(bt["elements"]):
            v = conn[eid]
            names.append(bt["name"] + (f" ({j + 1})" if len(bt["elements"]) > 1 else ""))
            ten.append(v[2] / 1e3)
            she.append(v[3] / 1e3)
            ut.append(v[0] * 100)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 0.9 + 0.22 * len(names)), gridspec_kw={"width_ratios": [1.4, 1]})
    y = np.arange(len(names))
    a1.barh(y - 0.2, ten, 0.38, color=ACC, label="trek")
    a1.barh(y + 0.2, she, 0.38, color=COMPRESSION, label="afschuiving")
    a1.set_yticks(y, names, fontsize=6)
    a1.invert_yaxis()
    a1.set_xlabel("kracht per bout of snedevlak (kN)")
    a1.legend(fontsize=7)
    a2.barh(y, ut, 0.6, color=INK)
    a2.axvline(100, color=ACC, lw=0.9, ls="--")
    a2.set_yticks(y, [""] * len(names))
    a2.invert_yaxis()
    a2.set_xlabel("benutting (%)")
    fig.suptitle(title, fontsize=9)
    fig.tight_layout()
    return _save(fig, folder, name), (caption + " De benutting is de grootste van trek, afschuiving met trek (tabel 3.4 van EN 1993-1-8), stuik en "
                                      "doorponsen; bij voorgespannen bouten de verhouding tot de glijweerstand.").strip()


def generic(fn, folder):
    """All figures of one benchmark function from idea_welds.KEEP (or idea_bolts)."""
    from .idea_welds import KEEP
    ks = KEEP.pop(fn.__name__, [])
    out = []
    spec = getattr(fn, "figures", {})
    for i, k in enumerate(ks):
        tag = f"-{i + 1}" if len(ks) > 1 else ""
        lab = k.get("label", "")
        if k.get("mode"):                       # the first buckling mode of a linear_buckling task
            out.append(view3d(k, folder, f"knikvorm{tag}", f"Eerste knikvorm {lab}".strip(), view=k.get("view", spec.get("view", (22, -58))),
                              caption=k.get("caption", "De eerste knikvorm uit de knikanalyse (linear_buckling), geschaald.")))
            continue
        out.append(view3d(k, folder, f"verbinding{tag}", f"{lab} bij de ontwerpweerstand".strip(), view=k.get("view", spec.get("view", (22, -58))),
                          caption=k.get("caption", "")))
        if any(not w.get("butt") for w in k["J"].welds):
            out.append(weld_plot(k, folder, f"lassen{tag}", f"Lassen {lab}".strip()))
        if k["J"].bolts:
            out.append(bolt_plot(k, folder, f"bouten{tag}", f"Bouten {lab}".strip()))
    ks = [k for k in ks if not k.get("mode")]
    if ks:
        out.append(path_plot(ks, folder, "last-verplaatsing", "Belasting tegen verplaatsing van het belaste einde",
                             refs=spec.get("refs", ()), labels=[k.get("label", "") for k in ks] if len(ks) > 1 else None))
    return out


def register():
    """Adds the CBFEM examples to figures.FIGURES and lets their benchmarks keep their runs."""
    from . import figures, idea_bases, idea_bolts, idea_buckling, idea_frames, idea_hollow, idea_welds
    idea_welds.RECORD = True
    for mod in (idea_welds, idea_bolts, idea_buckling, idea_hollow, idea_bases, idea_frames):
        for fn in mod.BENCHMARKS:
            figures.FIGURES[fn.__name__] = generic
