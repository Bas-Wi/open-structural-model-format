"""Figures for the extended example documents (matplotlib, optional: only `benchmarks.examples` imports this).

Every function takes the benchmark function after it has run (its attribute `keep` holds the run and the model)
and a folder, writes PNG files and returns [(path, caption)] with Dutch captions.
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                      # noqa: E402
from matplotlib.collections import LineCollection, PolyCollection   # noqa: E402
from matplotlib.colors import TwoSlopeNorm                           # noqa: E402
from matplotlib.tri import Triangulation                             # noqa: E402

DUTCH = {"chord left": "onderrand links", "chord right": "onderrand rechts", "diagonal": "diagonaal", "vertical": "verticaal",
         "diagonal left": "diagonaal links", "diagonal right": "diagonaal rechts"}
INK, ACC, GREY = "#1f2a36", "#c8553d", "#9aa5b1"
TENSION, COMPRESSION = "#c8553d", "#2b6cb0"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "figure.dpi": 100,
                     "axes.spines.top": False, "axes.spines.right": False})


def _save(fig, folder, name):
    path = Path(folder) / f"{name}.png"
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def _beam_mid(q, el, comp):
    v = np.asarray(q["values"])[q["rows"].index(el)]
    c = q["components"].split().index(comp)
    return float(v[v.shape[0] // 2, c]) if v.ndim == 2 else v[v.shape[0] // 2, c]


# ---------------------------------------------------------------------------------------------- truss bridge
def truss_bridge_project(fn, folder):
    from . import truss_bridge as tb
    k = fn.keep
    run, B, N, M = k["run"], k["B"], k["N"], k["M"]
    pos = {nid: np.array(p) for nid, p in zip(B.nodes["id"], B.nodes["position"])}
    els = {e["id"]: e for e in B.elements}
    by = {cr.attrs.get("label"): i for i, cr in enumerate(run.cases) if cr.attrs.get("analysis_model") == B.am["id"]}
    out = []

    # 1. the structure: elevation with the axial force under the permanent load, plan
    q = run.cases[by["self weight and deck"]].quantities["beam_force"]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(7.2, 4.6), gridspec_kw={"height_ratios": [1.15, 1]})
    side0 = [(key, el) for key, el in M.items() if key[0] == 0]
    nmax = max(abs(_beam_mid(q, el, "n")) for _, el in side0)
    for (_, kind, i), el in side0:
        a, b = (pos[n] for n in els[el]["nodes"])
        n = _beam_mid(q, el, "n")
        a1.plot([a[0], b[0]], [a[2], b[2]], color=TENSION if n > 0 else COMPRESSION, lw=0.8 + 4.5 * abs(n) / nmax, solid_capstyle="round")
        m = 0.5 * (a + b)
        if abs(n) > 0.04 * nmax:
            a1.text(m[0], m[2], f"{n / 1e3:.0f}", fontsize=6, ha="center", va="center", color=INK,
                    bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    for jn, J in tb.JOINTS.items():
        x = tb.PANEL * J["i"]
        a1.add_patch(plt.Circle((x, 0.0), 0.9, fill=False, ec=ACC, lw=1.4))
        a1.text(x, -1.6, jn, ha="center", va="top", color=ACC, fontsize=9, fontweight="bold")
    a1.plot([0], [0], marker=6, ms=9, color=INK)
    a1.plot([tb.PANEL * tb.NP], [0], marker=6, ms=9, color=INK)
    a1.set_aspect("equal")
    a1.set_xlim(-2, 62)
    a1.set_ylim(-2.8, 8.2)
    a1.set_xlabel("x (m)")
    a1.set_ylabel("z (m)")
    a1.set_title("Aanzicht van een hoofdligger: normaalkracht onder eigen gewicht en dek (kN; rood trek, blauw druk)")
    # plan
    for e in B.elements:
        a, b = (pos[n] for n in e["nodes"])
        if abs(a[2]) > 1e-6 or abs(b[2]) > 1e-6:
            continue
        lw, col = 0.6, GREY
        if abs(a[1]) == tb.HALF_W and abs(b[1]) == tb.HALF_W and a[1] == b[1]:
            lw, col = 2.0, INK
        elif abs(a[0] - b[0]) < 1e-9:
            lw, col = 1.2, INK
        elif abs(a[1] - b[1]) < 1e-9:
            lw, col = 0.9, "#55606e"
        a2.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=lw)
    a2.add_patch(plt.Rectangle((0, -tb.ROAD / 2), tb.PANEL * tb.NP, tb.ROAD, fc="#f2d0c4", ec="none", alpha=0.45, zorder=0))
    a2.text(30, 0, "rijbaan 7 m (Carriageway op de Load Plane)", ha="center", va="center", fontsize=7, color=ACC)
    a2.plot([12], [-3], marker="v", ms=7, color=ACC)
    a2.text(12.4, -3.1, "100 kN", fontsize=6.5, color=ACC, va="top")
    for jn, J in tb.JOINTS.items():
        a2.text(tb.PANEL * J["i"], -tb.HALF_W - 0.5, jn, ha="center", va="top", color=ACC, fontsize=8, fontweight="bold")
    a2.set_aspect("equal")
    a2.set_xlim(-2, 62)
    a2.set_ylim(-5.6, 5)
    a2.set_xlabel("x (m)")
    a2.set_ylabel("y (m)")
    a2.set_title("Bovenaanzicht van het dek: hoofdliggers, dwarsdragers, langsliggers (grijs) en windverband (dun)")
    fig.tight_layout()
    out.append((_save(fig, folder, "brug-overzicht"),
                "Het staafmodel. Boven: één hoofdligger met de normaalkracht onder eigen gewicht en 3 kN/m² op het dek; de lijndikte is de grootte. "
                "De onderrand is getrokken, de bovenrand gedrukt, en de diagonalen wisselen bij het midden van richting. Onder: het dek met de rijbaan "
                "en de puntlast van 100 kN die voor de statische controle gebruikt wordt."))

    # 2. deformed shape under the governing traffic placement of K1
    kc = by["traffic governing K1"]
    U = run.cases[kc].u.reshape(-1, 6)
    am = run.am
    fig, ax = plt.subplots(figsize=(7.2, 2.6))
    scale = 150.0
    for (_, kind, i), el in side0:
        a, b = els[el]["nodes"]
        P = np.array([pos[a], pos[b]])
        D = np.array([U[am.node_index[a]][:3], U[am.node_index[b]][:3]])
        ax.plot(P[:, 0], P[:, 2], color=GREY, lw=0.7)
        ax.plot(P[:, 0] + scale * D[:, 0], P[:, 2] + scale * D[:, 2], color=INK, lw=1.3)
    w = max(abs(U[am.node_index[n]][2]) for n in pos)
    ax.set_aspect("equal")
    ax.set_xlim(-2, 62)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("z (m)")
    ax.set_title(f"Vervorming in de maatgevende verkeersstand voor de diagonaal bij K1 ({scale:.0f} x vergroot; grootste zakking {w * 1000:.1f} mm)")
    out.append((_save(fig, folder, "brug-vervorming-verkeer-K1"),
                "De hoofdligger aan de kant van de zwaarste rijstrook in de verkeersstand die de grootste trek in de eerste diagonaal geeft. "
                "Grijs is de onvervormde ligger."))

    # 3. the governing traffic placements: influence surface and loads
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 5.0))
    for ax, jn, what in zip(axes, ("K1", "K2"), ("de normaalkracht in de diagonaal van veld 2", "de normaalkracht in de onderrand van veld 5")):
        conf = run.cases[by[f"traffic governing {jn}"]].placement
        P, I = conf["influence"]
        tri = Triangulation(P[:, 0], P[:, 1])
        lim = np.abs(I).max()
        cs = ax.tricontourf(tri, I, levels=np.linspace(-lim, lim, 21), cmap="RdBu_r", norm=TwoSlopeNorm(0.0, -lim, lim))
        ax.tricontour(tri, I, levels=[0.0], colors=INK, linewidths=0.6)
        F = np.array([f for _, f in conf["forces"]])
        X = np.array([p for p, _ in conf["forces"]])
        big = F > 2e4
        ax.scatter(X[~big, 0], X[~big, 1], s=2 + 40 * F[~big] / F.max(), c=INK, alpha=0.35, lw=0)
        ax.scatter(X[big, 0], X[big, 1], s=8 + 60 * F[big] / F.max(), c=ACC, lw=0)
        cb = fig.colorbar(cs, ax=ax, pad=0.01)
        cb.set_label("kracht per eenheidslast (N/N)")
        ax.set_xlabel("x (m)")
        ax.set_ylabel("y (m)")
        ax.set_title(f"{jn}: invloedsvlak van {what}")
    fig.tight_layout()
    out.append((_save(fig, folder, "brug-verkeersstanden"),
                "Het invloedsvlak over de rijbaan (rood: een last daar vergroot de trek) en de maatgevende stand van belastingmodel 1. "
                "Oranje stippen zijn de wielen van de tandemstelsels (vier punten per wiel), grijze stippen de gelijkmatige last, alleen waar het "
                "invloedsvlak ongunstig is. Bij K1 staan de tandems boven het tweede veld en ligt de gelijkmatige last alleen op het deel van de "
                "brug waar de diagonaal trek krijgt; bij K2 ligt alles in het midden."))

    # 4. joint meshes with the kinds of cut
    for jn, (S, geo, cuts, origin, J, jels) in k["locals_"].items():
        sam = run.ams[S.am["id"]]
        X = np.asarray(sam.xyz, float)
        xy = np.c_[X[:, 0] - origin[0], X[:, 2] - origin[1]]
        thick = {p["id"]: p["thickness"] for p in S.structural["shell_properties"]}
        fig, ax = plt.subplots(figsize=(7.2, 5.2))
        polys = [xy[[sam.node_index[n] for n in e["nodes"][:3]]] for e in sam.elements]
        tmap = {x["id"]: thick[x["property"]] for x in S.elements}
        ts = np.array([tmap[e["id"]] for e in sam.elements]) * 1000
        pc = PolyCollection(polys, array=ts, cmap="Greys", edgecolors="#ffffff", linewidths=0.15, clim=(0, ts.max() * 1.25))
        ax.add_collection(pc)
        cb = fig.colorbar(pc, ax=ax, shrink=0.8, pad=0.01)
        cb.set_label("plaatdikte (mm)")
        held = {sam.node_index[n] for n in cuts["chord left"]}
        forced = {sam.node_index[n] for name, v in cuts.items() if name != "chord left" for n in v}
        h = np.array(sorted(held))
        f = np.array(sorted(forced))
        ax.scatter(xy[h, 0], xy[h, 1], s=7, c=ACC, zorder=3, label="snede met de verplaatsingen van het staafmodel")
        ax.scatter(xy[f, 0], xy[f, 1], s=7, c=COMPRESSION, zorder=3, label="sneden met de snedekrachten van de staven")
        for name, (poly, d, hh, s1) in geo["strips"].items():
            p = d * (s1 + 0.15) if "chord" not in name else d * (s1 - 0.25) + np.array([0.0, -0.36])
            ax.text(p[0], p[1], DUTCH.get(name, name), ha="center", va="center", fontsize=7, color=INK)
        ax.plot([0], [0], marker="+", ms=12, color=ACC)
        ax.set_aspect("equal")
        ax.autoscale_view()
        ax.set_xlabel("langs de brug, vanaf het knooppunt (m)")
        ax.set_ylabel("omhoog (m)")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7, frameon=False)
        ax.set_title(f"Knoop {jn}: net van {len(sam.elements)} tri6-membraanelementen")
        out.append((_save(fig, folder, f"knoop-{jn}-net"),
                    f"Het plaatmodel van knoop {jn}: de knoopplaat (dikker: knoopplaat plus staafplaat) en de staafstroken tot anderhalve staafhoogte "
                    "voorbij de knoopplaat. Oranje: de snede die de verplaatsingen van het staafmodel volgt en zo het model vasthoudt. Blauw: sneden "
                    "die de snedekrachten van de staven krijgen. Het kruis is het knooppunt van het staafmodel."))

        # 5. von Mises membrane stress, permanent plus traffic
        kl = [i for i, cr in enumerate(run.cases) if cr.attrs.get("analysis_model") == S.am["id"]]
        vals = sum(np.asarray(run.cases[i].quantities["shell_force"]["values"]) for i in kl)
        comps = run.cases[kl[0]].quantities["shell_force"]["components"].split()
        rows = run.cases[kl[0]].quantities["shell_force"]["rows"]
        nx, ny, nxy = (vals[:, :, comps.index(c)] for c in ("nx", "ny", "nxy"))
        t = np.array([tmap[r] for r in rows])[:, None]
        vm = np.sqrt(nx ** 2 - nx * ny + ny ** 2 + 3 * nxy ** 2) / t / 1e6
        corner = np.array([[sam.node_index[n] for n in sam.elements[sam.element_index[r]]["nodes"][:3]] for r in rows])
        tri = Triangulation(xy[:, 0], xy[:, 1], corner)
        fig, ax = plt.subplots(figsize=(7.2, 5.2))
        tc = ax.tripcolor(tri, facecolors=vm.mean(axis=1), cmap="magma_r", shading="flat")
        cb = fig.colorbar(tc, ax=ax, shrink=0.8, pad=0.01)
        cb.set_label("Von Mises-membraanspanning (MPa)")
        ax.set_aspect("equal")
        ax.set_xlabel("langs de brug, vanaf het knooppunt (m)")
        ax.set_ylabel("omhoog (m)")
        # the largest stress away from the cuts (within half a member height of a cut the forces are being introduced)
        cen = xy[corner].mean(axis=1)
        away = np.ones(len(cen), bool)
        for name, (poly, d, hh, s1) in geo["strips"].items():
            away &= ~((np.abs(cen @ d - s1) < 0.5 * hh) & (np.abs(cen @ np.array([-d[1], d[0]])) < hh / 2 + 1e-6))
        vme = vm.mean(axis=1)
        i = int(np.flatnonzero(away)[np.argmax(vme[away])])
        ax.annotate(f"{vme[i]:.0f} MPa", cen[i], xytext=(cen[i][0] + 0.45, cen[i][1] - 0.45), fontsize=7.5,
                    arrowprops=dict(arrowstyle="->", lw=0.7, color=INK), bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=GREY, lw=0.5))
        ax.set_title(f"Knoop {jn}: spanning onder permanente last plus de maatgevende verkeersstand")
        out.append((_save(fig, folder, f"knoop-{jn}-spanning"),
                    f"De Von Mises-spanning in het membraan van knoop {jn} (de som van de permanente last en de verkeersstand, beide met factor 1; "
                    "een gemiddelde per element). Halverwege de staafstroken is de spanning vlak, zoals in een staaf. De hoogste spanning buiten de "
                    "sneden staat erbij: die zit waar een staaf op de knoopplaat aansluit, een plaats die een staafmodel niet laat zien. "
                    "Vlak bij de sneden zijn de hoeken soms donker: daar wordt de kracht van de staaf ingeleid en is de spanning geen uitkomst."))
    return out


FIGURES = {"truss_bridge_project": truss_bridge_project}


# ------------------------------------------------------------------------------------------------- bearings
def _faces(run, y0=0.0, tol=1e-7, n=None, scale=0.0, quantity=None, comp=None):
    """Polygons (x, z) of the Solid faces in the plane y = y0, optionally displaced (scale x u of Case n), with the
    element mean of a component of `quantity` (Case n) when asked."""
    am = run.am
    X = np.asarray(am.xyz, float)
    U = run.case(n).u.reshape(-1, 6)[:, :3] if n is not None else np.zeros_like(X)
    q = run.case(n).quantities[quantity] if quantity else None
    rowi = {r: k for k, r in enumerate(q["rows"])} if q else {}
    ci = q["components"].split().index(comp) if q else 0
    polys, vals = [], []
    for e in am.elements:
        if not e["shape"].startswith(("hex", "wedge", "tet")):
            continue
        idx = [am.node_index[nd] for nd in e["nodes"]]
        on = [i for i in idx if abs(X[i, 1] - y0) < tol]
        if len(on) < 3:
            continue
        P = X[on][:, [0, 2]] + scale * U[on][:, [0, 2]]
        c = P.mean(axis=0)
        P = P[np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))]
        polys.append(P)
        if q is not None:
            vals.append(float(np.nanmean(np.asarray(q["values"][rowi[e["id"]]])[:, ci])))
    return polys, np.array(vals)


def _mesh(ax, polys, lw=0.15, fc="#e9edf1", ec="#7b8794"):
    ax.add_collection(PolyCollection(polys, facecolors=fc, edgecolors=ec, linewidths=lw))
    ax.set_aspect("equal")
    ax.autoscale_view()


def _contour(ax, fig, polys, vals, label, cmap="magma_r", lim=None):
    pc = PolyCollection(polys, array=vals, cmap=cmap, edgecolors="face", linewidths=0.1)
    if lim:
        pc.set_clim(*lim)
    ax.add_collection(pc)
    ax.set_aspect("equal")
    ax.autoscale_view()
    cb = fig.colorbar(pc, ax=ax, shrink=0.85, pad=0.01)
    cb.set_label(label)
    return pc


def _hertz_curve(ax, p0, b, unit=1e3, label="Hertz"):
    x = np.linspace(-b, b, 400)
    ax.plot(x * unit, p0 * np.sqrt(np.clip(1 - (x / b) ** 2, 0, None)) / 1e6, color=INK, lw=1.2, label=label)


def line_rocker(fn, folder):
    from . import bearings as br
    k = fn.keep
    run, t, R, V = k["run"], k["t"], k["R"], k["V"]
    out = []
    # 1. the model
    polys, _ = _faces(run)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"width_ratios": [1.5, 1]})
    for ax in (a1, a2):
        _mesh(ax, [P * 1000 for P in polys], lw=0.12)
    a1.annotate("", xy=(0, 160), xytext=(0, 215), arrowprops=dict(arrowstyle="-|>", color=ACC, lw=1.6))
    a1.text(4, 205, "V", color=ACC, fontsize=9)
    a1.annotate("", xy=(55, 152), xytext=(0, 152), arrowprops=dict(arrowstyle="-|>", color=ACC, lw=1.6))
    a1.text(40, 158, "H", color=ACC, fontsize=9)
    a1.text(124, 112, "aanslag\n(1 mm speling)", fontsize=6.5, color=INK)
    a1.set_ylim(-70, 225)
    a1.set_xlabel("x (mm)")
    a1.set_ylabel("z (mm)")
    a1.set_title("Bovendeel R = 600 mm op de onderplaat")
    a2.set_xlim(-12, 12)
    a2.set_ylim(-6, 6)
    a2.set_xlabel("x (mm)")
    a2.set_title("Uitsnede bij het contact")
    fig.tight_layout()
    out.append((_save(fig, folder, "lijntaats-model"),
                "Het model: een plak van 1 mm dik (vlakke rek) met hex8-elementen. Rond het contact zijn de elementen 0,8 mm breed, zodat de "
                "contactbreedte van ongeveer 13 mm over zestien elementen loopt. Bovenaan zit een masterknoop die star aan de bovenkant is gekoppeld; "
                "daar staan V en H. Rechts staat de aanslag op 1 mm afstand."))
    # 2. Hertz and McEwen
    rows, cf = br._contact_rows(run, 0)
    xyz = np.array([run.xyz(r) for r in rows])
    on = np.array([r not in k["stop_nodes"] for r in rows]) & (xyz[:, 1] < 0.5 * t)
    x, f = xyz[on, 0], cf[on, 0]
    o = np.argsort(x)
    x, f = x[o], f[o]
    p = f / (np.gradient(x) * t / 2)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0))
    _hertz_curve(a1, k["p_ref"], k["b_ref"])
    a1.plot(x * 1e3, p / 1e6, "o", ms=3, color=ACC, label="rekenkern (druk per knoop)")
    a1.set_xlim(-12, 12)
    a1.set_xlabel("x (mm)")
    a1.set_ylabel("contactdruk (MPa)")
    a1.legend(frameon=False, fontsize=7)
    a1.set_title(f"Contactdruk: p0 = {k['p0'] / 1e6:.0f} MPa (Hertz {k['p_ref'] / 1e6:.0f})")
    zs, mean, comps = k["zs"], k["mean"], k["comps"]
    b = k["b_ref"]
    zz = np.linspace(0, 4, 200)
    a2.plot(1 / np.sqrt(1 + zz ** 2), zz, color=INK, lw=1.2, label="McEwen: −σz / p0")
    a2.plot((1 + 2 * zz ** 2) / np.sqrt(1 + zz ** 2) - 2 * zz, zz, color=INK, lw=1.0, ls="--", label="McEwen: −σx / p0")
    for sign, mk in ((1, "o"), (-1, "s")):
        part = zs * sign > 0
        d = np.abs(zs[part]) / b
        a2.plot(-mean[part, comps.index("sz")] / k["p_ref"], d, mk, ms=3, color=ACC, mfc="none" if sign < 0 else ACC,
                label="σz, " + ("bovendeel" if sign > 0 else "onderplaat"))
        a2.plot(-mean[part, comps.index("sx")] / k["p_ref"], d, mk, ms=3, color=GREY, mfc="none" if sign < 0 else GREY,
                label="σx, " + ("bovendeel" if sign > 0 else "onderplaat"))
    a2.set_ylim(4, 0)
    a2.set_xlim(0, 1.05)
    a2.set_xlabel("−σ / p0")
    a2.set_ylabel("diepte / b")
    a2.legend(frameon=False, fontsize=6.5)
    a2.set_title("Spanning op de as onder het contact")
    fig.tight_layout()
    out.append((_save(fig, folder, "lijntaats-hertz"),
                "Links: de druk per contactknoop (kracht gedeeld door het aandeel in de oppervlakte) tegen de halve ellips van Hertz. "
                "Rechts: de verticale en horizontale spanning op de as onder het contact, in het bovendeel en in de onderplaat, tegen McEwen. "
                "De verticale spanning volgt de theorie; de horizontale wijkt dieper af omdat de lichamen niet oneindig groot zijn."))
    # 3. von Mises near the contact
    polys, vm = _faces(run, n=0, quantity="solid_stress", comp="von_mises")
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    _contour(ax, fig, [P * 1e3 for P in polys], vm / 1e6, "Von Mises-spanning (MPa)")
    ax.set_xlim(-25, 25)
    ax.set_ylim(-18, 18)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_title("Von Mises-spanning onder V: het maximum ligt onder het oppervlak")
    out.append((_save(fig, folder, "lijntaats-vonmises"),
                f"De Von Mises-spanning rond het contact (gemiddelde per element). Het maximum ligt in beide lichamen op ongeveer 0,7 b onder het "
                f"oppervlak, niet aan het oppervlak: daar begint vloeien bij een overbelaste oplegging. McEwen geeft {br.mcewen_vm_max()[0]:.2f} p0 "
                "voor een oneindig half vlak."))
    # 4. the load history
    H = [0.0, 0.1, 0.3, 0.0]
    fr, st, ux = [], [], []
    for n in range(4):
        rows, cf = br._contact_rows(run, n)
        s = np.array([r in k["stop_nodes"] for r in rows])
        fr.append(float(np.hypot(cf[~s, 1].sum(), cf[~s, 2].sum())) / (V * t))
        st.append(cf[s, 0].sum() / (V * t))
        ux.append(run.u(k["m"], n)[0] * 1e3)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 2.9))
    xs = np.arange(4)
    a1.bar(xs - 0.27, H, 0.27, color=GREY, label="H / V (opgelegd)")
    a1.bar(xs, fr, 0.27, color=ACC, label="wrijving / V")
    a1.bar(xs + 0.27, st, 0.27, color=COMPRESSION, label="kracht op de aanslag / V")
    a1.axhline(0.2, color=INK, lw=0.7, ls=":")
    a1.text(3.45, 0.205, "μ = 0,2", fontsize=6.5, ha="right", va="bottom")
    a1.set_xticks(xs, ["V", "V + 0,1 V", "V + 0,3 V", "V opnieuw"])
    a1.legend(frameon=False, fontsize=6.5)
    a1.set_title("Krachten per stap van de geschiedenis")
    a2.plot(xs, ux, "o-", color=ACC)
    a2.axhline(1.0, color=INK, lw=0.7, ls=":")
    a2.text(0.05, 1.03, "speling 1 mm", fontsize=6.5, va="bottom")
    a2.set_xticks(xs, ["V", "V + 0,1 V", "V + 0,3 V", "V opnieuw"])
    a2.set_ylabel("horizontale verplaatsing boven (mm)")
    a2.set_title("Verschuiving van het bovendeel")
    fig.tight_layout()
    out.append((_save(fig, folder, "lijntaats-geschiedenis"),
                "De vier stappen. Bij H = 0,1 V blijft het contact kleven: de wrijving neemt heel H op en de verplaatsing is elastisch (een paar "
                "honderdste mm). Bij H = 0,3 V is de wrijving μV = 0,2 V; het bovendeel schuift 1 mm tot de aanslag, die de rest (0,1 V) opneemt. "
                "Als H weer weg is, blijft de verschuiving staan: alleen het elastische deel komt terug."))
    return out


def line_rocker_rolling(fn, folder):
    from . import bearings as br
    k = fn.keep
    run, t, R, theta = k["run"], k["B"].t, k["R"], k["theta"]
    out = []
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.0), gridspec_kw={"width_ratios": [1.2, 1]})
    p0, _ = _faces(run, n=1, scale=0.0)
    p1, _ = _faces(run, n=1, scale=10.0)
    a1.add_collection(PolyCollection([P * 1e3 for P in p0], facecolors="none", edgecolors=GREY, linewidths=0.1))
    a1.add_collection(PolyCollection([P * 1e3 for P in p1], facecolors="#f2d0c4", edgecolors=ACC, linewidths=0.1, alpha=0.8))
    a1.set_aspect("equal")
    a1.autoscale_view()
    a1.set_xlabel("x (mm)")
    a1.set_ylabel("z (mm)")
    a1.set_title("Gedraaid over 0,01 rad (verplaatsing 10 x vergroot)")
    for n, col, lab in ((0, GREY, "alleen V"), (1, ACC, "V en rotatie 0,01 rad")):
        rows, cf = br._contact_rows(run, n)
        xyz = np.array([run.xyz(r) for r in rows])
        sel = (xyz[:, 1] < 0.5 * t) & (cf[:, 0] > 0)
        x = xyz[sel, 0] + np.array([run.u(r, n)[0] for r, s in zip(rows, sel) if s])
        f = cf[sel, 0]
        o = np.argsort(x)
        x, f = x[o], f[o]
        a2.plot(x * 1e3, f / (np.gradient(x) * t / 2) / 1e6, "o-", ms=2.5, lw=0.8, color=col, label=lab)
    a2.axvline(R * theta * 1e3, color=INK, lw=0.7, ls=":")
    a2.text(R * theta * 1e3 + 0.3, 20, "R·θ = 6 mm", fontsize=6.5)
    a2.set_xlabel("x (mm)")
    a2.set_ylabel("contactdruk (MPa)")
    a2.legend(frameon=False, fontsize=6.5)
    a2.set_title("Het contact rolt mee")
    fig.tight_layout()
    out.append((_save(fig, folder, "lijntaats-rollend"),
                "Links het bovendeel na de rotatie (vervorming tien keer vergroot, grijs is de beginstand). Rechts de contactdruk voor en na: de "
                "drukverdeling schuift R·θ = 6 mm op zonder van vorm te veranderen. Het contact rolt, er is geen wrijving nodig."))
    return out


def roller_bearing(fn, folder):
    from . import bearings as br
    k = fn.keep
    run, t, r, s = k["run"], k["t"], k["r"], k["s"]
    out = []
    polys, vm = _faces(run, n=0, quantity="solid_stress", comp="von_mises")
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    _contour(ax, fig, [P * 1e3 for P in polys], vm / 1e6, "Von Mises-spanning (MPa)")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_title("Twee afgeplatte rollen tussen twee platen, onder V")
    out.append((_save(fig, folder, "rollen-model"),
                "De roloplegging per meter: twee rollen met een straal van 150 mm, aan de zijkanten afgeplat, tussen een onderplaat en een bovenplaat. "
                "De kleur is de Von Mises-spanning: alleen vlak bij de vier contacten is die hoog."))
    rows, cf = br._contact_rows(run, 0)
    xyz = np.array([run.xyz(q) for q in rows])
    fig, axes = plt.subplots(1, 4, figsize=(7.6, 2.4), sharey=True)
    i = 0
    for n, xc in enumerate((-s / 2, s / 2)):
        for zc, where in ((2 * r, "boven"), (0.0, "onder")):
            ax = axes[i]
            i += 1
            sel = (np.abs(xyz[:, 0] - xc) < 0.02) & (np.abs(xyz[:, 2] - zc) < 0.005) & (xyz[:, 1] < 0.5 * t)
            x, f = xyz[sel, 0] - xc, cf[sel, 0]
            o = np.argsort(x)
            x, f = x[o], f[o]
            _hertz_curve(ax, k["p_ref"], k["b_ref"])
            ax.plot(x * 1e3, f / (np.gradient(x) * t / 2) / 1e6, "o", ms=2.5, color=ACC)
            ax.set_xlim(-4, 4)
            ax.set_title(f"rol {n + 1}, {where}", fontsize=8)
            ax.set_xlabel("x (mm)")
    axes[0].set_ylabel("contactdruk (MPa)")
    fig.tight_layout()
    out.append((_save(fig, folder, "rollen-hertz"),
                f"De contactdruk bij de vier contacten (stippen) tegen Hertz voor een cilinder op een vlak met de halve last per rol (lijn): "
                f"p0 = {k['p_ref'] / 1e6:.0f} MPa, b = {k['b_ref'] * 1e3:.2f} mm. Omdat de bovenplaat aan een starre masterknoop hangt, "
                "krijgen beide rollen precies de helft."))
    return out


def roller_bearing_rolling(fn, folder):
    k = fn.keep
    run, r, s, u = k["run"], k["r"], k["s"], k["u"]
    out = []
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    p0, _ = _faces(run, n=1, scale=0.0)
    p1, _ = _faces(run, n=1, scale=1.0)
    ax.add_collection(PolyCollection([P * 1e3 for P in p0], facecolors="none", edgecolors=GREY, linewidths=0.1))
    ax.add_collection(PolyCollection([P * 1e3 for P in p1], facecolors="#f2d0c4", edgecolors=ACC, linewidths=0.08, alpha=0.7))
    for n, g in enumerate(k["rollers"]):
        xc = (-s / 2, s / 2)[n]
        ic = int(np.argmin([abs(g._coord(g.a, i) - xc) for i in range(g.ni + 1)]))
        line = [g.node(ic, 0, kk) for kk in range(g.nk + 1)]
        X0 = np.array([run.xyz(nd) for nd in line])
        X1 = X0 + np.array([run.u(nd, 1)[:3] for nd in line])
        ax.plot(X0[:, 0] * 1e3, X0[:, 2] * 1e3, color=GREY, lw=1.0, ls="--")
        ax.plot(X1[:, 0] * 1e3, X1[:, 2] * 1e3, color=INK, lw=1.4)
    ax.set_aspect("equal")
    ax.autoscale_view()
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_title(f"Na {u * 1e3:.0f} mm verschuiving van de bovenplaat (op ware grootte)")
    out.append((_save(fig, folder, "rollen-verschuiving"),
                "De bovenplaat is 10 mm naar rechts geschoven (grijs: beginstand). De verticale lijn door het midden van elke rol is mee gedraaid: "
                "het middelpunt is 5 mm verplaatst, de bovenkant 10 mm en de onderkant niets. De rollen rollen zonder te slippen, en de horizontale "
                "kracht die daarvoor nodig is, is kleiner dan 0,0001 V."))
    return out


def spherical_pivot(fn, folder):
    k = fn.keep
    run = k["run"]
    out = []
    polys, vm = _faces(run, n=0, quantity="solid_stress", comp="von_mises")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.2), gridspec_kw={"width_ratios": [1.1, 1]})
    _contour(a1, fig, [P * 1e3 for P in polys], vm / 1e6, "Von Mises (MPa)")
    a1.set_xlim(0, 60)
    a1.set_ylim(-30, 30)
    a1.set_xlabel("r (mm)")
    a1.set_ylabel("z (mm)")
    a1.set_title("Bol en kom bij het contact, onder V")
    _hertz_curve(a2, k["p_ref"], k["a_ref"])
    a2.plot(k["rr"] * 1e3, k["p"] / 1e6, "o", ms=2.5, color=ACC, label="rekenkern (per knoop)")
    a2.set_xlim(0, 30)
    a2.set_xlabel("afstand tot het midden r (mm)")
    a2.set_ylabel("contactdruk (MPa)")
    a2.legend(frameon=False, fontsize=7)
    a2.set_title(f"p0 = {k['p0'] / 1e6:.0f} MPa (Hertz {k['p_ref'] / 1e6:.0f}), a = {k['a'] * 1e3:.1f} mm ({k['a_ref'] * 1e3:.1f})")
    fig.tight_layout()
    out.append((_save(fig, folder, "punttaats-hertz"),
                "Links de sector van 5° in het vlak r-z bij het contact, met de Von Mises-spanning onder de verticale last: het maximum ligt "
                "onder het oppervlak. Rechts de druk per contactknoop (stippen, elke 0,5 mm) tegen Hertz voor bijna passende bollen (lijn)."))
    return out


def spherical_pivot_shear(fn, folder):
    k = fn.keep
    run = k["run"]
    out = []
    cf, xyz, act, ratio = k["cf"], k["xyz"], k["act"], k["ratio"]
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    for sgn, al in ((1, 1.0), (-1, 0.35)):
        sc = ax.scatter(xyz[act, 0] * 1e3, sgn * xyz[act, 1] * 1e3, c=np.clip(ratio[act], 0, 1), s=22, cmap="viridis", vmin=0, vmax=1, alpha=al, lw=0)
    th = np.linspace(0, 2 * np.pi, 200)
    a, c = k["a_fe"], k["a_fe"] * k["mindlin"]
    ax.plot(a * 1e3 * np.cos(th), a * 1e3 * np.sin(th), color=INK, lw=0.8)
    ax.plot(c * 1e3 * np.cos(th), c * 1e3 * np.sin(th), color=INK, lw=0.9, ls="--")
    ax.plot(k["c_fe"] * 1e3 * np.cos(th), k["c_fe"] * 1e3 * np.sin(th), color=ACC, lw=0.9, ls=":")
    ax.annotate("", xy=(12, -28.5), xytext=(-12, -28.5), arrowprops=dict(arrowstyle="-|>", color=ACC, lw=1.4))
    ax.text(0, -27.8, "H", color=ACC, ha="center", va="bottom")
    ax.set_aspect("equal")
    ax.set_ylim(-31, 27)
    cb = fig.colorbar(sc, ax=ax, shrink=0.8, pad=0.02)
    cb.set_label("wrijving / (μ · normaalkracht)")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("Contactvlak van boven onder V en H: kleven (donker) en slippen (geel)")
    out.append((_save(fig, folder, "punttaats-slip"),
                f"Het contactvlak van boven gezien onder V = 1000 kN en H = 100 kN (half model, gespiegeld in licht). Geel is een knoop waar de "
                f"wrijving de grens μ·N bereikt. Doorgetrokken: de rand van het contact; gestreept: de kleefzone volgens Mindlin, c = a·(1 − H/μV)^(1/3) "
                f"= {k['mindlin']:.2f} a; gestippeld: de kleefzone uit de rekenkern ({k['c_fe'] / k['a_fe']:.2f} a)."))
    return out


# ---------------------------------------------------------------------------------------------------- bolts
def bolt_in_tapped_hole(fn, folder):
    from . import bolts as bo
    k = fn.keep
    run, F, levels = k["run"], k["F"], k["levels"]
    last = len(levels) - 1
    out = []
    # 1. the model: whole section and a few threads
    polys, _ = _faces(run)
    bolt_ids = {e for e in k["bolt"].cells.values()}
    am = run.am
    X = np.asarray(am.xyz, float)
    col_b, col_p = [], []
    for e in am.elements:
        if not e["shape"].startswith(("hex", "wedge")):
            continue
        idx = [am.node_index[n] for n in e["nodes"]]
        on = [i for i in idx if abs(X[i, 1]) < 1e-9]
        P = X[on][:, [0, 2]]
        c = P.mean(axis=0)
        P = P[np.argsort(np.arctan2(P[:, 1] - c[1], P[:, 0] - c[0]))] * 1e3
        (col_b if e["id"] in bolt_ids else col_p).append(P)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 4.2), gridspec_kw={"width_ratios": [1.15, 1]})
    for ax in (a1, a2):
        ax.add_collection(PolyCollection(col_b, facecolors="#d9e2ec", edgecolors="#52606d", linewidths=0.1))
        ax.add_collection(PolyCollection(col_p, facecolors="#f2d0c4", edgecolors="#9c4a37", linewidths=0.1))
        ax.set_aspect("equal")
    a1.set_xlim(0, 50)
    a1.set_ylim(-2, 63)
    a1.plot([bo.R_SUPPORT * 1e3, bo.R_OUT * 1e3], [40.6, 40.6], color=INK, lw=2.2)
    a1.text(33, 42, "steunring", fontsize=7, ha="center")
    a1.annotate("", xy=(6, 61), xytext=(6, 53), arrowprops=dict(arrowstyle="-|>", color=ACC, lw=1.6))
    a1.text(8.5, 56, "trekken (verplaatsing)", fontsize=7, color=ACC)
    a1.text(4, 20, "bout\n10.9", fontsize=8, ha="center")
    a1.text(30, 20, "plaat S355, 40 mm", fontsize=8, ha="center")
    a1.set_xlabel("r (mm)")
    a1.set_ylabel("z (mm)")
    a1.set_title("Doorsnede van de sector (as links)")
    a2.set_xlim(8.5, 13.5)
    a2.set_ylim(30.5, 40.5)
    a2.set_xlabel("r (mm)")
    a2.set_title("Bovenste draadgangen: grootste speling 6g/6H")
    fig.tight_layout()
    out.append((_save(fig, folder, "bout-model"),
                f"Links de hele sector in het vlak r-z: de bout (blauw) tot 12 mm boven de plaat, de plaat (rood) met een straal van 48 mm. Rechts "
                f"de bovenste draadgangen: de bout heeft zijn kleinste maten (buitendiameter {bo.BOLT['d'] * 1e3:.3f} mm, flankdiameter "
                f"{bo.BOLT['d2'] * 1e3:.3f} mm), het gat zijn grootste (kerndiameter {bo.HOLE['D1'] * 1e3:.3f} mm, flankdiameter {bo.HOLE['D2'] * 1e3:.3f} mm). "
                f"De draagdiepte is daardoor {(bo.BOLT['d'] - bo.HOLE['D1']) / 2 * 1e3:.2f} mm in plaats van {(24 - 20.752) / 2:.2f} mm. De bout ligt met "
                f"de dragende flanken tegen die van de plaat; aan de andere kant is de speling {2 * bo.play() * 1e3:.2f} mm."))
    # 2. force against displacement
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    u = np.r_[0.0, levels]
    ax.plot(u, np.r_[0.0, F] / 1e3, "o-", color=ACC, ms=3.5, label="rekenkern")
    ax.axhline(k["Fb"] / 1e3, color=INK, lw=0.9, ls="--")
    ax.text(u[-1], k["Fb"] / 1e3 + 6, f"A_s·R_m = {k['Fb'] / 1e3:.0f} kN (breuk van de bout)", ha="right", fontsize=7)
    ax.axhline(k["Fp"] / 1e3, color=COMPRESSION, lw=0.9, ls=":")
    ax.text(u[-1], k["Fp"] / 1e3 + 6, f"uitscheuren van de draad in de plaat: {k['Fp'] / 1e3:.0f} kN", ha="right", fontsize=7, color=COMPRESSION)
    ax.set_xlim(0, u[-1] * 1.02)
    ax.set_ylim(0, k["Fp"] / 1e3 * 1.12)
    ax.set_xlabel("verplaatsing van de bovenkant van de bout (mm)")
    ax.set_ylabel("kracht in de bout (kN)")
    ax.set_title(f"Kracht en verplaatsing: grootste kracht {F.max() / 1e3:.0f} kN")
    out.append((_save(fig, folder, "bout-kracht-verplaatsing"),
                "De kracht in de bout tegen de opgelegde verplaatsing van de bovenkant. Eerst lineair (de bout rekt en de draad drukt in), dan "
                "vloeit de bout vanaf de bovenste draadgang van de plaat en buigt de lijn af naar een plateau: de bout kan niet meer kracht "
                "opnemen. Dat plateau is het bezwijken. De draad in de plaat zou pas bij een veel hogere kracht uitscheuren."))
    # 3. equivalent plastic strain at the end
    polys, eq = _faces(run, n=last, quantity="solid_plastic_strain", comp="equivalent")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 4.2), gridspec_kw={"width_ratios": [1, 1.1]})
    for ax in (a1, a2):
        _contour(ax, fig, [P * 1e3 for P in polys], eq * 100, "equivalente plastische rek (%)", cmap="inferno_r", lim=(0, max(eq.max() * 100, 1e-6)))
    a1.set_xlim(0, 30)
    a1.set_ylim(0, 54)
    a1.set_xlabel("r (mm)")
    a1.set_ylabel("z (mm)")
    a1.set_title("Plastische rek aan het eind")
    a2.set_xlim(5, 15)
    a2.set_ylim(33, 47)
    a2.set_xlabel("r (mm)")
    a2.set_title("Bij de bovenkant van de plaat")
    fig.tight_layout()
    out.append((_save(fig, folder, "bout-plastische-rek"),
                "De equivalente plastische rek aan het eind van de berekening. De bout vloeit over zijn hele doorsnede in de vrije draad tussen de "
                "plaat en de inklemming, en in de bovenste draadgangen in de plaat: daar breekt een bout in een tapgat. De draad van de plaat vloeit alleen plaatselijk aan "
                "de flanken."))
    # 4. load per thread, elastic
    rows, cf = (lambda q: (q["rows"], np.asarray(q["values"])))(run.case(0).quantities["contact_force"])
    z = np.array([run.xyz(r)[2] for r in rows])
    Fz = cf[:, 0]
    th = np.round(z / bo.P).astype(int)                      # the teeth of the plate are centred on z = k P
    n_th = int(round(bo.T_PLATE / bo.P)) + 1
    per = np.array([Fz[th == i].sum() for i in range(1, n_th)])   # the half tooth at z = 0 has no bolt tooth below it
    share = per[::-1] / per.sum() * 100
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    ax.bar(np.arange(1, n_th), share, color=ACC)
    ax.set_xticks(np.arange(1, n_th))
    ax.set_xlabel("draadgang, geteld vanaf de bovenkant van de plaat")
    ax.set_ylabel("deel van de kracht (%)")
    ax.set_title(f"Verdeling over de draadgangen bij {F[0] / 1e3:.0f} kN (elastisch)")
    out.append((_save(fig, folder, "bout-draadgangen"),
                "De contactkracht per draadgang (de som van de normaalkrachten op de flanken per spoed) bij een kleine, elastische belasting. "
                "De eerste draadgangen bij de bovenkant van de plaat dragen het meest, omdat de bout daar het meest rekt en de plaat het meest "
                "wordt ingedrukt; de diepere gangen dragen weinig. Bij bezwijken vloeit de bovenkant en verdeelt de kracht zich gelijkmatiger. "
                "Met dit net raakt elke flank met twee knopen (de draagdiepte is maar 1,16 mm). De onderste gang (13) vindt bij het begin van de "
                "berekening geen contactpaar en draagt niets; dat is nog uit te zoeken. Voor het bezwijken van de bout maakt het niet uit, want de "
                "draad van de plaat heeft ruim marge."))
    return out


FIGURES.update({"line_rocker": line_rocker, "line_rocker_rolling": line_rocker_rolling, "roller_bearing": roller_bearing,
                "roller_bearing_rolling": roller_bearing_rolling, "spherical_pivot": spherical_pivot,
                "spherical_pivot_shear": spherical_pivot_shear, "bolt_in_tapped_hole": bolt_in_tapped_hole})


# ------------------------------------------------------------------------------------------------ riveted flanges
def _membrane_sigma1(run, t, skip=None):
    """Corner polygons (x, y) in mm of the quad8 membranes and their mean largest principal stress (MPa); `skip`(x, y)
    in mm leaves elements out by their centre."""
    am = run.am
    X = np.asarray(am.xyz, float)
    q = run.case().quantities["shell_force"]
    names = q["components"].split()
    ix, iy, ixy = names.index("nx"), names.index("ny"), names.index("nxy")
    rowi = {r: k for k, r in enumerate(q["rows"])}
    polys, vals = [], []
    for e in am.elements:
        if e["shape"] != "quad8" or e["id"] not in rowi:
            continue
        idx = [am.node_index[n] for n in e["nodes"][:4]]
        if skip is not None and skip(*(X[idx][:, :2].mean(axis=0) * 1e3)):
            continue
        v = np.asarray(q["values"][rowi[e["id"]]], float).mean(axis=0)
        c, d = 0.5 * (v[ix] + v[iy]), math.hypot(0.5 * (v[ix] - v[iy]), v[ixy])
        polys.append(X[idx][:, :2] * 1e3)
        vals.append((c + d) / t / 1e6)
    return polys, np.array(vals)


def riveted_flange(fn, folder):
    from . import rivets as rv
    res = fn.keep["res"]
    out = []
    keys = list(res)
    fig, axes = plt.subplots(1, len(keys), figsize=(7.6, 3.4))
    for ax, key in zip(axes, keys):
        d = rv.FLANGES[key]
        W = d["width"]
        ax.add_patch(plt.Rectangle((0, 0), 600, W, facecolor="#e9edf1", edgecolor="#7b8794", lw=0.6))
        xs = [x for x, y in d["rivets"]]
        ys = [y for x, y in d["rivets"]]
        ax.plot(xs, ys, "o", color=INK, ms=2.4)
        first = [(x, y) for x, y in d["rivets"] if x == d["first"]]
        ax.plot([p[0] for p in first], [p[1] for p in first], "o", color=ACC, ms=3.4)
        ax.annotate("", xy=(690, W / 2), xytext=(610, W / 2), arrowprops=dict(arrowstyle="-|>", color=ACC, lw=1.4))
        ax.set_xlim(-10, 720)
        ax.set_ylim(-20, max(W, 300) + 20)
        ax.set_aspect("equal")
        ax.set_xlabel("x (mm)")
        ax.set_title(f"{key}\nt = {d['tp']:g} mm, {d['rows']} rijen", fontsize=8)
    axes[0].set_ylabel("y (mm)")
    fig.tight_layout()
    out.append((_save(fig, folder, "flens-indeling"),
                "De drie flenzen in bovenaanzicht: de plaat (grijs, de eerste 600 mm van het model) met de klinknagels. De rode klinknagels "
                "vormen de eerste rij, waar de kracht uit de plaat binnenkomt (de pijl wijst naar de belaste kant). Detail 1 heeft drie rijen "
                "van een brede flens met een symmetrierand onder; detail 2 heeft zes rijen in een smallere flens met de symmetrierand boven, "
                "dik (20 mm) en dun (6,5 mm)."))
    fig, axes = plt.subplots(1, len(keys), figsize=(7.6, 2.8), sharey=True)
    for ax, key in zip(axes, keys):
        d = rv.FLANGES[key]
        run, force, F = res[key]
        rows = sorted(force, reverse=True)                 # the first row is at the loaded side
        share = [force[x].sum() / F for x in rows]
        ax.bar(range(1, len(rows) + 1), share, color=[ACC] + [GREY] * (len(rows) - 1))
        ax.axhline(d["f1"][0], color=INK, ls="--", lw=0.9)
        ax.text(len(rows) + 0.4, d["f1"][0] + 0.01, f"FE paper {d['f1'][0]:.2f}", ha="right", fontsize=7)
        ax.set_xticks(range(1, len(rows) + 1))
        ax.set_xlabel("rij (1 = belaste kant)")
        ax.set_title(f"{key}: eerste rij {share[0]:.3f}", fontsize=8)
    axes[0].set_ylabel("deel van de kracht")
    fig.tight_layout()
    out.append((_save(fig, folder, "flens-rijkrachten"),
                "Het deel van de kracht per rij klinknagels, met het platenmodel en de klinknagels als veren. De streeplijn is het aandeel van "
                "de eerste rij uit het volumemodel van de paper (met wrijving en klemkracht, tabel 4). Het platenmodel geeft voor de eerste rij "
                "steeds iets meer: het is de veilige schatting die de paper aanbeveelt. Bij detail 2 is de eerste rij één klinknagel en hebben de "
                "rijen 2 tot 6 er elk twee; daarom draagt rij 2 meer dan rij 1."))
    return out


def pin_loaded_flange(fn, folder):
    from . import rivets as rv
    k = fn.keep
    out = []
    keys = list(k["runs"])
    fig, axes = plt.subplots(1, len(keys), figsize=(7.6, 3.6))
    for ax, key in zip(axes, keys):
        d = rv.FLANGES[key]
        run, s1, edges = k["runs"][key]
        xr = d["first"]
        ys = [y for x, y in d["rivets"] if x == xr]
        pins = lambda x, y: any(math.hypot(x - xr, y - yy) < d["r"] for yy in ys)
        polys, vals = _membrane_sigma1(run, d["tp"] * 1e-3, skip=pins)
        _contour(ax, fig, polys, vals / (k["sigma"] / 1e6), "σ1 / σ_nom", cmap="inferno_r", lim=(0, 4))
        yg = d["governing"]
        ax.set_xlim(xr - 50, xr + 50)
        ax.set_ylim(-2 if yg < 60 else yg - 50, yg + 50)
        ax.set_xlabel("x (mm)")
        ax.set_title(key, fontsize=8)
    axes[0].set_ylabel("y (mm)")
    fig.tight_layout()
    out.append((_save(fig, folder, "flens-gat-spanning"),
                "De grootste hoofdspanning rond het maatgevende gat van de eerste rij (detail 1: y = 250 mm, detail 2: 55 mm van de vrije rand), gedeeld door de nominale spanning in de plaat, als elke klinknagel "
                "een pen is zonder wrijving of klemkracht. De piek zit aan de rand van het gat haaks op de kracht. De schaal is afgekapt op 4; "
                "K_t,pin in de tabel is de piek gedeeld door de spanning in de netto doorsnede."))
    return out


FIGURES.update({"riveted_flange": riveted_flange, "pin_loaded_flange": pin_loaded_flange})


# ------------------------------------------------------------------------------------------------ ductile fracture
def necking_bar(fn, folder):
    k = fn.keep
    out = []
    u = np.r_[0.0, k["levels"]]
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.plot(u, np.r_[0.0, k["F"]] / 1e3, "o-", color=ACC, ms=3.5, label="rekenkern")
    ax.axhline(k["su"] * k["A0"] / 1e3, color=INK, ls="--", lw=0.9)
    ax.text(u[-1], k["su"] * k["A0"] / 1e3 + 1.5, f"R_m·A_0 = {k['su'] * k['A0'] / 1e3:.1f} kN", ha="right", fontsize=7)
    ax.axvline(k["eu"] * k["L"] * 1e3, color=GREY, ls=":", lw=0.9)
    ax.text(k["eu"] * k["L"] * 1e3 + 0.05, 20, "gelijkmatige rek bij R_m", fontsize=7, color=GREY, rotation=90)
    ax.set_ylim(0, k["su"] * k["A0"] / 1e3 * 1.15)
    ax.set_xlabel("verplaatsing van het einde (mm), halve lengte 30 mm")
    ax.set_ylabel("kracht (kN)")
    ax.set_title(f"Ronde staaf: grootste kracht {k['F'].max() / 1e3:.1f} kN")
    out.append((_save(fig, folder, "staaf-kracht"),
                "De kracht in de staaf tegen de verplaatsing van het einde. Tot het maximum rekt de staaf gelijkmatig en volgt de kracht de "
                "technische spanning-rekkromme maal de oorspronkelijke doorsnede; het maximum ligt bij de treksterkte, op de gelijkmatige rek "
                "maal de lengte. Daarna snoert de staaf in bij het symmetrievlak en daalt de kracht."))
    run, last = k["run"], len(k["levels"]) - 1
    polys, eq = _faces(run, n=last, scale=1.0, quantity="solid_plastic_strain", comp="equivalent")
    fig, ax = plt.subplots(figsize=(3.6, 5.0))
    _contour(ax, fig, [P * 1e3 for P in polys], eq, "equivalente plastische rek (-)", cmap="inferno_r")
    ax.set_xlabel("r (mm)")
    ax.set_ylabel("z (mm)")
    ax.set_title(f"Na {k['levels'][-1]:g} mm (werkelijke vorm)")
    out.append((_save(fig, folder, "staaf-insnoering"),
                "De vervormde staaf (op ware schaal) aan het eind, met de equivalente plastische rek. De insnoering zit bij het symmetrievlak "
                "z = 0, waar de straal 1 % kleiner is; daar loopt de rek op tot ver boven de gelijkmatige rek van 0,07, terwijl het andere "
                "einde nauwelijks verder rekt."))
    return out


def bolt_tension_130(fn, folder):
    from . import fracture as fr
    k = fn.keep
    out = []
    tot = np.array([k["total"](u, F) for u, F in zip(k["u"], k["F"])])
    L_tg, u_test, F_test, u_rt, u_bw, F_fe, mode = fr.TESTS[k["grip"]]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.4, 5.4), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    a1.plot(np.r_[0.0, tot], np.r_[0.0, k["F"]] / 1e3, "-", color=ACC, lw=1.4, label="rekenkern (starre moer)")
    a1.axhline(F_test, color=INK, ls="--", lw=0.8)
    a1.text(0.2, F_test + 2, f"proef: {F_test:g} kN", fontsize=7)
    a1.set_ylabel("kracht (kN)")
    a1.set_ylim(0, F_test * 1.15)
    a2.plot(tot, k["Drt"], color=ACC, lw=1.2, label="Rice-Tracey (in de rekenkern)")
    a2.plot(tot, k["Dbw"], color=COMPRESSION, lw=1.2, ls="--", label="Bao-Wierzbicki, C1 = 0,3 (achteraf)")
    a2.plot(tot, k["Droot"], color=GREY, lw=1.0, ls=":", label="Rice-Tracey aan de draadbodem (scherpe hoek)")
    a2.axhline(1.0, color=GREY, lw=0.8)
    for x, lab, c in ((u_test, "proef", INK), (u_rt, "paper RT", ACC), (u_bw, "paper BW", COMPRESSION)):
        for ax in (a1, a2):
            ax.axvline(x, color=c, ls=":", lw=0.8)
        a2.text(x, 1.05, lab, fontsize=6.5, color=c, rotation=90, va="bottom", ha="right")
    a2.set_ylim(0, max(1.6, min(float(np.nanmax(k["Drt"])), 3.0)))
    a2.set_xlabel("verplaatsing (mm): bovenkant model + opstelling (60 kN/mm) + schacht buiten het model")
    a2.set_ylabel("schade-index D in de kern")
    a2.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    out.append((_save(fig, folder, f"bout-{k['grip']}-kracht-schade"),
                f"Proef Tension{k['grip']}: boven de kracht, onder de grootste schade-index in de kern van de bout, tegen de verplaatsing zoals de "
                "proef die meet. Breuk begint waar D = 1 wordt. De verticale stippellijnen zijn de bezwijkverplaatsing van de proef en van het "
                "eindige-elementenmodel van de paper met beide criteria. De grijze lijn is de schade aan het oppervlak van de draadbodem, waar "
                "de vlakke bodem van dit model met een scherpe hoek op de flank aansluit; die loopt eerder op dan in werkelijkheid."))
    if "kr" in k:
        run = k["run"]
        polys, dm = _faces(run, n=k["kr"], scale=1.0, quantity="solid_damage", comp="damage")
        fig, ax = plt.subplots(figsize=(4.2, 5.6))
        _contour(ax, fig, [P * 1e3 for P in polys], dm, "schade-index D (Rice-Tracey)", cmap="inferno_r", lim=(0, 1))
        ax.set_xlim(0, 9)
        ax.set_ylim(0, (k["d"]["z_shank"] + 2 * fr.PM) * 1e3 + 3)
        ax.axhline(fr.H_NUT * 1e3, color=GREY, lw=0.8, ls="--")
        ax.text(8.8, fr.H_NUT * 1e3 - 1.2, "bovenkant moer", fontsize=7, ha="right", color=GREY)
        ax.set_xlabel("r (mm)")
        ax.set_ylabel("z (mm)")
        ax.set_title("Schade bij het begin van de breuk")
        out.append((_save(fig, folder, f"bout-{k['grip']}-schade"),
                    "De schade-index (Rice-Tracey) op het moment dat hij in de kern 1 wordt, op de vervormde bout (ware schaal). De moer is star en "
                    "zit onder de streeplijn; daarboven de vrije draad, de uitloop en een stuk schacht. De breuk begint in de kern van de "
                    "insnoering in de vrije draad, zoals in de paper. Aan het oppervlak van de draadbodems is de schaal afgekapt: daar loopt "
                    "de index door de scherpe hoek van de vlakke bodem eerder op."))
    return out


FIGURES.update({"necking_bar": necking_bar, "bolt_tension_130": bolt_tension_130, "bolt_tension_141": bolt_tension_130})
