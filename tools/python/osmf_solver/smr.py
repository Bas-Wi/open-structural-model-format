"""Write and read .smr result files (results.md)."""
from __future__ import annotations

import datetime
import uuid

import h5py
import numpy as np

from . import __version__

OPTS = dict(compression="gzip", compression_opts=4, shuffle=True)


def _entities(am):
    ids = list(am.node_ids) + [e["id"] for e in am.elements] + [c["id"] for c in am.couplings]
    return ids, {u: i for i, u in enumerate(ids)}


def _write_quantity(grp, name, q, index):
    g = grp.create_group(name)
    vals = np.asarray(q["values"], dtype=np.float64)
    g.create_dataset("values", data=vals, chunks=True, **OPTS)
    g.create_dataset("entity_index", data=np.array([index[u] for u in q["rows"]], dtype=np.int32), chunks=True, **OPTS)
    if q.get("positions") is not None:
        g.create_dataset("positions", data=np.asarray(q["positions"], dtype=np.float64), chunks=True, **OPTS)
    if q.get("governing") is not None:
        g.create_dataset("governing", data=np.asarray(q["governing"], dtype=np.int32), chunks=True, **OPTS)
    for k in ("components", "units", "coordinate_system", "location_type"):
        if k in q:
            g.attrs[k] = q[k]
    return g


def write_smr(path, pkg, am, case_results, envelopes=()):
    """envelopes: results of Combinations with choices and of Envelopes, dicts with id, quantities, configurations."""
    ids, index = _entities(am)
    with h5py.File(path, "w") as h:
        h.attrs["format_version"] = pkg.manifest.get("format_version", "0.9.0")
        h.attrs["project"] = pkg.project["id"]
        h.attrs["file"] = str(uuid.uuid4())
        h.attrs["generator"] = f"osmf-solve {__version__}"
        h.attrs["created"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        h.create_dataset(f"entities/{am.id}", data=np.array(ids, dtype="S36"), chunks=True, **OPTS)
        for cr in case_results:
            g = h.create_group(f"cases/{cr.case_id}")
            for k, v in cr.attrs.items():
                g.attrs[k] = v
            for name, q in cr.quantities.items():
                _write_quantity(g, name, q, index).attrs["entities"] = am.id
            if getattr(cr, "load_points", None) is not None:
                g.create_dataset("load_points", data=np.asarray(cr.load_points, float), chunks=True, **OPTS)
            if getattr(cr, "configurations", None) is not None:
                import h5py as _h
                g.create_dataset("configurations", data=np.array(cr.configurations, dtype=object), dtype=_h.string_dtype())
            if getattr(cr, "path", None) is not None:
                d = g.create_dataset("path", data=np.asarray(cr.path, float), chunks=True, shuffle=True, compression="gzip")
                d.attrs["components"] = "load_factor u"
            for n, (attrs, quantities, _phi) in enumerate(cr.subs, start=1):
                sg = g.create_group(str(n))
                for k, v in attrs.items():
                    sg.attrs[k] = v
                for name, q in quantities.items():
                    _write_quantity(sg, name, q, index).attrs["entities"] = am.id
        _write_envelopes(h, am, index, envelopes)


def _write_envelopes(h, am, index, envelopes):
    import h5py as _h
    for env in envelopes:
        g = h.create_group(f"envelopes/{env['id']}")
        g.create_dataset("configurations", data=np.array(env["configurations"], dtype=object), dtype=_h.string_dtype())
        for name, q in env["quantities"].items():
            _write_quantity(g, name, q, index).attrs["entities"] = am.id


def read_smr(path):
    """{case id: {'attrs', 'quantities': {name: {uuid: values}}, 'subs': [...]}} with values per entity UUID."""
    out = {}
    with h5py.File(path, "r") as h:
        ents = {k: [x.decode() if isinstance(x, bytes) else x for x in v[()]] for k, v in h["entities"].items()}

        def qgroup(g):
            q = {}
            for name, d in g.items():
                if not isinstance(d, h5py.Group) or "values" not in d:
                    continue
                el = ents[d.attrs["entities"]]
                vals = d["values"][()]
                idx = d["entity_index"][()] if "entity_index" in d else np.arange(len(vals))
                q[name] = dict(values={el[i]: vals[k] for k, i in enumerate(idx)},
                               positions=d["positions"][()] if "positions" in d else None, attrs=dict(d.attrs))
            return q
        for cid, g in h.get("cases", {}).items():
            subs = []
            for k in sorted((k for k in g if k.isdigit()), key=int):
                subs.append(dict(attrs=dict(g[k].attrs), quantities=qgroup(g[k])))
            out[cid] = dict(attrs=dict(g.attrs), quantities=qgroup(g), subs=subs)
    return out
