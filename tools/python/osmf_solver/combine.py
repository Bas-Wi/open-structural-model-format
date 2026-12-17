"""Combinations with choices and Envelopes, from the results of Analysis Cases (calculations.md §4, §5) [R5, R15, R16].

Every result component has its own maximum and minimum. Because the choices of a Combination (a factor range, an
`either`) are free per component, the maximum of a sum of terms is the sum of the maxima of the terms. With each
extreme the factor of every Case is kept, which is the governing situation of results.md §6.

Not done: Scaled Modes terms and members (reported), and Cases on different Analysis Models. A Combination
without choices is a plain sum; it is not stored [P15], but it can be a term or a member.
"""
from __future__ import annotations

import json

import numpy as np


class Ext:
    """Maximum and minimum of one quantity with the factor of each Case at each extreme."""

    def __init__(self, hi, lo, fhi, flo):
        self.hi, self.lo, self.fhi, self.flo = hi, lo, fhi, flo

    def scaled(self, f):
        if f >= 0:
            return Ext(self.hi * f, self.lo * f, {c: a * f for c, a in self.fhi.items()}, {c: a * f for c, a in self.flo.items()})
        return Ext(self.lo * f, self.hi * f, {c: a * f for c, a in self.flo.items()}, {c: a * f for c, a in self.fhi.items()})


def _pick(mask, fa, fb, shape):
    zero = np.zeros(shape)
    return {c: np.where(mask, fa.get(c, zero), fb.get(c, zero)) for c in set(fa) | set(fb)}


def either(a, b):
    mh, ml = a.hi >= b.hi, a.lo <= b.lo
    return Ext(np.where(mh, a.hi, b.hi), np.where(ml, a.lo, b.lo), _pick(mh, a.fhi, b.fhi, a.hi.shape), _pick(ml, a.flo, b.flo, a.hi.shape))


def add(a, b):
    zero = np.zeros(a.hi.shape)
    return Ext(a.hi + b.hi, a.lo + b.lo, {c: a.fhi.get(c, zero) + b.fhi.get(c, zero) for c in set(a.fhi) | set(b.fhi)},
               {c: a.flo.get(c, zero) + b.flo.get(c, zero) for c in set(a.flo) | set(b.flo)})


class Combiner:
    def __init__(self, pkg, cases, warn):
        """cases: {case id: CaseResult}."""
        self.pkg, self.cases, self.warn = pkg, cases, warn
        calc = pkg.calculations
        self.combos = {c["id"]: c for c in calc.get("combinations", [])}
        self.envs = {e["id"]: e for e in calc.get("envelopes", [])}

    # ----------------------------------------------------------------- helpers
    def has_choice(self, terms):
        for t in terms:
            if "either" in t or isinstance(t.get("factor"), list) or "scaled_modes" in t:
                return True
            if "all" in t and self.has_choice(t["all"]):
                return True
            if "combination" in t and self.has_choice(self.combos[t["combination"]]["terms"]):
                return True
            if "case" in t and t["case"] in self.cases and self._traffic(self.cases[t["case"]]):
                return True
        return False

    @staticmethod
    def _traffic(cr):
        return cr.attrs.get("analysis_type") == "traffic"

    def leaves(self, terms, out=None):
        out = [] if out is None else out
        for t in terms:
            if "case" in t:
                out.append(t["case"])
            elif "combination" in t:
                self.leaves(self.combos[t["combination"]]["terms"], out)
            else:
                self.leaves(t.get("either") or t.get("all") or [], out)
        return out

    def _values(self, case, name, rows):
        """(max, min) arrays of a Case for the entities `rows`; None when it has no such result."""
        cr = self.cases.get(case)
        if cr is None or name not in cr.quantities:
            return None
        q = cr.quantities[name]
        v = np.asarray(q["values"], float)
        if list(q["rows"]) != list(rows):
            pos = {u: i for i, u in enumerate(q["rows"])}
            if any(u not in pos for u in rows):
                return None
            v = v[[pos[u] for u in rows]]
        if self._traffic(cr):
            return v[..., 0], v[..., 1]
        return v, v

    # ------------------------------------------------------------- combination
    def term(self, t, name, rows):
        if "scaled_modes" in t:
            raise NotImplementedError("a Scaled Modes term")
        f = t.get("factor", 1.0)
        fs = f if isinstance(f, list) else [f]
        if "case" in t:
            cr = self.cases[t["case"]]
            if cr.subs:
                raise ValueError("a Case with sub-results cannot be a term [R24]")
            vv = self._values(t["case"], name, rows)
            if vv is None:
                raise KeyError(name)
            opts = []
            for fac in fs:
                for v in (vv if self._traffic(cr) else vv[:1]):
                    fa = {t["case"]: np.full(v.shape, float(fac))}
                    opts.append(Ext(v * fac, v * fac, fa, fa))
        elif "combination" in t:
            base = self.sum(self.combos[t["combination"]]["terms"], name, rows)
            opts = [base.scaled(fac) for fac in fs]
        elif "either" in t:
            opts = [self.term(x, name, rows) for x in t["either"]]
        elif "all" in t:
            return self.sum(t["all"], name, rows)
        else:
            raise ValueError(f"unknown term {sorted(t)}")
        out = opts[0]
        for o in opts[1:]:
            out = either(out, o)
        return out

    def sum(self, terms, name, rows):
        out = None
        for t in terms:
            e = self.term(t, name, rows)
            out = e if out is None else add(out, e)
        return out

    def _common(self, case_ids):
        """{quantity: (rows, meta)} that every Case has, on the entities they all have."""
        crs = [self.cases[c] for c in case_ids]
        names = set(crs[0].quantities)
        for cr in crs[1:]:
            names &= set(cr.quantities)
        skipped = set().union(*(set(cr.quantities) for cr in crs)) - names
        if skipped:
            self.warn(f"not every Case has {sorted(skipped)}: no combined result for these [R5]")
        out = {}
        for n in sorted(names):
            q0 = crs[0].quantities[n]
            rows = list(q0["rows"])
            shape = np.asarray(q0["values"]).shape[1:][:(-1 if self._traffic(crs[0]) else None)]
            ok = True
            for cr in crs[1:]:
                q = cr.quantities[n]
                s = np.asarray(q["values"]).shape[1:][:(-1 if self._traffic(cr) else None)]
                if s != shape:
                    ok = False
                    break
                have = set(q["rows"])
                if len(have) != len(rows) or any(u not in have for u in rows):
                    rows = [u for u in rows if u in have]
                    self.warn(f"{n}: not every entity has a result in every Case; those entities get no combined result [R17]")
            if ok and rows:
                out[n] = (rows, {k: v for k, v in q0.items() if k not in ("values", "rows", "governing")})
            elif not ok:
                self.warn(f"{n}: the Cases have results of different shapes; no combined result")
        return out

    def _check(self, case_ids):
        for c in case_ids:
            cr = self.cases[c]
            if cr.attrs.get("springs_nonlinear") in (1, 1.0):
                self.warn(f"Case {cr.attrs.get('label', c)} has nonlinear springs: superposition does not hold for it [R32]")
            if cr.attrs.get("completion", "complete") != "complete":
                self.warn(f"Case {cr.attrs.get('label', c)} is not complete: its results are not those of the full loads [P26]")

    def combination(self, cid):
        """{quantity: (rows, meta, Ext)} of a Combination; None when a Case has no results."""
        terms = self.combos[cid]["terms"]
        ids = list(dict.fromkeys(self.leaves(terms)))
        missing = [c for c in ids if c not in self.cases]
        if missing:
            self.warn(f"Combination {self.combos[cid].get('name', cid)}: {len(missing)} Cases have no results; not calculated")
            return None
        self._check(ids)
        return {n: (rows, meta, self.sum(terms, n, rows)) for n, (rows, meta) in self._common(ids).items()}

    # ----------------------------------------------------------------- results
    @staticmethod
    def _config_rows(f, order):
        """(index per entry, list of JSON rows) for the factors {case: array} of one extreme."""
        zero = np.zeros(next(iter(f.values())).shape)
        m = np.stack([f.get(c, zero).ravel() for c in order], axis=1)
        uniq, inv = np.unique(np.round(m, 12), axis=0, return_inverse=True)
        texts = [json.dumps({"terms": [{"case": c, "factor": float(x)} for c, x in zip(order, row)]}) for row in uniq]
        return np.asarray(inv).ravel(), texts

    def _indexed(self, ext, order, table):
        """(hi, lo, governing hi, governing lo) with rows of `table` (text -> index)."""
        gov = []
        for f in (ext.fhi, ext.flo):
            inv, texts = self._config_rows(f, order)
            ids = np.array([table.setdefault(t, len(table)) for t in texts], np.int32)
            gov.append(ids[inv].reshape(ext.hi.shape))
        return ext.hi, ext.lo, gov[0], gov[1]

    def combination_result(self, cid):
        res = self.combination(cid)
        if not res:
            return None
        order = list(dict.fromkeys(self.leaves(self.combos[cid]["terms"])))
        table, q = {}, {}
        for n, (rows, meta, ext) in res.items():
            hi, lo, gh, gl = self._indexed(ext, order, table)
            q[n] = dict(meta, rows=rows, values=np.stack([hi, lo], axis=-1), governing=np.stack([gh, gl], axis=-1))
        return dict(id=cid, quantities=q, configurations=list(table))

    def _member(self, m, name, table):
        """[(rows, hi, lo, governing hi, governing lo)] of one Envelope member for a quantity."""
        out = []
        if "case" in m:
            cr = self.cases.get(m["case"])
            if cr is None:
                self.warn("an Envelope member Case has no results; left out [R5]")
                return out
            subs = [(k + 1, s[1]) for k, s in enumerate(cr.subs)] or [(None, cr.quantities)]
            for sub, quantities in subs:
                if name not in quantities:
                    self.warn(f"{name}: a member has no result for it; left out [R5]")
                    continue
                q = quantities[name]
                v = np.asarray(q["values"], float)
                conf = {"case": m["case"]} if sub is None else {"case": m["case"], "sub_index": sub}
                g = np.full(v.shape[:-1] if self._traffic(cr) else v.shape, table.setdefault(json.dumps(conf), len(table)), np.int32)
                out.append((list(q["rows"]), v[..., 0], v[..., 1], g, g) if self._traffic(cr) else (list(q["rows"]), v, v, g, g))
        elif "combination" in m:
            res = self.combination(m["combination"])
            if res and name in res:
                rows, meta, ext = res[name]
                order = list(dict.fromkeys(self.leaves(self.combos[m["combination"]]["terms"])))
                out.append((rows,) + self._indexed(ext, order, table))
            elif res is not None:
                self.warn(f"{name}: a member Combination has no result for it; left out [R5]")
        elif "envelope" in m:
            for mm in self.envs[m["envelope"]]["members"]:
                out += self._member(mm, name, table)
        else:
            self.warn("a Scaled Modes member is not supported; left out")
        return out

    def envelope_result(self, eid):
        env = self.envs[eid]
        names, metas = [], {}

        def collect(members):
            for m in members:
                if "case" in m and m["case"] in self.cases:
                    cr = self.cases[m["case"]]
                    for quantities in ([s[1] for s in cr.subs] or [cr.quantities]):
                        for n, q in quantities.items():
                            if n not in metas:
                                names.append(n)
                                metas[n] = {k: v for k, v in q.items() if k not in ("values", "rows", "governing")}
                elif "combination" in m:
                    for c in self.leaves(self.combos[m["combination"]]["terms"]):
                        collect([{"case": c}])
                elif "envelope" in m:
                    collect(self.envs[m["envelope"]]["members"])
        collect(env["members"])
        table, q = {}, {}
        for n in names:
            parts = [p for m in env["members"] for p in self._member(m, n, table)]
            parts = [p for p in parts if p[1].shape[1:] == parts[0][1].shape[1:]]
            if not parts:
                continue
            rows = list(dict.fromkeys(u for p in parts for u in p[0]))
            pos = {u: i for i, u in enumerate(rows)}
            shape = (len(rows),) + parts[0][1].shape[1:]
            hi, lo = np.full(shape, -np.inf), np.full(shape, np.inf)
            gh, gl = np.zeros(shape, np.int32), np.zeros(shape, np.int32)
            for r, phi, plo, pgh, pgl in parts:
                ix = np.array([pos[u] for u in r])
                bh, bl = phi > hi[ix], plo < lo[ix]
                hi[ix] = np.where(bh, phi, hi[ix])
                gh[ix] = np.where(bh, pgh, gh[ix])
                lo[ix] = np.where(bl, plo, lo[ix])
                gl[ix] = np.where(bl, pgl, gl[ix])
            q[n] = dict(metas[n], rows=rows, values=np.stack([hi, lo], axis=-1), governing=np.stack([gh, gl], axis=-1))
        if not q:
            return None
        return dict(id=eid, quantities=q, configurations=list(table))

    def all(self):
        """The results of every Combination with choices and every Envelope that can be calculated."""
        out = []
        for cid, c in self.combos.items():
            try:
                if self.has_choice(c["terms"]):
                    r = self.combination_result(cid)
                    if r:
                        out.append(r)
            except (NotImplementedError, ValueError, KeyError) as e:
                self.warn(f"Combination {c.get('name', cid)} is not calculated: {e}")
        for eid, e in self.envs.items():
            try:
                r = self.envelope_result(eid)
                if r:
                    out.append(r)
            except (NotImplementedError, ValueError, KeyError) as ex:
                self.warn(f"Envelope {e.get('name', eid)} is not calculated: {ex}")
        return out
