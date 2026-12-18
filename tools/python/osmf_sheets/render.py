"""PDF of evaluated verification sheets (Dutch labels), with a title block on every page."""
from __future__ import annotations

import ast
import datetime
import hashlib
import re
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import (BaseDocTemplate, CondPageBreak, Flowable, Frame, KeepTogether, PageBreak, PageTemplate,
                                Paragraph, Spacer, Table, TableStyle)

from . import __version__
from .sheet import is_model_call
from .typeset import BOLD, FONT, GREY, INK, Formula, fmt_number, hbox, name_box, quantity_box, space, text
from .units import Quantity, pretty_unit

ACC = colors.HexColor("#1f5f8b")
OK = colors.HexColor("#1a7f37")
BAD = colors.HexColor("#b42318")
LINE = colors.HexColor("#c9d1d9")

body = ParagraphStyle("body", fontName=FONT, fontSize=9, leading=12, textColor=INK, spaceAfter=4)
desc = ParagraphStyle("desc", parent=body, fontSize=8.5, leading=10.5, textColor=colors.HexColor("#333333"), spaceAfter=0)
note = ParagraphStyle("note", parent=body, fontSize=7, leading=8.5, textColor=GREY, spaceAfter=0)
err = ParagraphStyle("err", parent=note, textColor=BAD)
h1 = ParagraphStyle("h1", fontName=BOLD, fontSize=12, leading=15, textColor=ACC, spaceBefore=8, spaceAfter=4)
h2 = ParagraphStyle("h2", fontName=BOLD, fontSize=10, leading=13, textColor=INK, spaceBefore=6, spaceAfter=2)
h3 = ParagraphStyle("h3", parent=h2, fontSize=9)
big = ParagraphStyle("big", fontName=BOLD, fontSize=16, leading=20, textColor=ACC, spaceAfter=6)

PAGE_W, PAGE_H = A4
MARGIN = 16 * mm
COLS = (50 * mm, PAGE_W - 2 * MARGIN - 50 * mm - 22 * mm, 22 * mm)


def value_text(v, prec=4):
    if isinstance(v, Quantity):
        n, u = v.in_unit()
        m, e = fmt_number(n, prec)
        s = m + (f"·10<super>{e}</super>" if e is not None else "")
        return s + (" " + escape(pretty_unit(u)) if u else "")
    return escape(str(v))


class Math(Flowable):
    """Pieces of a formula joined by '=' signs, broken over lines at the '=' signs when they do not fit."""

    def __init__(self, pieces, size=10, sep="=", note_text="", note_color=GREY, optional=()):
        super().__init__()
        self.optional = {id(pieces[k]) for k in optional}
        self.pieces, self.size, self.sep = [p for p in pieces if p is not None], size, sep
        self.note_text, self.note_color = note_text, note_color

    def wrap(self, aw, ah):
        eq = text(f" {self.sep} ", self.size)
        rows, cur, w = [], [], 0.0
        room = aw - 1.2 * self.size - eq.w
        # a substitution that would have to be drawn much smaller is left out: the formula and the result remain
        pieces = [p if p.w <= room else scaled(p, room / p.w) for p in self.pieces
                  if p.w <= room / 0.75 or id(p) not in self.optional]
        for k, p in enumerate(pieces):
            add = p.w + (eq.w if k else 0)
            if cur and w + add > aw:
                rows.append(cur)
                cur, w = [], 1.2 * self.size
            cur.append((p, k > 0))
            w += add
        if cur:
            rows.append(cur)
        self.rows = []
        for r in rows:
            parts = []
            if r is not rows[0]:
                parts.append(space(1.2 * self.size))
            for p, lead in r:
                if lead:
                    parts.append(eq)
                parts.append(p)
            self.rows.append(hbox(parts))
        self.note_p = Paragraph(self.note_text, ParagraphStyle("n", parent=note, textColor=self.note_color)) if self.note_text else None
        self.h = sum(b.a + b.d + 2 for b in self.rows)
        if self.note_p:
            self.nh = self.note_p.wrap(aw, ah)[1]
            self.h += self.nh + 1
        self.aw = aw
        return aw, self.h

    def draw(self):
        y = self.h
        for b in self.rows:
            y -= b.a + 1
            b.draw(self.canv, 0, y)
            y -= b.d + 1
        if self.note_p:
            self.note_p.drawOn(self.canv, 0, y - self.nh - 1)


def scaled(b, f):
    """A box drawn smaller, for a formula that is wider than the column."""
    def draw(c, x, y):
        c.saveState()
        c.translate(x, y)
        c.scale(f, f)
        b.draw(c, 0, 0)
        c.restoreState()
    from .typeset import Box
    return Box(b.w * f, b.a * f, b.d * f, draw)


class Header(Flowable):
    """Sets the text of the title block from this point on."""

    def __init__(self, state, **info):
        super().__init__()
        self.state, self.info = state, info

    def wrap(self, aw, ah):
        return 0, 0

    def draw(self):
        self.state.update(self.info)


def _row(cells, style=()):
    t = Table([cells], colWidths=COLS)
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 2),
                           ("RIGHTPADDING", (0, 0), (-1, -1), 2), ("TOPPADDING", (0, 0), (-1, -1), 2.5),
                           ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5), ("LINEBELOW", (0, 0), (-1, -1), 0.25, LINE), *style]))
    return t


def _interpolate(s, values, prec):
    out, last = [], 0
    for m in re.finditer(r"\{(\w+)\}", s):
        out.append(escape(s[last:m.start()]))
        out.append(value_text(values[m.group(1)], prec) if m.group(1) in values else escape(m.group(0)))
        last = m.end()
    out.append(escape(s[last:]))
    return "".join(out)


def _simple(tree):
    """A literal: shown as `name = value` only."""
    if isinstance(tree, ast.Constant):
        return True
    if isinstance(tree, ast.UnaryOp) and isinstance(tree.op, ast.USub):
        return _simple(tree.operand)
    return isinstance(tree, ast.Call) and isinstance(tree.func, ast.Name) and tree.func.id == "__q"


def _names(tree):
    return any(isinstance(n, ast.Name) and n.id not in ("pi", "π") for n in ast.walk(tree)) or \
        any(isinstance(n, ast.Call) and is_model_call(n) for n in ast.walk(tree))


def sheet_flowables(result, state, info, call_value=None):
    """The flowables of one evaluated sheet."""
    sh = result.sheet
    prec = sh.precision
    vals = result.values
    fx = Formula(10, prec)
    sub = Formula(10, prec, values=vals, call_value=call_value)
    flow = [Header(state, **info)]
    for ln in result.lines:
        it = ln.item
        if it.kind == "heading":
            flow.append(CondPageBreak(30 * mm))
            flow.append(Paragraph(escape(it.text), (h1, h2, h3)[it.level - 1]))
        elif it.kind == "text":
            flow.append(Paragraph(_interpolate(it.text, vals, prec), body))
        elif it.kind == "page":
            flow.append(PageBreak())
        elif it.kind == "define":
            left = name_box(it.name, 10)
            if ln.error:
                pieces = [left, fx.box(it.tree)]
                m = Math(pieces, note_text="fout: " + escape(ln.error), note_color=BAD)
                flow.append(_row([Paragraph(escape(it.text), desc), m, Paragraph("fout", err)]))
                continue
            res = quantity_box(ln.value, 10, prec)
            opt = ()
            if ln.given or ln.model or _simple(it.tree):
                pieces = [left, res]
            elif isinstance(it.tree, ast.Name):
                pieces = [left, fx.box(it.tree), res]
            else:
                pieces, opt = [left, fx.box(it.tree)], ()
                if _names(it.tree):
                    pieces.append(sub.box(it.tree))
                    opt = (2,)
                pieces.append(res)
            n = ln.note
            if ln.model:
                n = "uit het model: " + escape(n)
            elif ln.given:
                n = "opgegeven bij het aansturen van het blad (in het blad: " + escape(it.source) + ")"
            flow.append(_row([Paragraph(escape(it.text), desc), Math(pieces, note_text=n, optional=opt), ""]))
        elif it.kind == "check":
            if ln.error:
                m = Math([fx.box(it.tree)], note_text="fout: " + escape(ln.error), note_color=BAD)
                flow.append(_row([Paragraph(escape(it.text), desc), m, Paragraph("fout", err)]))
                continue
            pieces, opt = [fx.box(it.tree)], ()
            if _names(it.tree):
                pieces.append(sub.box(it.tree))
                opt = (1,)
            if ln.sides and not all(isinstance(x, ast.Name) or _simple(x) for x in (it.tree.left, it.tree.comparators[0])):
                sym = {ast.Lt: "<", ast.LtE: "≤", ast.Gt: ">", ast.GtE: "≥"}[type(it.tree.ops[0])]
                pieces.append(hbox([quantity_box(ln.sides[0], 10, prec), text(f" {sym} ", 10), quantity_box(ln.sides[1], 10, prec)]))
            n = f"benutting {fmt_number(ln.ratio, 3)[0]}" if ln.ratio is not None else ""
            st = Paragraph(("<b>voldoet</b>" if ln.ok else "<b>voldoet niet</b>"),
                           ParagraphStyle("st", parent=desc, textColor=OK if ln.ok else BAD, alignment=2))
            flow.append(_row([Paragraph(escape(it.text), desc), Math(pieces, sep="→", note_text=n, optional=opt if len(pieces) > 2 else ()), st]))
    return flow


def _page(state, title):
    def draw(c, doc):
        c.saveState()
        x0, x1 = MARGIN, PAGE_W - MARGIN
        top = PAGE_H - 8 * mm
        c.setStrokeColor(INK)
        c.setLineWidth(0.6)
        c.rect(x0, top - 15 * mm, x1 - x0, 15 * mm)
        c.line(x0 + 110 * mm, top - 15 * mm, x0 + 110 * mm, top)
        c.setFont(BOLD, 10)
        c.setFillColor(ACC)
        c.drawString(x0 + 2 * mm, top - 5 * mm, state.get("title") or title)
        c.setFillColor(INK)
        c.setFont(FONT, 7.5)
        c.drawString(x0 + 2 * mm, top - 9 * mm, state.get("code", ""))
        c.drawString(x0 + 2 * mm, top - 13 * mm, state.get("object", ""))
        c.drawString(x0 + 112 * mm, top - 5 * mm, "Project: " + state.get("project", ""))
        c.drawString(x0 + 112 * mm, top - 9 * mm, state.get("case", ""))
        c.drawString(x0 + 112 * mm, top - 13 * mm, f"Datum: {state.get('date', '')}")
        c.drawRightString(x1 - 2 * mm, top - 13 * mm, f"blad {doc.page}")
        c.setFont(FONT, 6.5)
        c.setFillColor(GREY)
        c.drawString(x0, 8 * mm, state.get("footer", ""))
        c.drawRightString(x1, 8 * mm, f"osmf-sheet {__version__}")
        c.restoreState()
    return draw


def _doc(path, title):
    doc = BaseDocTemplate(str(path), pagesize=A4, leftMargin=MARGIN, rightMargin=MARGIN, topMargin=26 * mm,
                          bottomMargin=14 * mm, title=title, author="osmf-sheet")
    return doc


def write_pdf(path, results, project="", title="", summary=None, call_values=None):
    """results: list of (Result, info dict with object/case labels). summary: optional rows for a first page."""
    state = {"project": project, "date": datetime.date.today().isoformat()}
    first = results[0][0].sheet
    state.update(title=title or first.title, code=first.code)
    digest = hashlib.sha256(first.text.encode()).hexdigest()[:12]
    state["footer"] = f"rekenblad {first.path.split('/')[-1] if first.path else ''} (sha256 {digest})"
    doc = _doc(path, title or first.title)
    frame = Frame(MARGIN, doc.bottomMargin, PAGE_W - 2 * MARGIN, PAGE_H - doc.topMargin - doc.bottomMargin, id="f",
                  leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame], onPageEnd=_page(state, title))])
    flow = []
    if summary:
        flow += summary_flowables(summary, state, title or first.title)
    for k, (res, info) in enumerate(results):
        if k or summary:
            flow.append(PageBreak())
        cv = (call_values or {}).get(k)
        flow += sheet_flowables(res, state, dict(title=res.sheet.title or title, code=res.sheet.code, **info), cv)
        flow.append(Spacer(1, 4 * mm))
        u = res.unity
        verdict = ("Alle toetsen voldoen" if res.ok else "Niet alle toetsen voldoen") + \
            (f"; grootste benutting {fmt_number(u, 3)[0]}." if u is not None else ".")
        flow.append(KeepTogether([Paragraph(f"<b>{verdict}</b>", ParagraphStyle("v", parent=body, textColor=OK if res.ok else BAD))]))
    doc.build(flow)


def summary_flowables(rows, state, title):
    """rows: dicts with object, case, unity, ok, note."""
    flow = [Header(state, object="Overzicht", case=""), Paragraph(escape(title), big),
            Paragraph("Per object de maatgevende uitkomst over alle invoer van de toetsing. De volgende bladen tonen per "
                      "object de volledige berekening voor de maatgevende invoer.", body)]
    data = [["Object", "Maatgevend", "Benutting", "Uitkomst"]]
    for r in rows:
        data.append([Paragraph(escape(r["object"]), desc), Paragraph(escape(r.get("case", "")), desc),
                     fmt_number(r["unity"], 3)[0] if r.get("unity") is not None else "–",
                     Paragraph("<b>voldoet</b>" if r["ok"] else "<b>voldoet niet</b>",
                               ParagraphStyle("s", parent=desc, textColor=OK if r["ok"] else BAD))])
    t = Table(data, colWidths=(60 * mm, 65 * mm, 22 * mm, 31 * mm), repeatRows=1)
    t.setStyle(TableStyle([("FONT", (0, 0), (-1, 0), BOLD, 8.5), ("FONT", (0, 1), (-1, -1), FONT, 8.5),
                           ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eef2f5")), ("GRID", (0, 0), (-1, -1), 0.25, LINE),
                           ("VALIGN", (0, 0), (-1, -1), "TOP"), ("ALIGN", (2, 1), (2, -1), "RIGHT")]))
    flow.append(t)
    return flow
