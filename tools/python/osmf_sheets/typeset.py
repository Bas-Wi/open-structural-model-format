"""Formulas as boxes on a reportlab canvas: fractions, roots, sub- and superscripts, as in a hand calculation.

A Box has a width w, a height above the baseline a and a depth below it d, and draws itself with its baseline at y.
"""
from __future__ import annotations

import ast
import math
import os
from pathlib import Path

from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

from .units import Quantity, pretty_unit

# ------------------------------------------------------------------ fonts
_CANDIDATES = [
    ("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
    ("/Library/Fonts/Arial Unicode.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    ("/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
    ("C:/Windows/Fonts/arial.ttf", "C:/Windows/Fonts/arialbd.ttf"),
    ("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf", "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"),
]


def _fonts():
    env = os.environ.get("OSMF_SHEET_FONT")
    cands = ([(env, os.environ.get("OSMF_SHEET_FONT_BOLD", env))] if env else []) + _CANDIDATES
    for reg, bold in cands:
        if reg and Path(reg).exists():
            try:
                pdfmetrics.registerFont(TTFont("SheetSans", reg))
                pdfmetrics.registerFont(TTFont("SheetSans-Bold", bold if Path(bold).exists() else reg))
                pdfmetrics.registerFontFamily("SheetSans", normal="SheetSans", bold="SheetSans-Bold",
                                              italic="SheetSans", boldItalic="SheetSans-Bold")
                return "SheetSans", "SheetSans-Bold", True
            except Exception:
                continue
    return "Helvetica", "Helvetica-Bold", False


FONT, BOLD, UNICODE = _fonts()
INK = colors.HexColor("#111111")
GREY = colors.HexColor("#666666")

GREEK = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "epsilon": "ε", "eps": "ε", "zeta": "ζ", "eta": "η",
         "theta": "θ", "kappa": "κ", "lambda": "λ", "lam": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "rho": "ρ", "sigma": "σ",
         "tau": "τ", "phi": "φ", "chi": "χ", "psi": "ψ", "omega": "ω", "Gamma": "Γ", "Delta": "Δ", "Theta": "Θ",
         "Lambda": "Λ", "Sigma": "Σ", "Phi": "Φ", "Psi": "Ψ", "Omega": "Ω"}
SUBSCRIPT_WORDS = {"Ed", "Rd", "Rk", "Sd", "pl", "el", "eff", "cr", "max", "min", "tot", "red", "net", "ser", "v", "c"}


def _txt(s):
    if UNICODE:
        return s
    return (s.replace("·", "*").replace("−", "-").replace("≤", "<=").replace("≥", ">=").replace("≠", "<>")
            .translate(str.maketrans("²³⁴⁶⁻¹⁰⁵⁷⁸⁹", "234-1-0-----")))


class Box:
    def __init__(self, w, a, d, draw=None):
        self.w, self.a, self.d = w, a, d
        self._draw = draw

    def draw(self, c, x, y):
        if self._draw:
            self._draw(c, x, y)


def text(s, size, font=None, italic=False, color=INK):
    s = _txt(s)
    font = font or FONT
    w = pdfmetrics.stringWidth(s, font, size)
    asc = 0.75 * size
    desc = 0.22 * size

    def draw(c, x, y):
        c.saveState()
        c.setFont(font, size)
        c.setFillColor(color)
        if italic:
            c.translate(x, y)
            c.transform(1, 0, 0.2, 1, 0, 0)
            c.drawString(0, 0, s)
        else:
            c.drawString(x, y, s)
        c.restoreState()
    return Box(w + (0.06 * size if italic else 0), asc, desc, draw)


def hbox(boxes, gap=0.0):
    boxes = [b for b in boxes if b is not None]
    w = sum(b.w for b in boxes) + gap * max(len(boxes) - 1, 0)
    a = max((b.a for b in boxes), default=0)
    d = max((b.d for b in boxes), default=0)

    def draw(c, x, y):
        for b in boxes:
            b.draw(c, x, y)
            x += b.w + gap
    return Box(w, a, d, draw)


def space(w):
    return Box(w, 0, 0)


def script(base, sub=None, sup=None, size=10):
    sh_sub, sh_sup = 0.25 * size, 0.42 * size

    def draw(c, x, y):
        base.draw(c, x, y)
        if sub:
            sub.draw(c, x + base.w + 0.3, y - sh_sub)
        if sup:
            sup.draw(c, x + base.w + 0.5, y + max(sh_sup, base.a - 0.5 * sup.a))
    w = base.w + max(sub.w + 0.3 if sub else 0, sup.w + 0.5 if sup else 0)
    a = max(base.a, (max(sh_sup, base.a - 0.5 * sup.a) + sup.a) if sup else 0)
    d = max(base.d, (sh_sub + sub.d) if sub else 0)
    return Box(w, a, d, draw)


def frac(num, den, size):
    axis, gap, pad = 0.3 * size, 0.18 * size, 0.15 * size
    w = max(num.w, den.w) + 2 * pad

    def draw(c, x, y):
        num.draw(c, x + (w - num.w) / 2, y + axis + gap + num.d)
        den.draw(c, x + (w - den.w) / 2, y + axis - gap - den.a)
        c.saveState()
        c.setLineWidth(0.04 * size + 0.1)
        c.setStrokeColor(INK)
        c.line(x + 0.05 * size, y + axis, x + w - 0.05 * size, y + axis)
        c.restoreState()
    return Box(w + 0.1 * size, axis + gap + num.d + num.a, max(0, den.a + den.d + gap - axis), draw)


def radical(body, size):
    lead, top = 0.55 * size, 0.12 * size

    def draw(c, x, y):
        c.saveState()
        c.setLineWidth(0.05 * size + 0.1)
        c.setStrokeColor(INK)
        h = body.a + top
        p = c.beginPath()
        p.moveTo(x, y + 0.35 * size)
        p.lineTo(x + 0.15 * size, y + 0.45 * size)
        p.lineTo(x + 0.3 * size, y - body.d)
        p.lineTo(x + lead - 0.05 * size, y + h)
        p.lineTo(x + lead + body.w + 0.1 * size, y + h)
        c.drawPath(p, stroke=1, fill=0)
        c.restoreState()
        body.draw(c, x + lead + 0.05 * size, y)
    return Box(lead + body.w + 0.2 * size, body.a + top + 0.06 * size, body.d + 0.03 * size, draw)


def fence(body, size, left="(", right=")"):
    """Parentheses or bars that grow with the body."""
    plain = body.a <= 0.95 * size and body.d <= 0.45 * size
    if plain and left in "(|" and right in ")|":
        return hbox([text(left, size), body, text(right, size)])
    fw = 0.35 * size

    def mark(c, x, y, ch, flip):
        top, bot = y + body.a, y - body.d
        c.saveState()
        c.setLineWidth(0.05 * size + 0.1)
        c.setStrokeColor(INK)
        if ch == "|":
            c.line(x + fw / 2, bot, x + fw / 2, top)
        else:
            x0, x1 = (x + fw * 0.75, x + fw * 0.2) if not flip else (x + fw * 0.25, x + fw * 0.8)
            p = c.beginPath()
            p.moveTo(x0, top)
            p.curveTo(x1, top - 0.3 * (top - bot), x1, bot + 0.3 * (top - bot), x0, bot)
            c.drawPath(p, stroke=1, fill=0)
        c.restoreState()

    def draw(c, x, y):
        mark(c, x, y, left, False)
        body.draw(c, x + fw, y)
        mark(c, x + fw + body.w, y, right, True)
    return Box(body.w + 2 * fw, body.a + 0.05 * size, body.d + 0.05 * size, draw)


# ---------------------------------------------------------------- numbers
_SUPD = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


def fmt_number(x, prec=4, decimal=","):
    """(mantissa text, exponent or None): 4 significant digits, an exponent of ten in steps of three for very large
    or very small values, trailing zeros removed."""
    if x == 0 or not math.isfinite(x):
        return ("0" if x == 0 else str(x)), None
    e = math.floor(math.log10(abs(x)))
    exp = None
    if e >= 5 or e < -3:
        exp = 3 * math.floor(e / 3)
        x = x / 10 ** exp
        e -= exp
    digits = max(0, prec - 1 - e)
    s = f"{x:.{digits}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    if s in ("-0",):
        s = "0"
    return s.replace(".", decimal).replace("-", "−"), exp


def number_box(x, size, prec=4):
    m, exp = fmt_number(x, prec)
    if exp is None:
        return text(m, size)
    return script(text(m + "·10", size), sup=text(str(exp).replace("-", "−"), 0.7 * size), size=size)


def unit_box(unit, size):
    u = pretty_unit(unit)
    return text(u, size) if u else None


def quantity_box(q, size, prec=4, unit=None):
    if isinstance(q, bool):
        return text("waar" if q else "onwaar", size)
    if isinstance(q, str):
        return text(q, size)
    n, u = q.in_unit(unit)
    nb = number_box(n, size, prec)
    ub = unit_box(u, size)
    return hbox([nb, space(0.25 * size), ub]) if ub else nb


def name_box(name, size):
    parts = name.split("_")
    base = GREEK.get(parts[0], parts[0])
    sub = ",".join(GREEK.get(p, p) for p in parts[1:] if p)
    # a Greek letter or a single letter is italic; a word (UC, max) upright
    b = text(base, size, italic=len(base) == 1 and base.isalpha() and base.isascii())
    if not sub:
        return b
    return script(b, sub=text(sub, 0.7 * size), size=size)


# ---------------------------------------------------------------- formulas
PREC = {ast.Add: 1, ast.Sub: 1, ast.Mult: 2, ast.Div: 2, ast.Pow: 4}
CMP = {ast.Lt: "<", ast.LtE: "≤", ast.Gt: ">", ast.GtE: "≥", ast.Eq: "=", ast.NotEq: "≠"}
FUNCNAMES = {"__if": "als", "log10": "log", "ln": "ln"}


class Formula:
    """Turns an expression tree into a Box. With `values`, every name is replaced by its value (substitution)."""

    def __init__(self, size=10, prec=4, values=None, call_value=None):
        self.size, self.prec, self.values, self.call_value = size, prec, values, call_value

    def box(self, node, size=None):
        return self._box(node, size or self.size)[0]

    def _op(self, s, size):
        return hbox([space(0.22 * size), text(s, size), space(0.22 * size)])

    def _box(self, node, size):
        """(box, precedence): precedence 9 is atomic."""
        if isinstance(node, ast.Constant):
            if isinstance(node.value, str):
                return text(node.value, size), 9
            return number_box(float(node.value), size, 10), (9 if node.value >= 0 else 0)
        if isinstance(node, ast.Name):
            if self.values is not None and node.id in self.values:
                v = self.values[node.id]
                b = quantity_box(v, size, self.prec)
                p = 9 if (not isinstance(v, Quantity) or (v.dimensionless and v.value >= 0)) else (2 if v.value >= 0 else 0)
                return b, p
            if node.id in ("pi", "π"):
                return text("π", size), 9
            return name_box(node.id, size), 9
        if isinstance(node, ast.BinOp):
            op = type(node.op)
            p = PREC.get(op, 2)
            if op is ast.Div:
                return frac(self.box(node.left, size), self.box(node.right, size), size), 3
            if op is ast.Pow:
                base, bp = self._box(node.left, size)
                if bp < 9:
                    base = fence(base, size)
                return script(base, sup=self.box(node.right, 0.7 * size), size=size), 4
            left, lp = self._box(node.left, size)
            right, rp = self._box(node.right, size)
            if lp < p:
                left = fence(left, size)
            if rp < p or (rp == p and op is ast.Sub):
                right = fence(right, size)
            sym = {ast.Add: "+", ast.Sub: "−", ast.Mult: "·"}[op]
            return hbox([left, self._op(sym, size), right]), p
        if isinstance(node, ast.UnaryOp):
            b, bp = self._box(node.operand, size)
            if isinstance(node.op, ast.UAdd):
                return b, bp
            if isinstance(node.op, ast.Not):
                return hbox([text("niet ", size), b]), 1
            if bp < 2:
                b = fence(b, size)
            return hbox([text("−", size), b]), 0
        if isinstance(node, ast.Compare):
            parts = [self.box(node.left, size)]
            for op, r in zip(node.ops, node.comparators):
                parts += [self._op(CMP[type(op)], size), self.box(r, size)]
            return hbox(parts), 0
        if isinstance(node, ast.BoolOp):
            word = " en " if isinstance(node.op, ast.And) else " of "
            parts = []
            for k, v in enumerate(node.values):
                if k:
                    parts.append(text(word, size))
                parts.append(self.box(v, size))
            return hbox(parts), 0
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fn = node.func.id
            if fn == "__q":
                q = Quantity.of(node.args[0].value, node.args[1].value)
                nb = number_box(float(node.args[0].value), size, 10)
                return hbox([nb, space(0.25 * size), unit_box(node.args[1].value, size)]), (2 if q.value >= 0 else 0)
            if self.values is not None and self.call_value and fn in ("fem", "section", "material", "length"):
                return quantity_box(self.call_value(node), size, self.prec), 2
            if fn == "sqrt" and len(node.args) == 1:
                return radical(self.box(node.args[0], size), size), 9
            if fn == "abs" and len(node.args) == 1:
                return fence(self.box(node.args[0], size), size, "|", "|"), 9
            args = []
            for k, a in enumerate(node.args):
                if k:
                    args.append(text("; ", size))
                args.append(self.box(a, size))
            for kw in node.keywords:
                args += [text("; ", size), text(kw.arg + " = ", size), self.box(kw.value, size)]
            return hbox([text(FUNCNAMES.get(fn, fn), size), fence(hbox(args), size)]), 9
        return text(ast.unparse(node), size), 9
