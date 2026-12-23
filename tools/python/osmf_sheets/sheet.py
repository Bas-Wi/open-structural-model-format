"""Verification sheets: a plain-text calculation that reads like a hand calculation.

A sheet is a UTF-8 text file (extension `.osheet`). Each line is one of:

    # Heading                      heading (## for a subheading)
    @title Toets ligger            directive: @title, @code, @precision 4, @page (new page)
    -- a remark                    not shown
    Description: name := expr      definition; the description is optional
    Description: name := expr in kNm     with a display unit
    Description: check a <= b      check; the sheet passes when every check holds
    any other text                 text; {name} shows the value of name

Expressions use + - * / ^ ( ), numbers with a unit in brackets (355[MPa], 628.4e3[mm^3]), the functions sqrt,
abs, min, max, sin, cos, tan, asin, acos, atan, ln, log10, exp, if(condition, a, b), the constant pi, and the
model functions of the context (fem, section, material, length). A name like M_c_Rd is shown as M with the
subscript c,Rd; gamma_M0 is shown as γ with the subscript M0.
"""
from __future__ import annotations

import ast
import re
from dataclasses import dataclass, field

from .units import CONSTANTS, FUNCTIONS, Quantity, UnitError, parse_unit


class SheetError(ValueError):
    pass


@dataclass
class Item:
    kind: str                 # heading, text, define, check, page
    lineno: int
    text: str = ""            # heading or text, or the description of a define or check
    level: int = 1
    name: str = ""
    source: str = ""          # the expression as written
    tree: ast.AST = None
    unit: str = None          # display unit of a define


@dataclass
class Sheet:
    items: list
    title: str = ""
    code: str = ""
    precision: int = 4
    path: str = ""
    text: str = ""

    @classmethod
    def read(cls, path):
        with open(path, encoding="utf-8") as f:
            s = cls.parse(f.read())
        s.path = str(path)
        return s

    @classmethod
    def parse(cls, text):
        items, meta = [], dict(title="", code="", precision=4)
        for n, raw in enumerate(text.splitlines(), start=1):
            line = raw.strip()
            if not line or line.startswith("--"):
                if items and items[-1].kind == "text" and not line:
                    items.append(Item("blank", n))
                continue
            if line.startswith("#"):
                level = len(line) - len(line.lstrip("#"))
                items.append(Item("heading", n, line.lstrip("#").strip(), level=min(level, 3)))
                continue
            if line.startswith("@"):
                key, _, val = line[1:].partition(" ")
                if key == "page":
                    items.append(Item("page", n))
                elif key in ("title", "code"):
                    meta[key] = val.strip()
                elif key == "precision":
                    meta["precision"] = int(val)
                else:
                    raise SheetError(f"line {n}: unknown directive @{key}")
                continue
            m = re.match(r"^(?:(?P<desc>.*?):\s+)?(?P<name>[^\W\d]\w*)\s*:=\s*(?P<expr>.+)$", line)
            if m:
                expr, unit = m.group("expr"), None
                u = re.search(r"\s+in\s+(\S+)\s*$", expr)
                if u:
                    expr, unit = expr[:u.start()], u.group(1)
                    parse_unit(unit)
                items.append(Item("define", n, (m.group("desc") or "").strip(), name=m.group("name"), source=expr.strip(),
                                  tree=parse_expr(expr, n), unit=unit))
                continue
            m = re.match(r"^(?:(?P<desc>.*?):\s+)?check\s+(?P<expr>.+)$", line)
            if m:
                items.append(Item("check", n, (m.group("desc") or "").strip(), source=m.group("expr").strip(),
                                  tree=parse_expr(m.group("expr"), n)))
                continue
            if items and items[-1].kind == "text":
                items[-1].text += " " + line
            else:
                items.append(Item("text", n, line))
        items = [i for i in items if i.kind != "blank"]
        s = cls(items, **meta)
        s.text = text
        return s


_REPL = {"≤": "<=", "≥": ">=", "≠": "!=", "·": "*", "×": "*", "−": "-", "^": "**"}
_UNIT_LIT = re.compile(r"(?<![\w.])(\d+(?:\.\d*)?(?:[eE][-+]?\d+)?|\.\d+(?:[eE][-+]?\d+)?)\s*\[([^\]]+)\]")


def parse_expr(src: str, lineno=0) -> ast.AST:
    s = _UNIT_LIT.sub(lambda m: f'__q({m.group(1)}, "{m.group(2)}")', src)
    parts = re.split(r'("[^"]*"|\'[^\']*\')', s)          # operators are replaced outside strings only
    for k in range(0, len(parts), 2):
        for a, b in _REPL.items():
            parts[k] = parts[k].replace(a, b)
    s = "".join(parts)
    s = re.sub(r"\bif\s*\(", "__if(", s)
    try:
        tree = ast.parse(s.strip(), mode="eval").body
    except SyntaxError as e:
        raise SheetError(f"line {lineno}: cannot read the expression {src.strip()!r} ({e.msg})") from None
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "__q":
            parse_unit(node.args[1].value)
    return tree


# ------------------------------------------------------------------ evaluation
@dataclass
class Line:
    """The evaluated form of a define or a check."""
    item: Item
    value: object = None              # Quantity, bool or str
    error: str = ""
    note: str = ""                    # where a value from the model or from outside came from
    given: bool = False               # value given from outside the sheet
    model: bool = False               # value read from the model
    ok: bool = None                   # checks
    ratio: float = None               # checks a <= b: a / b
    sides: tuple = None               # checks a <= b: the values of a and b


@dataclass
class Result:
    sheet: Sheet
    lines: list
    values: dict
    context_label: str = ""
    meta: dict = field(default_factory=dict)

    @property
    def checks(self):
        return [ln for ln in self.lines if ln.item.kind == "check"]

    @property
    def errors(self):
        return [ln for ln in self.lines if ln.error]

    @property
    def ok(self):
        return not self.errors and all(c.ok for c in self.checks)

    @property
    def unity(self):
        r = [c.ratio for c in self.checks if c.ratio is not None]
        return max(r) if r else None

    def as_dict(self):
        def val(v):
            if isinstance(v, Quantity):
                n, u = v.in_unit()
                return {"value": n, "unit": u, "si": v.value}
            return v
        return dict(title=self.sheet.title, context=self.context_label, ok=self.ok, unity=self.unity,
                    values={k: val(v) for k, v in self.values.items()},
                    checks=[dict(line=c.item.lineno, text=c.item.text, expression=c.item.source, ok=c.ok, ratio=c.ratio,
                                 error=c.error) for c in self.checks],
                    errors=[dict(line=e.item.lineno, error=e.error) for e in self.errors], **self.meta)


def to_quantity(v):
    """A value given from outside: a Quantity, a number (SI) or a text such as '355[MPa]' or '355 MPa'."""
    if isinstance(v, Quantity):
        return v
    if isinstance(v, (int, float)):
        return Quantity(v)
    s = str(v).strip()
    m = re.match(r"^([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?)\s*\[?([^\]]*)\]?$", s)
    if not m:
        raise SheetError(f"cannot read the value {v!r}")
    return Quantity.of(float(m.group(1)), m.group(2).strip()) if m.group(2).strip() else Quantity(float(m.group(1)))


class Evaluator:
    def __init__(self, functions=None):
        self.functions = dict(FUNCTIONS)
        self.functions.update(functions or {})
        self.values = {}
        self.note = ""

    def eval(self, node):
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool):
                return node.value
            if isinstance(node.value, (int, float)):
                return Quantity(node.value)
            return node.value
        if isinstance(node, ast.Name):
            if node.id in self.values:
                return self.values[node.id]
            if node.id in CONSTANTS:
                return CONSTANTS[node.id]
            raise SheetError(f"{node.id} is not defined")
        if isinstance(node, ast.BinOp):
            a, b = self.eval(node.left), self.eval(node.right)
            op = type(node.op)
            if op is ast.Add:
                return a + b
            if op is ast.Sub:
                return a - b
            if op is ast.Mult:
                return a * b
            if op is ast.Div:
                return a / b
            if op is ast.Pow:
                return a ** b
            raise SheetError(f"operator {op.__name__} is not supported")
        if isinstance(node, ast.UnaryOp):
            v = self.eval(node.operand)
            if isinstance(node.op, ast.USub):
                return -v
            if isinstance(node.op, ast.UAdd):
                return v
            if isinstance(node.op, ast.Not):
                return not v
            raise SheetError("operator not supported")
        if isinstance(node, ast.BoolOp):
            vals = [self.eval(v) for v in node.values]
            return all(vals) if isinstance(node.op, ast.And) else any(vals)
        if isinstance(node, ast.Compare):
            left = self.eval(node.left)
            for op, right in zip(node.ops, node.comparators):
                r = self.eval(right)
                ok = {ast.Lt: lambda a, b: a < b, ast.LtE: lambda a, b: a <= b, ast.Gt: lambda a, b: a > b,
                      ast.GtE: lambda a, b: a >= b, ast.Eq: lambda a, b: a == b, ast.NotEq: lambda a, b: a != b}[type(op)](left, r)
                if not ok:
                    return False
                left = r
            return True
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            name = node.func.id
            if name == "__q":
                return Quantity.of(node.args[0].value, node.args[1].value)
            if name == "__if":
                c = self.eval(node.args[0])
                return self.eval(node.args[1]) if c else self.eval(node.args[2])
            if name not in self.functions:
                raise SheetError(f"function {name} is not known")
            args = [self.eval(a) for a in node.args]
            kw = {k.arg: self.eval(k.value) for k in node.keywords}
            out = self.functions[name](*args, **kw)
            if isinstance(out, tuple):          # (value, note): a model function says where the value came from
                out, self.note = out
            return out
        raise SheetError(f"{ast.unparse(node)} cannot be evaluated")


MODEL_FUNCTIONS = ("fem", "section", "material", "length")


def is_model_call(tree):
    return isinstance(tree, ast.Call) and isinstance(tree.func, ast.Name) and tree.func.id in MODEL_FUNCTIONS


def evaluate(sheet: Sheet, given=None, functions=None, label="") -> Result:
    """Evaluates the sheet from top to bottom. `given` overrides definitions by name (values from outside);
    `functions` adds the model functions, each returning a Quantity and optionally setting a note."""
    given = {k: to_quantity(v) for k, v in (given or {}).items()}
    ev = Evaluator(functions)
    lines = []
    for it in sheet.items:
        if it.kind not in ("define", "check"):
            lines.append(Line(it))
            continue
        ln = Line(it)
        try:
            if it.kind == "define":
                if it.name in given:
                    v, ln.given, ln.note = given[it.name], True, "opgegeven"
                    if not isinstance(v, Quantity):
                        v = Quantity(v)
                else:
                    ev.note = ""
                    v = ev.eval(it.tree)
                    if is_model_call(it.tree):
                        ln.model, ln.note = True, ev.note
                if isinstance(v, Quantity) and it.unit:
                    v.in_unit(it.unit)              # raises when the unit does not fit
                    v = Quantity(v.value, v.dim, it.unit)
                ev.values[it.name] = v
                ln.value = v
            else:
                ln.value = ln.ok = bool(ev.eval(it.tree))
                t = it.tree
                if isinstance(t, ast.Compare) and len(t.ops) == 1 and isinstance(t.ops[0], (ast.Lt, ast.LtE, ast.Gt, ast.GtE)):
                    a, b = ev.eval(t.left), ev.eval(t.comparators[0])
                    ln.sides = (a, b)
                    if isinstance(a, Quantity) and isinstance(b, Quantity) and a.dim == b.dim:
                        num, den = (a, b) if isinstance(t.ops[0], (ast.Lt, ast.LtE)) else (b, a)
                        if den.value > 0 and num.value >= 0:
                            ln.ratio = num.value / den.value
        except (SheetError, UnitError, ZeroDivisionError, TypeError, ValueError, KeyError) as e:
            ln.error = str(e) or type(e).__name__
            if it.kind == "check":
                ln.ok = False
        lines.append(ln)
    return Result(sheet, lines, dict(ev.values), label)
