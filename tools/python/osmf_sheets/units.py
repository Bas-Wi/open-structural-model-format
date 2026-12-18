"""Quantities with units for verification sheets.

A Quantity holds its value in SI units and its dimension as exponents of length, mass, time and temperature. The
display unit is only a preference: it never changes the stored value (as `preferred_units` in OSMF, [U3]).
"""
from __future__ import annotations

import math
import re
from fractions import Fraction

DIM_NAMES = ("m", "kg", "s", "K")
ZERO = (Fraction(0),) * 4


def _d(L=0, M=0, T=0, K=0):
    return (Fraction(L), Fraction(M), Fraction(T), Fraction(K))


_FORCE = _d(1, 1, -2)
_BASE = {
    # length
    "m": (1.0, _d(1)), "mm": (1e-3, _d(1)), "cm": (1e-2, _d(1)), "dm": (0.1, _d(1)), "km": (1e3, _d(1)),
    # mass
    "kg": (1.0, _d(M=1)), "g": (1e-3, _d(M=1)), "t": (1e3, _d(M=1)),
    # time
    "s": (1.0, _d(T=1)), "min": (60.0, _d(T=1)), "h": (3600.0, _d(T=1)), "d": (86400.0, _d(T=1)),
    # temperature difference
    "K": (1.0, _d(K=1)),
    # force, stress, energy
    "N": (1.0, _FORCE), "kN": (1e3, _FORCE), "MN": (1e6, _FORCE),
    "Pa": (1.0, _d(-1, 1, -2)), "kPa": (1e3, _d(-1, 1, -2)), "MPa": (1e6, _d(-1, 1, -2)), "GPa": (1e9, _d(-1, 1, -2)),
    "Nm": (1.0, _d(2, 1, -2)), "kNm": (1e3, _d(2, 1, -2)), "MNm": (1e6, _d(2, 1, -2)),
    "J": (1.0, _d(2, 1, -2)), "kJ": (1e3, _d(2, 1, -2)),
    "Hz": (1.0, _d(T=-1)),
    # dimensionless
    "rad": (1.0, ZERO), "deg": (math.pi / 180, ZERO), "°": (math.pi / 180, ZERO), "%": (0.01, ZERO), "‰": (0.001, ZERO),
    "-": (1.0, ZERO),
}
_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")
_TO_SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


class UnitError(ValueError):
    pass


def parse_unit(text: str):
    """'kN/m^2', 'N/mm²', 'kN·m', 'N.m' -> (factor to SI, dimension). Every '/' starts the denominator."""
    s = text.strip()
    if s in ("", "-", "1"):
        return 1.0, ZERO
    tokens = re.findall(r"[A-Za-zµ°%‰]+|[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+|\^-?\d+(?:/\d+)?|[*·./()]|\S", s)
    factor, dim, sign, last = 1.0, list(ZERO), 1, None
    for t in tokens:
        if t in "*·." or t == "1":
            continue
        if t == "/":
            sign = -1
            continue
        if t in "()":
            raise UnitError(f"parentheses in a unit are not supported: {text!r}")
        if t[0] in "⁰¹²³⁴⁵⁶⁷⁸⁹⁻" or t.startswith("^"):
            if last is None:
                raise UnitError(f"exponent without a unit in {text!r}")
            p = Fraction(t.translate(_SUP).lstrip("^"))
            f, d = _BASE[last]
            # the unit was applied once already; add the rest of the power
            factor *= f ** (float(p - 1) * sign)
            dim = [a + b * (p - 1) * sign for a, b in zip(dim, d)]
            last = None
            continue
        if t not in _BASE:
            raise UnitError(f"unknown unit {t!r} in {text!r}")
        f, d = _BASE[t]
        factor *= f ** sign
        dim = [a + b * sign for a, b in zip(dim, d)]
        last = t
    return factor, tuple(dim)


def pretty_unit(text: str) -> str:
    """'mm^3' -> 'mm³', 'kN*m' -> 'kN·m'."""
    if not text:
        return ""
    s = re.sub(r"\^(-?\d+)", lambda m: m.group(1).translate(_TO_SUP), text)
    return s.replace("*", "·")


# display unit per dimension when a result has none of its own
PREFERRED = {}
for _u in ("mm", "mm^2", "mm^3", "mm^4", "mm^6", "kN", "kNm", "N/mm^2", "kN/m", "kg", "kg/m^3", "s", "Hz", "K", "1/K",
           "kNm/m", "kN/m^2"):
    PREFERRED.setdefault(parse_unit(_u)[1], _u)
PREFERRED[ZERO] = ""
# kN/m and N/mm have the same dimension; kN/m reads better for line loads, N/mm² for stresses
PREFERRED[parse_unit("kN/m")[1]] = "kN/m"


def si_unit(dim) -> str:
    num = [(n, p) for n, p in zip(DIM_NAMES, dim) if p > 0]
    den = [(n, -p) for n, p in zip(DIM_NAMES, dim) if p < 0]
    f = lambda n, p: n + ("" if p == 1 else "^" + str(p))
    s = "·".join(f(n, p) for n, p in num) or "1"
    if den:
        s += "/" + "·".join(f(n, p) for n, p in den)
    return s


class Quantity:
    """A value in SI units with its dimension and an optional display unit."""
    __slots__ = ("value", "dim", "unit")

    def __init__(self, value, dim=ZERO, unit=None):
        self.value = float(value)
        self.dim = tuple(dim)
        self.unit = unit

    @classmethod
    def of(cls, number, unit):
        f, d = parse_unit(unit)
        return cls(number * f, d, unit)

    # ------------------------------------------------------------- display
    @property
    def dimensionless(self):
        return all(p == 0 for p in self.dim)

    def display_unit(self):
        if self.unit is not None:
            f, d = parse_unit(self.unit)
            if d == self.dim:
                return self.unit
        return PREFERRED.get(self.dim, si_unit(self.dim))

    def in_unit(self, unit=None):
        """(number, unit) in the display unit or in `unit`."""
        u = self.display_unit() if unit is None else unit
        f, d = parse_unit(u) if u not in ("",) else (1.0, ZERO)
        if d != self.dim:
            raise UnitError(f"{u!r} is not a unit of {si_unit(self.dim)}")
        return self.value / f, u

    def __repr__(self):
        n, u = self.in_unit()
        return f"{n:g} {u}".strip()

    # ---------------------------------------------------------- arithmetic
    @staticmethod
    def _q(x):
        return x if isinstance(x, Quantity) else Quantity(x)

    def _same(self, o, op):
        if self.dim != o.dim:
            raise UnitError(f"units do not match in {op}: {si_unit(self.dim)} and {si_unit(o.dim)}")

    def __add__(self, o):
        o = self._q(o)
        self._same(o, "+")
        return Quantity(self.value + o.value, self.dim, self.unit or o.unit)

    def __radd__(self, o):
        return self._q(o) + self

    def __sub__(self, o):
        o = self._q(o)
        self._same(o, "−")
        return Quantity(self.value - o.value, self.dim, self.unit or o.unit)

    def __rsub__(self, o):
        return self._q(o) - self

    def __mul__(self, o):
        o = self._q(o)
        return Quantity(self.value * o.value, tuple(a + b for a, b in zip(self.dim, o.dim)))

    def __rmul__(self, o):
        return self._q(o) * self

    def __truediv__(self, o):
        o = self._q(o)
        return Quantity(self.value / o.value, tuple(a - b for a, b in zip(self.dim, o.dim)))

    def __rtruediv__(self, o):
        return self._q(o) / self

    def __pow__(self, o):
        o = self._q(o)
        if not o.dimensionless:
            raise UnitError("an exponent must be dimensionless")
        p = Fraction(o.value).limit_denominator(1000)
        if not self.dimensionless and abs(float(p) - o.value) > 1e-12:
            raise UnitError("a quantity with a unit can only be raised to a rational power")
        return Quantity(self.value ** o.value, tuple(a * p for a in self.dim))

    def __rpow__(self, o):
        return self._q(o) ** self

    def __neg__(self):
        return Quantity(-self.value, self.dim, self.unit)

    def __pos__(self):
        return self

    def __abs__(self):
        return Quantity(abs(self.value), self.dim, self.unit)

    def _cmp(self, o, op):
        o = self._q(o)
        self._same(o, op)
        return o.value

    def __lt__(self, o):
        return self.value < self._cmp(o, "<")

    def __le__(self, o):
        return self.value <= self._cmp(o, "≤")

    def __gt__(self, o):
        return self.value > self._cmp(o, ">")

    def __ge__(self, o):
        return self.value >= self._cmp(o, "≥")

    def __eq__(self, o):
        return self.value == self._cmp(o, "=")

    def __ne__(self, o):
        return self.value != self._cmp(o, "≠")

    __hash__ = None

    def __float__(self):
        if not self.dimensionless:
            raise UnitError(f"{self!r} is not dimensionless")
        return self.value


def sqrt(x):
    return Quantity._q(x) ** Quantity(0.5)


def _extreme(args, pick):
    qs = [Quantity._q(x) for x in args]
    for q in qs[1:]:
        qs[0]._same(q, pick.__name__)
    return pick(qs, key=lambda q: q.value)


def _dimless(name):
    def f(x):
        x = Quantity._q(x)
        if not x.dimensionless:
            raise UnitError(f"{name} needs a dimensionless argument (an angle in rad or deg)")
        return Quantity(getattr(math, name)(x.value))
    return f


FUNCTIONS = {
    "sqrt": sqrt,
    "abs": lambda x: abs(Quantity._q(x)),
    "min": lambda *a: _extreme(a, min),
    "max": lambda *a: _extreme(a, max),
    "sin": _dimless("sin"), "cos": _dimless("cos"), "tan": _dimless("tan"),
    "asin": lambda x: Quantity(math.asin(float(x)), ZERO, "deg"), "acos": lambda x: Quantity(math.acos(float(x)), ZERO, "deg"),
    "atan": lambda x: Quantity(math.atan(float(x)), ZERO, "deg"),
    "ln": _dimless("log"), "log10": _dimless("log10"), "exp": _dimless("exp"),
}
CONSTANTS = {"pi": Quantity(math.pi), "π": Quantity(math.pi)}
