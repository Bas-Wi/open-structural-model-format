"""Shell and solid elements (filled in by shells.py and solids.py)."""
SHAPES = {}


def register(shape, cls):
    SHAPES[shape] = cls


def make(sys, row, k):
    return SHAPES[row["shape"]](sys, row, k)
