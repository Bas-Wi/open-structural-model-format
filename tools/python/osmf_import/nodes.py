"""Nodes of an imported model: points closer than the merge tolerance share one."""
from __future__ import annotations

import itertools

import numpy as np

NEAR = 5  # a member end within this many merge tolerances of another Node is reported


class Grid:
    """Points in cubic cells, to find those within the cell size of a point."""

    def __init__(self, size):
        self.size, self.cells = size, {}

    def add(self, p, item):
        self.cells.setdefault(tuple(np.floor(p / self.size).astype(int)), []).append((p, item))

    def near(self, p):
        """(distance, item) of the points within the cell size, nearest first."""
        i, j, k = np.floor(p / self.size).astype(int)
        found = []
        for a, b, c in itertools.product((-1, 0, 1), repeat=3):
            for q, item in self.cells.get((i + a, j + b, k + c), ()):
                d = float(np.linalg.norm(q - p))
                if d <= self.size:
                    found.append((d, item))
        return sorted(found, key=lambda f: f[0])


class Nodes:
    """Makes the Nodes. `uid` turns name parts into a UUID."""

    def __init__(self, merge, uid):
        self.merge, self.uid = merge, uid
        self.items, self.points = [], []
        self._grid, self._keys = Grid(merge), {}

    def at(self, p) -> str:
        """The UUID of the nearest Node within the merge tolerance of p, or of a new Node at p."""
        p = np.asarray(p, float)
        near = self._grid.near(p)
        if near:
            return near[0][1]
        key = tuple(np.round(p / self.merge).astype(int))
        n = self._keys[key] = self._keys.get(key, 0) + 1
        # two Nodes just over the tolerance apart can round to the same key
        node = self.uid("node", key) if n == 1 else self.uid("node", key, n)
        self._grid.add(p, node)
        self.points.append(p)
        self.items.append({"id": node, "type": "Node", "number": len(self.items) + 1, "position": [round(float(v), 6) for v in p]})
        return node

    def loose_ends(self, elements) -> int:
        """The number of Nodes that only one element uses while a Node of another element is within NEAR times the merge
        tolerance: ends that probably should have met. `elements` gives the Node UUIDs of each element."""
        users: dict[str, set[int]] = {}
        for k, nodes in enumerate(elements):
            for n in nodes:
                users.setdefault(n, set()).add(k)
        grid = Grid(NEAR * self.merge)
        for p, item in zip(self.points, self.items):
            if item["id"] in users:
                grid.add(p, item["id"])
        return sum(
            1
            for p, item in zip(self.points, self.items)
            if len(users.get(item["id"], ())) == 1 and any(users[n] - users[item["id"]] for _, n in grid.near(p))
        )
