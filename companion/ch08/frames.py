"""Chapter 8, lesson b: the two frameworks as drawings, built from one cage.

    python companion/ch08/frames.py     # -> diagrams/data/ch08-frame-*.tex

A sodalite cage is a truncated octahedron: 24 corners at all orders of (0, +-1, +-2),
edge sqrt(2). LTA joins cages through squares, FAU through hexagons.
"""
from __future__ import annotations

import itertools
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import ROOT  # noqa: E402

EDGE = math.sqrt(2)
CAGE = sorted({p for a, b in itertools.product((1, -1), (2, -2)) for p in itertools.permutations((0, a, b))})


def dist(p, q):
    return math.dist(p, q)


def lta_centres(n=1):
    """Cage centres of LTA on a cube with n cells along each edge."""
    step = 4 + EDGE
    return [tuple(step * i for i in t) for t in itertools.product(range(n + 1), repeat=3)]


def fau_centres(n=1):
    """Cage centres of FAU: the diamond lattice."""
    a = 4 / math.sqrt(3) * (2 * math.sqrt(3) + EDGE)
    base = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
    base += [tuple(x + .25 for x in b) for b in base]
    return a, [tuple(a * (x + i) for x, i in zip(b, t)) for b in base
               for t in itertools.product(range(-n, n + 1), repeat=3)]


def atoms(centres):
    return [tuple(c + v for c, v in zip(centre, p)) for centre in centres for p in CAGE]


def bonds(pts):
    """Pairs of T atoms one cage edge apart: edges of cages and of the links between them."""
    return [(p, q) for p, q in itertools.combinations(pts, 2) if abs(dist(p, q) - EDGE) < 1e-6]


def lta_window():
    """Four cages round the 8-ring, centre of the ring, direction of view."""
    step = 4 + EDGE
    return [(i * step, j * step, 0.0) for i in (0, 1) for j in (0, 1)], (step / 2, step / 2, 0.0), (0, 0, 1)


def fau_window():
    """Six cages round one 12-ring of FAU."""
    a, centres = fau_centres()
    mid = tuple(a * x for x in (.625, .625, .625))      # half way between two large cavities
    return sorted(centres, key=lambda c: dist(c, mid))[:6], mid, (1, 1, 1)


def ring(pts, centre, n):
    return sorted(pts, key=lambda p: dist(p, centre))[:n]


def project(p, centre, view):
    """Drawing coordinates (x, y, height) in nm for a view along `view`, tilted slightly."""
    s = 0.3113 / EDGE
    w = [x / math.hypot(*view) for x in view]
    u = (1, -1, 0) if view == (1, 1, 1) else (1, 0, 0)
    u = [x / math.hypot(*u) for x in u]
    v = [w[1] * u[2] - w[2] * u[1], w[2] * u[0] - w[0] * u[2], w[0] * u[1] - w[1] * u[0]]
    d = [a - b for a, b in zip(p, centre)]
    x, y, z = (sum(a * b for a, b in zip(d, e)) * s for e in (u, v, w))
    return x + 0.10 * z, y + 0.06 * z, z


def draw(name, window, n, scale=25):
    cages, mid, view = window()
    pts = atoms(cages)
    out = []
    lines = [(project(p, mid, view), project(q, mid, view)) for p, q in bonds(pts)]
    for p, q in sorted(lines, key=lambda t: t[0][2] + t[1][2]):
        front = (p[2] + q[2]) / 2 > -0.12
        style = "cInkB, line width=0.8pt" if front else "cRule, line width=0.45pt"
        out.append(f"\\draw[{style}] ({p[0] * scale:.2f}mm,{p[1] * scale:.2f}mm)--({q[0] * scale:.2f}mm,{q[1] * scale:.2f}mm);")
    for p in ring(pts, mid, n):
        x, y, _ = project(p, mid, view)
        out.append(f"\\fill[c1] ({x * scale:.2f}mm,{y * scale:.2f}mm) circle (0.95mm);")
    path = os.path.join(ROOT, "diagrams", "data", name)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("% written by companion/ch08/frames.py\n" + "\n".join(out) + "\n")
    print(name, len(lines), "bonds")


if __name__ == "__main__":
    draw("ch08-frame-lta.tex", lta_window, 8)
    draw("ch08-frame-fau.tex", fau_window, 12)
