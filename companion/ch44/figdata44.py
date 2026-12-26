"""Chapter 44: writes the plot data of its figures to diagrams/data/ch44-*.csv.

    python companion/ch44/figdata44.py
"""
from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT                                     # noqa: E402
from ch44 import model44 as M, surrogate44 as SG              # noqa: E402

P = M.PLACE["herat"]["p_amb"]


def save(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch44-{name}.csv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.5g}" for v in r] for r in rows])


def densities():
    c = M.PLACE["herat"]
    lo, mode, hi = c["cold"], c["mean"], c["hot"]
    save("temperature", ["t", "f"], [(lo, 0), (mode, 200 / (hi - lo)), (hi, 0)])
    t = np.geomspace(4, 240, 80)
    save("wait", ["t", "f"], zip(t, 100 / (t * math.log(60))))


def surrogate():
    for kind in ("fit", "test"):
        rows = [r for r in SG.table() if SG.good(r, kind)]
        x = {n: np.array([r[n] for r in rows]) for n in SG.NAMES}
        save(f"surrogate-{kind}", ["sim", "sur"],
             zip([r["product"] for r in rows], SG.predict("product", x)))


def tangent():
    """Capacity against f_O at the mean of the others, with its tangent."""
    x0 = {k: v[0] for k, v in M.moments().items()}
    f = np.linspace(1, 2.4, 57)
    y = M.capacity({**{k: np.full(57, v) for k, v in x0.items()}, "f_o": f}, P)
    y0, parts, _ = M.propagate("capacity", ("f_o",))
    slope = parts["f_o"] / M.moments()["f_o"][1]
    save("tangent", ["f", "y", "line"], zip(f, y, y0 + slope * (f - x0["f_o"])))


def histogram():
    x = M.sample()
    edges = np.arange(4, 66, 1.0)
    mid = (edges[1:] + edges[:-1]) / 2
    h = [100 * np.histogram(v, edges)[0] / M.N for v in (M.capacity(x, P), x["demand"])]
    save("histogram", ["v", "capacity", "demand"], zip(mid, *h))


def cloud():
    x = M.sample(200_000)
    y = M.output("margin", x)
    for key, name in (("f_o", "cloud-fo"), ("a", "cloud-a")):
        save(name, ["x", "y"], zip(x[key][:350], y[:350]))
        lo, hi = x[key].min(), x[key].max()
        slot = np.minimum(((x[key] - lo) / (hi - lo) * 14).astype(int), 13)
        save(name + "-mean", ["x", "y"], [(lo + (b + 0.5) * (hi - lo) / 14, y[slot == b].mean())
                                          for b in range(14)])


def diameter():
    x = M.sample(200_000)
    cap, dem = M.capacity(x, P), x["demand"]
    now = np.log(cap / dem)
    after = M.after_measurement(x)
    d = np.linspace(0.45, 1.0, 45)
    save("diameter", ["d", "now", "both"],
         [(v, 100 * np.mean(now + 2 * math.log(v / 0.5) >= 0),
           100 * np.mean(after + 2 * math.log(v / 0.5) >= 0)) for v in d])


LABEL = [("f_o", "عامل $b$ اکسیژن و آرگون $f_O$"), ("m", "ضریب تصحیح مدل $m$"),
         ("f_k", "سرعت پخش $f_k$"), ("a", "کسر باقی‌مانده $q_{\\max}$، $a$"),
         ("t_out", "دمای هوا $T_a$"), ("p_gauge", "فشار خوراک $P_g$"),
         ("eta", "بازده کمپرسور $\\eta$"), ("e_aux", "بار کمکی"),
         ("t_wait", "انتظار تعمیر $t_{\\mathrm{wait}}$"), ("lam", "تعداد خرابی $\\lambda$"),
         ("t_fix", "زمان تعمیر $t_f$"), ("t_grid", "مدت قطع برق $t_g$"),
         ("p_d", "کار نکردن مولد $p_d$")]


def three():
    """Bars drawn by the program: one row per input, one column per output."""
    out = []
    cols = [("capacity", "ظرفیت", "c1", 0), ("energy", "انرژی ویژه", "c2", 38),
            ("down", "زمان بدون محصول", "c3", 76)]
    for name, title, colour, x0 in cols:
        _, T, _ = M.indices(name)
        out.append(rf"\node[anchor=south] at ({x0 + 14}mm,4mm) {{{title}}};")
        out.append(rf"\draw[cInkB, line width=0.5pt] ({x0}mm,3mm)--({x0}mm,-81mm);")
        for r, (key, _) in enumerate(LABEL):
            y = -6.3 * r
            if key not in T:
                out.append(rf"\node[note] at ({x0 + 3}mm,{y:.1f}mm) {{--}};")
                continue
            v = max(T[key], 0)
            out.append(rf"\fill[{colour}!65] ({x0}mm,{y - 2:.1f}mm) rectangle ({x0 + 26 * v:.2f}mm,{y + 2:.1f}mm);")
            out.append(rf"\node[note, anchor=west] at ({x0 + 26 * v:.2f}mm,{y:.1f}mm) {{${v:.2f}$}};")
    for r, (_, word) in enumerate(LABEL):
        out.append(rf"\node[anchor=east] at (-3mm,{-6.3 * r:.1f}mm) {{{word}}};")
    text("three", out)


def marks():
    y0, parts, _ = M.propagate("capacity", ("f_o",))
    d = parts["f_o"]
    m, u = M.moments()["f_o"]
    text("marks", [rf"\def\FA{{{m - u:.3f}}}\def\FB{{{m + u:.3f}}}\def\FM{{{m:.3f}}}\def\SHEET{{{M.SHEET:.1f}}}",
                   rf"\def\YA{{{y0 - d:.3f}}}\def\YB{{{y0 + d:.3f}}}\def\YM{{{y0:.3f}}}",
                   rf"\def\YP{{{100 * M.enough(M.sample()):.2f}}}"])


def text(name, lines):
    path = os.path.join(ROOT, "diagrams", "data", f"ch44-{name}.tex")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


def main():
    three()
    marks()
    densities()
    surrogate()
    tangent()
    histogram()
    cloud()
    diameter()


if __name__ == "__main__":
    main()
