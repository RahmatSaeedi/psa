"""Chapter 17, lessons c and d: how a run reaches its steady cycle.

    python companion/ch17/ch17_steady.py    (seconds; reads long_run.npz)
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import write_output                              # noqa: E402

STORE = os.path.join(HERE, "long_run.npz")
DATA = os.path.join(HERE, "..", "..", "diagrams", "data")
CELLS = 20
Z = (np.arange(CELLS) + 0.5) * 1.2 / CELLS
CYCLES = 345            # bed heat capacity / heat capacity of the product


def table(name, head, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])


def pairs(a):
    """Mean of two half cycles that follow each other: one per cycle."""
    n = len(a) // 2
    return 0.5 * (a[0:2 * n:2] + a[1:2 * n:2])


def error_from_change(change, factor):
    """Distance to the limit if every step multiplies it by `factor`."""
    return change * factor / (1 - factor)


def warm_front(T, T_end):
    """Mean over the bed of |T - T_end|: what is still "to come"."""
    return np.abs(T - T_end).mean(axis=1)


def main():
    f = np.load(STORE)
    row = {k: pairs(f[k + "_row"]) for k in ("cold", "hot", "stored")}
    # rows 0..19: the bed that has just been regenerated
    T = {k: pairs(f[k + "_T"].astype(float))[:, :CELLS] - 273.15
         for k in row}
    end = T["stored"][-1]
    n = len(row["cold"])
    cyc = np.arange(1, n + 1)
    keep = [i for i in range(n) if i < 30 or i % 5 == 4]
    table("ch17-approach", ("cycle", "cold", "hot", "Tc", "Th", "Rc", "Rh"),
          [(cyc[i], 100 * row["cold"][i, 0], 100 * row["hot"][i, 0],
            row["cold"][i, 2] - 273.15, row["hot"][i, 2] - 273.15,
            100 * row["cold"][i, 1], 100 * row["hot"][i, 1]) for i in keep])
    show = (10, 50, 150, 250, 350, 450)
    table("ch17-front", ("z", *[f"c{c}" for c in show], "end"),
          [(Z[j], *[T["cold"][c - 1, j] for c in show], end[j])
           for j in range(CELLS)])
    out = ["product flow fixed at 2.06 mol/(s m2), 20 cells per bed",
           "       purity %        recovery %     highest T C"
           "    to come, K",
           "cycle  cold   hot      cold   hot     cold   hot "
           "    cold    hot"]
    left = {k: warm_front(T[k], end) for k in T}
    for c in (1, 5, 10, 25, 50, 100, 150, 200, 250, 300, 350, 400, 450,
              500, 600, 700, 800):
        if c <= n:
            a, b = row["cold"][c - 1], row["hot"][c - 1]
            out.append(
                f"{c:4d}  {100 * a[0]:6.2f} {100 * b[0]:6.2f}   "
                f"{100 * a[1]:6.2f} {100 * b[1]:6.2f}   "
                f"{a[2] - 273.15:6.1f} {b[2] - 273.15:6.1f}   "
                f"{left['cold'][c - 1]:6.2f} {left['hot'][c - 1]:6.2f}")
    s = row["stored"]
    out.append(f"stored start: purity {100 * s[0, 0]:.3f} ->"
               f" {100 * s[-1, 0]:.3f} %, recovery {100 * s[0, 1]:.2f} ->"
               f" {100 * s[-1, 1]:.2f} %")
    out.append(f"  largest change of T in {len(s)} cycles"
               f" {np.abs(T['stored'][-1] - T['stored'][0]).max():.2f} K")
    out += ["", "the change per cycle and what is still missing (cold)",
            "cycle  purity change  purity missing   T change"
            "   T missing (largest)"]
    P, C = 100 * row["cold"][:, 0], T["cold"]
    for c in (15, 25, 50, 100, 150, 200, 300, 400, 450):
        i = c - 1
        out.append(f"{c:4d}     {P[i] - P[i - 1]:8.4f}     "
                   f"{100 * s[-1, 0] - P[i]:8.2f}         "
                   f"{np.abs(C[i] - C[i - 1]).max():6.3f}          "
                   f"{np.abs(end - C[i]).max():6.1f}")
    first = next(i for i in range(5, n) if abs(P[i] - P[i - 1]) < 0.01
                 and abs(P[i - 1] - P[i - 2]) < 0.01)
    out.append("purity changes by less than 0.01 points in two cycles first"
               f" at {first + 1}: {P[first]:.2f}")
    # the end of the approach is one factor again
    e = left["cold"]
    tail = [i for i in range(300, n) if 0.02 < e[i] < 0.5]
    if len(tail) > 10:
        slope = np.polyfit(tail, np.log(e[tail]), 1)[0]
        out.append(f"last part: factor {np.exp(slope):.4f} per cycle"
                   f" (cycles {tail[0] + 1} to {tail[-1] + 1})")
    # difference between the two beds: alternates from half to half
    raw = f["cold_T"].astype(float)
    alt = np.abs(raw[1:] - raw[:-1]).max(1) / 2
    out.append("half the change of T per half, K: " + ", ".join(
        f"{c}: {alt[2 * c - 2]:.3f}" for c in (200, 400, 700)
        if 2 * c - 2 < len(alt)))
    write_output(__file__, "c_steady", out)


if __name__ == "__main__":
    main()
