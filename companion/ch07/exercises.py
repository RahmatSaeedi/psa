"""Chapter 7: numbers of the worked examples and of the exercises.

    python companion/ch07/exercises.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
from balances import MOLAR_VOLUME, R, filled_temperature  # noqa: E402
from bed import B, EPS, QM, RHO, loading, slope, solve_cell  # noqa: E402
from bookdata import write_output  # noqa: E402
from front import arrival, spread_front  # noqa: E402


def purge_volumes(r, left):
    """Tank volumes of gas (at the low pressure) for the real number of cycles."""
    cycles = math.log(1 / left) / math.log(r)
    return cycles, (r - 1) * cycles, math.ceil(cycles - 1e-9), (r - 1) * math.ceil(cycles - 1e-9)


def main() -> None:
    lines = ["purge to 1 %: continuous 4.605 volumes", "  r   cycles  volumes  whole cycles  volumes"]
    for r in (1.1, 2, 3, 5):
        a, b, c, d = purge_volumes(r, 0.01)
        lines.append(f"{r:4.1f} {a:7.2f} {b:8.2f} {c:9d} {d:11.2f}")
    s, kdt = 2.0, 5.0
    a = RHO * kdt / (1 + kdt)
    lines.append(f"Newton: q* = {QM} x {B:.5f} c/(1 + {B:.5f} c); a = {a:.0f}")
    c = 0.0
    for k in range(4):
        g = EPS * c - s * (20 - c) + a * loading(c)
        dg = EPS + s + a * slope(c)
        lines.append(f"  pass {k}: c = {c:.4f}, q* = {loading(c):.5f}, g = {g:.4f}, g' = {dg:.3f}")
        c -= g / dg
    c, q = solve_cell(20, 0, 0, s, kdt)
    lines.append(f"  answer c = {c:.4f}, q = {q:.5f}; check: held {EPS * c + RHO * q:.3f} = in - out {s * (20 - c):.3f}")
    v, L, D = 0.2, 1.5, 0.8 * 2e-5 + 0.5 * 0.2 * 0.0005
    lines += [f"cells: D_ax = {D:.2e}; D_num = D_ax: {v * L / 2 / D:.0f} cells; one tenth: {v * L / 0.2 / D:.0f}",
              f"  largest explicit step with the first grid: {2 * D / v / v * 1000:.1f} ms;"
              f" 1 % at {arrival(lambda t: spread_front(L, t, v, D), .01, L / v):.2f} s of {L / v:.1f} s"]
    write_output(__file__, "m_examples", lines)

    n = 0.10e5 * 5 / (R * 293.15)
    cf = 10.29                                         # as printed in the exercise
    q = loading(cf)
    x = [[0.0] * 4]
    for _ in range(3):
        o = x[-1]
        x.append([o[i] + .5 * ((o[i - 1] if i else 1.0) - o[i]) for i in range(4)])
    write_output(__file__, "x_exercises", [
        f"1: {n:.2f} mol, {n / 24:.3f} mol/h, {n / 24 * MOLAR_VOLUME * 1000:.1f} NL/h",
        f"2: {(3 * 93 + 99.5) / 4:.3f} %",
        f"3: {filled_temperature(6e5, 2e5) - 273.15:.1f} C; pressure at 25 C {6 * 298.15 / filled_temperature(6e5, 2e5):.2f}",
        f"4: {30 * math.log(15 / 10):.2f} min; to 80.5 %: {30 * math.log(15 / .5):.0f} min",
        *[f"6: step {k}: " + " ".join(f"{y:.3f}" for y in r) for k, r in enumerate(x)],
        f"7: N = {0.15 * 2 / (2 * 2e-4):.0f}",
        f"8: c = {cf:.2f}, q* = {q:.4f}, t = {(EPS * cf + RHO * q) / (0.04 * cf):.0f} s",
    ])


if __name__ == "__main__":
    main()
