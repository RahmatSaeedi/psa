"""Chapter 9, lesson b: the Langmuir isotherm, its two constants from two published
numbers, and the working capacity between two pressures.

    python companion/ch09/langmuir.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402


# [start: langmuir]
def loading(p, qmax, b):
    """Equilibrium loading (mmol/g) at partial pressure p (atm)."""
    return qmax * b * p / (1 + b * p)


def working(high, low, qmax, b):
    """Loading given up when the partial pressure falls from high to low."""
    return loading(high, qmax, b) - loading(low, qmax, b)


def constants(at_one, delta):
    """qmax and b from loading at 1 atm and working capacity 0.2-1.2 atm."""
    r = delta / at_one
    A, B, C = 0.24 * r, 1.4 * r - 1, r - 1
    b = (-B + math.sqrt(B * B - 4 * A * C)) / (2 * A)
    return at_one * (1 + b) / b, b
# [end: langmuir]


def main() -> None:
    n1, d1 = constant("zeolite_n2_loading_1atm"), constant("zeolite_n2_working_02_12atm")
    hi, lo = constant("cycle_n2_pressure_high"), constant("cycle_n2_pressure_low")
    qm, b = constants(n1, d1)
    r = d1 / n1
    # each source number is rounded to 0.01: the two worst corners
    corners = [constants(n1 + s * .005, d1 - s * .005) for s in (1, -1)]
    cases = [("first proposal", hi, lo), ("high pressure doubled", 2 * hi, lo),
             ("low pressure halved", hi, lo / 2)]
    base = working(hi, lo, qm, b)
    weak = 0.2
    write_output(__file__, "b_langmuir", [
        f"ratio r = {r:.4f}; {0.24 * r:.5f} b^2 + {1.4 * r - 1:.5f} b - {1 - r:.5f} = 0",
        f"b = {b:.4f} 1/atm, qmax = {qm:.4f} mmol/g; half full at {1 / b:.3f} atm",
        *[f"rounding of the source: b {y:.3f}, qmax {x:.3f}, q(5) {loading(5, x, y):.3f}" for x, y in corners],
        "p (atm)   q (mmol/g)   share of sites",
        *[f"{p:6.1f} {loading(p, qm, b):10.3f} {loading(p, 1, b):12.3f}" for p in (.2, .4, .8, 1, 1.2, 5, 10)],
        f"q(5)/q(1) = {loading(5, qm, b) / loading(1, qm, b):.3f}",
        *[f"{name:22s} {h:4.1f} to {l:.1f} atm: {working(h, l, qm, b):.3f} mmol/g"
          f"  ({100 * (working(h, l, qm, b) / base - 1):+.0f} %)" for name, h, l in cases],
        *["same three, rounding corner: " + ", ".join(f"{working(h, l, x, y):.3f}" for _, h, l in cases)
          for x, y in corners],
        f"low pressure 0.8 to 0.4 atm: +{loading(.8, qm, b) - loading(.4, qm, b):.3f};"
        f" high pressure 5 to 10 atm: +{loading(10, qm, b) - loading(5, qm, b):.3f}",
        f"weaker zeolite: b = {weak}, qmax = 2.6",
        f"  q(5) = {loading(5, 2.6, weak):.3f}, q(0.8) = {loading(.8, 2.6, weak):.3f},"
        f" working {working(5, .8, 2.6, weak):.3f}",
    ])


if __name__ == "__main__":
    main()
