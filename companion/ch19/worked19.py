"""Chapter 19: numbers of the worked examples and exercises.

    python companion/ch19/worked19.py          # seconds
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch19.bead import (RHO_P, bead_force, broken, impact,  # noqa: E402
                       janssen, speed, terminal)
from ch19.choice import break_even, charges, life, useful_mass  # noqa: E402
from ch19.sorbents import index, loss  # noqa: E402


def main():
    rows = ["example 1: small clinic"]
    k = break_even(1.33, 0.268, kwh=0.12, c_na=6.0, volume=30000, mass=150, g=0.0)
    rows.append(f"  30000 Nm3/yr, 150 kg, 0.12 USD, 6 USD/kg: {k:.2f}")
    d = 2.5e-3
    v = speed(1.5, d)
    F = impact(v, d)
    rows += ["example 2: bead of 2.5 mm, 1.5 m",
             f"  final speed {terminal(d):.2f}, speed {v:.2f} m/s, mass"
             f" {RHO_P * math.pi * d**3 / 6 * 1e6:.2f} mg, K"
             f" {4 / 3 * 2e9 * math.sqrt(d / 2):.3e}, F {F:.2f} N",
             f"  mean 25 N, m 3: broken {100 * broken(F, 25, 3):.2f} %;"
             f" F0 {25 / math.gamma(4 / 3):.1f} N",
             f"  mean 12 N, m 3: broken {100 * broken(F, 12, 3):.1f} %"]
    w = (0.006 * 135 + 2.1) / 137.1
    dry, eq = useful_mass(137.1, w)
    rows += ["example 3: drum 2.1 kg heavier, 0.6 % water before",
             f"  water {100 * 2.1 / 135:.2f} % more, {100 * w:.2f} % now",
             f"  capacity as dry: before {useful_mass(135, 0.006)[1]:.1f} kg,"
             f" now {eq:.1f} kg:"
             f" loss {100 * (1 - eq / useful_mass(135, 0.006)[1]):.0f} %",
             f"  one of 7 drums, spread over the plant:"
             f" {100 * (1 - eq / useful_mass(135, 0.006)[1]) / 7:.1f} %"]
    P, Q = (0.60, 0.030), (0.75, 0.080)
    rows += ["exercise 1: " + "; ".join(
        f"loss {loss(*z):.3f} effective {index(*z):.3f}" for z in (P, Q)),
        f"  mass Q/P {index(*P) / index(*Q):.2f}, air"
        f" {(1 - loss(*P)) / (1 - loss(*Q)):.2f}",
        f"exercise 2: 0.05 USD, 5 yr: S {charges(5):.3f},"
        f" {break_even(1.33, 0.268, kwh=0.05, n_li=5):.2f}",
        f"exercise 3: loss at 1.6 mm {100 * 0.0439 * 2.56:.1f} %; at 15 s"
        f" {100 * 0.0439 * 2.56 * 33 / 15:.1f} %; d"
        f" {1.6 * math.sqrt(15 / 33):.2f} mm"]
    s0 = 631 * 9.81 * 2.5
    s1 = janssen(2.5, 1.0, 631 * 9.81)
    rows += [f"exercise 4: no wall {s0:.0f} Pa, wall {s1:.0f} Pa, bead"
             f" {bead_force(s0, 2e-3):.4f} and {bead_force(s1, 2e-3):.4f} N",
             f"exercise 5: {1 + 1.11 * 0.1 / 1.2:.3f}"]
    w = (12.40 - 12.15) / 12.40
    dry, eq = useful_mass(500, w)
    rows += [f"exercise 6: w {100 * w:.2f} %, dry {dry:.0f}, as dry"
             f" {eq:.0f} kg"]
    for s in (0.46, 1.63):
        r = 0.08 / s / 2
        rows.append(f"exercise 7: slope {s}: capacity lost {100 * 0.08 / s:.1f}"
                    f" %, {100 * r:.1f} % a year, life {life(1.2, s, r):.2f}")
    rows.append(f"exercise 8: beads {(1.96 * 0.3 / 0.05)**2:.1f}")
    write_output(__file__, "m_worked", rows)


if __name__ == "__main__":
    main()
