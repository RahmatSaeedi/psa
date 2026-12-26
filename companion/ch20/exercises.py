"""Chapter 20: numbers of the worked examples, self-tests and exercises.

    python companion/ch20/exercises.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch20 import simultaneous as s  # noqa: E402

UNIT = 0.06 * 273.15 / 293.15


def examples():
    p = s.binomial(12, .3)
    m, v = s.moments(p)
    out = ["example 1: 12 beds, a = 0.3, 5 L/min",
           f"  mean {m:.2f}, s {math.sqrt(v):.3f}; "
           + ", ".join(f"P({j}) {p[j]:.4f}" for j in range(6, 13)),
           f"  P(X>6) {s.exceed(p, 6):.4f}, P(X>7) {s.exceed(p, 7):.4f}; level 1 % {s.level(p, .01)}"
           f" beds = {5 * s.level(p, .01)} L/min; normal {m + 2.326 * math.sqrt(v):.2f} beds"]
    lam, f, D, tau = 180, .55, 4, 3
    S = 12 * f / D
    m = lam / 365 * S * tau
    q = s.poisson(m, 30)
    out += [f"example 2: 180 per year, 3 d: yearly m {lam * tau / 365:.3f}; S {S:.2f}; m high {m:.3f}",
            "  " + ", ".join(f"P({j}) {q[j]:.4f}" for j in range(7)),
            f"  P(X>4) {s.exceed(q, 4):.4f}, P(X>5) {s.exceed(q, 5):.4f}; level 5 % {s.level(q, .05)};"
            f" x 2 L/min = {2 * s.level(q, .05)} L/min = {2 * s.level(q, .05) * UNIT:.3f} Nm3/h"]
    a, b = (8.2, .6), (9.4, .4)
    c = s.combine([a, b])
    out += [f"example 3: d = {1.2 / math.hypot(.6, .4):.2f}; mean {c[0]:.2f}, u {c[1]:.2f}"]
    return out


def exercises():
    out = [f"self-test a: mean {(10 * 300 + 14 * 100) / 24:.1f}, load factor"
           f" {(10 * 300 + 14 * 100) / 24 / 300:.2f}",
           f"self-test c: 56 beds, a = 1/4: level 1 % {s.level(s.binomial(56, .25), .01)}",
           f"self-test d: P(0), m = 0.623: {math.exp(-.623):.3f}"]
    p = s.binomial(20, .2)
    out += [f"ex 2: 20 beds, a = 0.2: P(0) {p[0]:.4f}, P(X>8) {s.exceed(p, 8):.4f}; s {math.sqrt(3.2):.3f}"]
    out += [f"ex 3: 2.5 per d x 6 d = 15; s {math.sqrt(15):.2f}; level 1% {s.level(s.poisson(15, 60), .01)};"
            f" normal {15 + 2.326 * math.sqrt(15):.1f}"]
    v2 = .8 * 36 + .2 * 1600
    out += [f"ex 4: mean {.8 * 6 + .2 * 40:.1f}, mean square {v2:.1f}; m = 10: {10 * 12.8:.0f}, s"
            f" {math.sqrt(10 * v2):.1f}; share of 40: {100 * .2 * 1600 / v2:.0f} %;"
            f" 5 % level {128 + 1.645 * math.sqrt(10 * v2):.0f} L/min"]
    one = 40 + 2.326 * 15
    four = 160 + 2.326 * 30
    out += [f"ex 5: one ward {one:.1f}, four wards {four:.1f}, factor {4 * one / four:.2f},"
            f" limit {one / 40:.2f}"]
    out += [f"ex 6: S = {12 * .4 / 3:.2f}, rest {12 * .6 / 9:.2f}; growth 1.03^8 = {1.03**8:.3f};"
            f" {12 * 1.6 * 1.03**8:.1f} Nm3/h"]
    out += [f"ex 7: u = {math.sqrt(2) * 3000 / 60:.0f} L/min; time for 5 L/min"
            f" {math.sqrt(2) * 3000 / 5 / 60:.1f} h"]
    g, gi = s.cylinder(40, 151, 6), s.cylinder(40, 151, 6, real=False)
    out += [f"ex 8: Z {s.oxygen_z(151):.4f} and {s.oxygen_z(6):.4f}; ideal gas {gi:.3f}, {310 * gi / 720:.2f} Nm3/h;"
            f" one cylinder {g:.3f} Nm3; 310 a month {310 * g:.0f} Nm3; {310 * g / 720:.2f} Nm3/h;"
            f" d = {(3.1 - 310 * g / 720) / math.hypot(.1, .15):.1f}"]
    out += [f"ex 9: 85 Nm3/h: 107 x 10 + 15 x 30 = 1520 L/min = {1520 * UNIT:.1f} Nm3/h"]
    return out


def main() -> None:
    write_output(__file__, "m_examples", s.fold(examples()))
    write_output(__file__, "x_exercises", s.fold(exercises()))


if __name__ == "__main__":
    main()
