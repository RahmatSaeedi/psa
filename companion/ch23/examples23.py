"""Chapter 23: numbers of the examples and exercises.

    python companion/ch23/examples23.py
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch23 import backup23 as B  # noqa: E402

Y = B.YEAR


def pair(up, down, beta):
    """U of one line and the hours per year of both: separate, common."""
    u = 1 - B.availability(up, down)
    return u, ((1 - beta) * u)**2 * Y, beta * u * Y


def main():
    out = []
    say = out.append
    u, two, one = pair(1200, 36, 0.08)
    say(f"example 1: U {u:.4f}; separate {two:.1f}, common {one:.1f}, sum {two + one:.1f}; U^2 {u * u * Y:.1f} h")
    say(f"example 2: A(2 of 3) {B.at_least(2, 3, .95):.5f}, short {(1 - B.at_least(2, 3, .95)) * Y:.1f} h,"
        f" 3U^2 {3 * .0025 * Y:.1f}; common .1: {(1 - B.at_least(2, 3, .955)) * Y:.1f} + {.005 * Y:.1f};"
        f" one of two instead: {.045**2 * Y:.1f} + {.005 * Y:.1f}")
    c = [("short", 1.5, 10.0), ("long", 0.2, 60.0)]
    n = B.longer(27, c)
    say(f"example 3: N(27 h) {n:.3f}; terms {1.5 * math.exp(-2.7):.3f} {.2 * math.exp(-.45):.3f}; x 0.1 {n / 10:.4f}"
        f" = {10 / n:.0f} yr; gas {12 * 27} Nm3 = {12 * 27 / B.cylinder():.1f} cylinders")
    say(f"exercise 2: 1 - 50/1000 = {1 - 50 / 1000}; 1000/1050 = {1000 / 1050:.4f}")
    x = B.DOWN / B.UP
    say(f"exercise 3: x {x}; P2 one crew {2 * x * x / (1 + 2 * x + 2 * x * x):.6f}, {2 * x * x / (1 + 2 * x + 2 * x * x) * Y:.1f} h")
    f, h = B.line_hours()
    down = (h - 1.5 * 72 + 1.5 * 24) / f
    u, two, one = pair(B.UP, down, B.BETA)
    plan, power = 2 * B.PLANNED * u, B.hours(B.stops()[-1:])
    say(f"exercise 4: repair {down:.1f} h, U1 {u:.4f}; {two:.1f} + {plan:.1f} + {one:.1f} + {power:.1f}"
        f" = {two + plan + one + power:.1f} h")
    for name, (p, m) in (("good", B.GOOD), ("poor", B.POOR)):
        say(f"exercise 5 {name}: starts {1 - p:.4f}, runs 10 h {math.exp(-10 / m):.4f}, both {(1 - p) * math.exp(-10 / m):.3f}")
    a = .9651
    say(f"exercise 6: 2 of 3 with A .9651: {B.at_least(2, 3, a):.4f}; A = .4: {B.at_least(2, 3, .4):.3f}")
    lo, hi = 0.0, 0.1
    for _ in range(60):
        b = (lo + hi) / 2
        _, two, one = pair(B.UP, B.DOWN, b)
        lo, hi = (b, hi) if two + one + 2 * B.PLANNED * x / (1 + x) + power < 20 else (lo, b)
    say(f"exercise 7: beta for 20 h: {lo:.4f}")
    mean = B.P.reserve()["average"]
    unit = B.cylinder()
    say(f"exercise 8: {24 * mean:.0f} Nm3/day = {24 * mean / unit:.0f} cylinders a day; 22 days"
        f" {22 * 24 * mean:.0f} Nm3 = {22 * 24 * mean / unit:.0f}")
    write_output(__file__, "examples23", [y for s in out for y in ([s] if len(s) <= 78 else B.wrap(s))])


if __name__ == "__main__":
    main()
