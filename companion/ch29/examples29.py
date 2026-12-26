"""Chapter 29: numbers of the worked examples and the exercises.

    python companion/ch29/examples29.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch29 import power_site as p  # noqa: E402


def main():
    o = []
    # example 1: generator for a 37 kW plant at 2200 m, 33 C, star-delta, I_s/I_n = 7.5
    pin = 37 / .94
    P, Q, S = p.load_sum([(pin, .84, 1), (5.0, .80, 1), (1.0, 1.0, 1)])
    i = p.line_current(pin / .84)
    ka, ke = p.alternator_factor(2200, 33), p.engine_factor(2200, 33)
    ss = 7.5 * pin / .84
    o += ["example 1", f"P1 {pin:.2f} Q1 {pin * math.tan(math.acos(.84)):.2f} Q2 {5 * .75:.2f}; P {P:.2f} Q {Q:.2f} S {S:.2f}; motor I {i:.1f} A",
          f"ka {ka:.3f} ke {ke:.3f}; alternator {S / ka:.1f}, engine {P / .8 / ke:.1f}; start {ss:.1f}, star {ss / 3:.1f}",
          f"limits: star {p.set_for_dip(ss / 3, .15, .20):.1f}, direct {p.set_for_dip(ss, .15, .20):.1f} kVA; dip on 100 kVA star {100 * p.dip(ss / 3, 100, .15):.1f} %",
          f"torque share {(1 - p.dip(ss / 3, 100, .15))**2 / 3:.3f} of direct"]
    # example 2: cable of a 30 kW motor, 58 A, 110 m, cos .85
    o += ["example 2"]
    for a in (25, 35):
        r = p.r_hot(p.R20[a], 70)
        d, e = p.drop(58, 110, r, .08, .85), p.drop(58 * 7, 110, r, .08, .30)
        o.append(f"{a} mm2: r {r:.3f}; running {d:.2f} V {d / 4:.2f} %; start {e:.1f} V {e / 4:.2f} %; loss {3 * 58**2 * r * .11:.0f} W; torque x {(1 - e / 400)**2:.3f}")
    # example 3: room of a 30 kW plant at 1500 m, 38 C
    pr = p.air_pressure(1500)
    q = 36.0
    f = p.air_flow(q, 15, pr, 38)
    o += ["example 3", f"p {pr / 1000:.2f} kPa, rho {p.density(pr, 38):.3f}; {f:.2f} m3/s, {f / 4:.2f} m2 at 4 m/s; at 5 C out {p.air_flow(q, 15, pr, 5):.2f} m3/s"]
    # exercises
    o += ["exercises", f"1: 22 kW, eta .92, cos .82: P {22 / .92:.2f}, S {22 / .92 / .82:.2f}, I {p.line_current(22 / .92 / .82):.1f} A, Q {22 / .92 * math.tan(math.acos(.82)):.2f}",
          f"2: 40 kW cos .75 + 20 kW cos 1: Q {40 * math.tan(math.acos(.75)):.2f}, S {p.load_sum([(40, .75, 1), (20, 1., 1)])[2]:.2f}; cos {60 / p.load_sum([(40, .75, 1), (20, 1., 1)])[2]:.3f};"
          f" to .95: {60 * (40 * math.tan(math.acos(.75)) / 60 - math.tan(math.acos(.95))):.1f} kvar",
          f"3: torque x at 0.85 U star {.85**2 / 3:.3f}; times 3 Tn {3 * .85**2 / 3:.3f}",
          f"4: J 3.0, 1500 rpm: E {.5 * 3 * (2 * math.pi * 25)**2 / 1000:.1f} kJ; t with mean 200 N m {3 * 2 * math.pi * 25 / 200:.2f} s",
          f"5: dip 300 kVA start on 200 kVA x .16: {100 * p.dip(300, 200, .16):.1f} %; set for 20 %: {p.set_for_dip(300, .16, .2):.0f}",
          f"6: loop: Z .35 ohm -> {230 / .35:.0f} A; 63 A x 10; PE part .20 -> {230 / .35 * .2:.0f} V",
          f"7: receiver 2 m3 7 -> 4.5 bar, 12 Nm3/h, 20 C: {2 * 2.5e5 / 101325 * 273.15 / 293.15:.2f} Nm3, {2 * 2.5e5 / 101325 * 273.15 / 293.15 / 12 * 60:.1f} min",
          f"8: LW 90: at 30 m {p.level_outdoor(90, 30):.1f}; r for 45: {math.sqrt(10 ** 4.5 / 2 / math.pi):.0f} m; two machines {p.add_levels([90, 90]):.1f}",
          f"9: Kabul winter -17 C against summer 35 C, same volume: x {308.15 / 256.15:.3f}; work per mole x {256.15 / 308.15:.3f}",
          f"10: 100 A cable 80 m, 50 mm2, cos .85: {p.drop(100, 80, p.r_hot(.387, 70), .08, .85):.2f} V, {p.drop(100, 80, p.r_hot(.387, 70), .08, .85) / 4:.2f} %"]
    write_output(__file__, "examples", [s for x in o for s in textwrap.wrap(x, 76, subsequent_indent="    ")])


if __name__ == "__main__":
    main()
