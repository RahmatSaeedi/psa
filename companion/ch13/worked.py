"""Chapter 13: numbers of the worked examples and of the answers to the exercises.

    python companion/ch13/worked.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402
from ch13 import heat as h, water as w  # noqa: E402

G = 36.5                                          # mol/(m2 s), cooling gas of example 1


def main():
    c_a, rho_a = constant("alumina_heat_capacity"), constant("alumina_bulk_density")
    rows = [f"example 1: {1.2 * h.RHO_B * h.C_S / (G * h.CG):.0f} s; bed {h.RHO_B * h.C_S:.0f} J/(m3 K)"]
    n1, n2 = h.back_flow_ratio(0.398, 0.90), h.back_flow_ratio(0.60, 0.90)
    fall = (64 - 18) / 1.8
    rows.append(f"example 2: fall {fall:.2f} K, nB/nP {n1:.2f}, difference {fall / n1:.2f} K; recovery 0.60: {n2:.2f},"
                f" fall {n2 * fall / n1:.1f} K")
    th = w.theta(w.Q_A, 293.15 - 8, 293.15)
    ell = w.decay_length(60, 0.20, 40, 40, 0.30, th)
    y = 1e3 * w.p_sat(10) / 6.0e5
    rows.append(f"example 3: y {1e6 * y:.0f} ppm, theta {th:.3f}, theta V {0.3 * th:.3f}, decay {100 * ell:.2f} cm,"
                f" ln {math.log(y / 1e-6):.2f}, layer {100 * ell * math.log(y / 1e-6):.1f} cm")
    rows.append(f"exercise 1: {(23.6 * 0.55 + 14.1 * 0.03) / 1.172:.1f} K")
    feed, bare = read("ch13", "bed_feed_per_cycle"), read("ch13", "bed_bare_feed")
    v = feed * h.CG / (rho_a * c_a)
    rows.append(f"exercise 2: feed {feed:.0f} mol/m2; {100 * v:.1f} cm per cycle, {0.15 / v:.1f} cycles for 15 cm")
    rows += [f"exercise 4: recovery {x}: nB/nP {h.back_flow_ratio(x, 0.93):.2f}, fall {4 * h.back_flow_ratio(x, 0.93):.1f} K"
             for x in (0.35, 0.55)]
    k = h.wall_decay(6, 1.5, 60, 100)
    rows.append(f"exercise 5: D 1.5 m, decay {1 / k:.2f} m; D for 1 m: {4 * 6 * 60 / (100 * h.CG):.2f} m")
    y20 = 1e3 * w.p_sat(20) / w.P_HIGH
    q20 = w.zeolite(w.p_sat(20), 298.15)
    days = w.life(1.2, bare, w.RHO_Z, q20, y20) / 1440
    rows.append(f"exercise 6: p {w.p_sat(20):.3f} kPa, y {y20:.2e}, 5A {q20:.1f} mol/kg, {days:.1f} days for 1.2 m,"
                f" {days / 4:.2f} for a quarter")
    ratio = 1 / 0.75 / 4
    x = h.R / w.Q_A * math.log(1 / ratio)
    kabul = read("design", "site_kabul_pressure_measured")                     # kPa
    rows.append(f"exercise 7: V ratio {ratio:.3f}, limit {298.15 - 1 / (1 / 298.15 + x):.1f} K;"
                f" at {kabul:.0f} kPa and 4 x 101.325 kPa: {ratio * kabul / 101.325:.3f}, limit"
                f" {298.15 - 1 / (1 / 298.15 + h.R / w.Q_A * math.log(101.325 / kabul / ratio)):.1f} K")
    a = read("ch13", "guard_decay_length")
    b = a * 50 / 200
    rows.append(f"exercise 8: {100 * a:.2f} and {100 * b:.2f} cm; 6 cm hold e^-{6 / a / 100:.1f} and e^-{6 / b / 100:.1f}")
    write_output(__file__, "m_worked", [t for r in rows for t in textwrap.wrap(
        r, 78, subsequent_indent="    ", break_on_hyphens=False)])


if __name__ == "__main__":
    main()
