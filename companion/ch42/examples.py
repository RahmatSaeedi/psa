"""Chapter 42: numbers of the worked examples, exercises and key derivations.

    python companion/ch42/examples.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output                              # noqa: E402
from ch42 import diagnosis as d                                # noqa: E402
from ch42.match_faults import table                            # noqa: E402
from ch42.signatures import load                               # noqa: E402

NM = 3600 / d.MOL                                              # mol/s -> Nm3/h
RT = d.R * 298.15


def leak_from_drop(bed, V, P1, P2, seconds, flow_at):
    """Leak (mol/s) at pressure flow_at from a pressure change of a closed bed."""
    mean = (P1 + P2) / 2
    dn = V * bed.eps * (1 + bed.ratio(mean)) / RT * (P1 - P2)
    return dn / seconds / mean * flow_at, dn / seconds


def main():
    bed = d.ClosedBed()
    out = []
    n, _ = leak_from_drop(bed, 0.8, 4e5, 3.9e5, 60, 6e5)
    air = 243.3 * 0.8 / 0.23562
    out += ["example 1: bed 0.8 m3, 4.00 to 3.90 bar in 60 s",
            f"  ratio {bed.ratio(3.95e5):.3f}; C {n / 6e5:.3e}; {n:.4f} mol/s ="
            f" {n * NM:.1f} Nm3/h at 6 bar",
            f"  air {air:.0f} Nm3/h; lambda {n * NM * 33 / 86 / air:.4f};"
            f" per K {bed.per_kelvin(3.95e5) / 1e5:.4f} bar"]
    r = (-6.0, -5.0, 0.5, -9.0)
    out += ["example 2: purity, load, bed difference, swing"]
    for name, s in (("dead", (-8.2, -4.2, 0.2, -10.0)),
                    ("purge", (-10.5, -6.0, 0.0, -0.3))):
        a, c, bad = d.match(r, s)
        out.append(f"  {name}: size {a:.3f}, cosine {c:.3f}, misfit {bad:.1f}")
    tmin, tleak = 400 / (6.0 - 0.8), 400 / (6.0 - 0.8 - 0.05 * (0.8 + 400 / 90))
    out += [f"example 3: shortest cycle {tmin:.1f} s, with leak {tleak:.1f} s,"
            f" available {(92.4 - 0.4 - 90) / 0.3:.1f} h"]
    n, now = leak_from_drop(bed, 0.3, 3.15e5, 3.0e5, 120, 3.075e5)
    out += ["exercises",
            f"  1: z {(92.6 - 93.5) / math.hypot(0.4, 0.2):.2f}",
            f"  2: h {94 - 31.5 * 0.03:.2f}, r {92.9 - 94 + 31.5 * 0.03:.2f},"
            f" u {math.hypot(0.3, 0.315):.2f}",
            f"  3: air shares {d.leak_share(94, 90):.3f} {d.leak_share(94, 92):.3f}",
            f"  4: load {1.027 / 1.06 * 100:.1f}; spare 20 %:"
            f" {100 / 1.2:.1f} to {102.7 / 1.2:.1f}",
            f"  6: ratio {bed.ratio(3.075e5):.2f}, {now:.4f} mol/s ="
            f" {now * NM:.1f} Nm3/h; per K {bed.per_kelvin(3.075e5) / 1e5:.3f} bar,"
            f" {0.15e5 / bed.per_kelvin(3.075e5):.1f} K"]
    y = d.saturation_pressure(20.0) / 6e5
    v = d.dead_speed(7.68, y, 12.9 * 0.018015, 631.35, 0.5)
    out.append(f"  7: y_w {y:.2e}, {v * 3.6e6:.1f} mm/h, 0.12 m in"
               f" {0.12 / v / 3600:.0f} h")
    exact = (0.63 / 0.61) ** 2 * (0.39 / 0.37) ** 3
    out.append(f"  8: exact {exact:.3f}, power"
               f" {(0.37 / 0.39) ** d.void_powers(0.39)[0]:.3f}")
    b = d.nitrogen_b(298.15)
    out.append(f"  9: {d.slope_ratio(b, .7808 * 1.2e5, .8 * 0.3e5):.2f}")
    out.append(f"  10: {(91 - 0.6 - 90) / 0.4:.1f} h; tank"
               f" {RT * 0.3927 * 900 / 1.3e5:.1f} m3")
    today, rows = table(load())
    a, b = rows["waste valve, bed 1"][0], rows["dead zeolite"][0]
    size = sum(v * v for v in a)
    cos = d.match(a, b)[1]
    out += ["derivations", f"  sum of s^2 {size:.1f}, u of size {size ** -0.5:.3f}",
            f"  cosine of leak and dead zeolite {cos:.3f},",
            f"  expected difference of misfit {size * (1 - cos * cos):.0f} for size 1"]
    write_output(__file__, "examples", out)


if __name__ == "__main__":
    main()
