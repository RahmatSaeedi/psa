"""Chapter 17: the numbers of the examples, exercises and hand checks.

    python companion/ch17/ch17_examples.py
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import j0, j1

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import write_output                              # noqa: E402
from ch17_sensitivity import SWEEP, U, combine, purity_curve   # noqa: E402
from ch17_sensitivity import relative                          # noqa: E402
from sun_cases import Y as MEASURED_Y                          # noqa: E402
from ch17_validation import richardson                         # noqa: E402

RT = 8.314 * 298.15
Y_O = 0.2095


RHO_C = 631.35 * 1172.0                 # J/(m3 K), bed of the base case
CONDUCT = 0.3                          # W/(m K), psa_bed_conductivity


def wall_time(D, h):
    """rho c D / (4 U): gas film and the mean resistance of the bed."""
    return RHO_C * D / 4 * (1 / h + D / (8 * CONDUCT))


def wall_time_exact(D, h):
    """Slowest pattern of conduction in a cylinder with a film."""
    bi = h * D / 2 / CONDUCT
    x = brentq(lambda v: v * j1(v) - bi * j0(v), 1e-6, 2.4048)
    return (D / 2 / x)**2 * RHO_C / CONDUCT


def main():
    out = ["example 1: recovery 58.00, 58.60, 59.02 %"]
    mu = 0.42 / 0.60
    e = 0.42 * mu / (1 - mu)
    out.append(f"  factor {mu:.2f}, left {e:.2f}, limit {59.02 + e:.2f} %,"
               f" cycles {math.log(0.1 / e) / math.log(mu):.1f}")
    out.append(f"  cycle 5: change {0.42 * mu**5:.3f}, left"
               f" {e * mu**5:.2f}")
    made, fed = 0.93 * 120, Y_O * 780
    out.append(f"example 2: O2 {made:.1f} of {fed:.1f} Nm3/h, recovery"
               f" {made / fed:.3f}, air at 62 % {made / 0.62 / Y_O:.0f}")
    out.append(f"  waste {fed - made:.1f} of 660: {(fed - made) / 660:.3f}")
    q, y = purity_curve()
    flow = np.interp(-94.5, -y[3:], q[3:])
    runs = np.load(os.path.join(HERE, "sun_cases.npz"))
    mean = (runs["none|1.0"] - MEASURED_Y).mean()
    out.append(f"example 3: flow {flow:.2f}, {100 * (1 - flow / 2.06):.1f} %"
               f" less; highest purity {y.max():.2f}, needed {93 + mean:.1f}")
    f = (0.930 - 0.11) / (Y_O - 0.11)
    out.append(f"waste with 11 % O2: feed/product {f:.2f}, recovery"
               f" {0.930 / f / Y_O:.3f}")
    s = RT / 1.2 * 2.119
    out.append(f"exercise 1: {s:.0f} Pa/s, 13 s: {13 * s / 1e5:.2f} bar")
    n = 5e-5 * 4e5 * math.sqrt(1 - 0.5**2)
    out.append(f"exercise 2: {n:.1f}; choked {5e-5 * 4e5:.1f} mol/(s m2)")
    nd = 0.12 * 2.97e5 / RT
    out.append(f"exercise 3: {nd:.1f} mol/m2 of 661: {nd / 661:.3f}")
    r, end = richardson(1.765, 2.060, 2.119)
    out.append(f"exercise 4: 2^p {r:.1f}, limit {end:.3f}")
    three = {"qmax": 5, "bO": 5, "P_waste": 5}
    sens = {k: relative(k) for k in U}
    two = {"qmax": 5, "bO": 5}
    out.append(f"exercise 7: {combine(sens, three):.1f} %, without the low"
               f" pressure {combine(sens, two):.1f} %")
    out.append(f"O2 affinity known to 5 %: u ="
               f" {combine(sens, {**U, 'bO': 5}):.1f} %")
    a, b = np.interp([2.163, 1.957], q, y)
    out.append(f"exercise 8: {a:.2f} and {b:.2f}, together"
               f" {(1.05 * a + 0.95 * b) / 2:.2f} %")
    out.append(f"highest purity with all argon {Y_O / (Y_O + 0.0093):.3f}")
    m = [SWEEP[f"input|qmax|{x}"]["product"] for x in (0.9, 1.1)]
    out.append(f"qmax at 0.9 and 1.1: product {m[0]:.3f}, {m[1]:.3f}")
    fitted = dict(zip(runs["names"], zip(runs["best"], runs["hospital"])))
    base = fitted["none"][1][0]
    for k in ("Pe", "rate", "bO"):
        ratio = fitted[k][1][0] / base
        out.append(f"hospital bed, {k} fitted: {33.57 * ratio:.1f} Nm3/h")
    for D, h in ((0.026, 50), (0.5, 10)):
        t, exact = wall_time(D, h), wall_time_exact(D, h)
        out.append(f"wall, D = {D} m, h = {h}: 1/h {1 / h:.3f}, D/(8 k)"
                   f" {D / 8 / CONDUCT:.3f} m2 K/W, h R/k"
                   f" {h * D / 2 / CONDUCT:.1f}")
        out.append(f"  time {t:.0f} s = {t / 3600:.1f} h; conduction solved"
                   f" {exact:.0f} s = {exact / 3600:.1f} h")
    e_o = relative("bO")
    x = fitted["bO"][0]
    out.append(f"O2 affinity x {x:.2f}: from the sensitivity"
               f" {x**e_o - 1:+.3f} (program: see h_calibrate)")
    write_output(__file__, "examples", out)


if __name__ == "__main__":
    main()
