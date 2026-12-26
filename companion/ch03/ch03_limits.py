"""Chapter 3: calculations made for the rulings on the reviews, and numbers added after them.

    python companion/ch03/ch03_limits.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import write_output  # noqa: E402

from ch03 import compression as comp  # noqa: E402
from ch03 import fire, flame  # noqa: E402

R = flame.R
C0 = 273.15
E = fire.E_ACT
T0, P1, P2 = 293.15, comp.ATM, 150 + comp.ATM


# ---- lesson b: hand estimate of dissociation in air -------------------------
def k_co(T):
    """Equilibrium constant (atm^1/2) of CO2 = CO + 1/2 O2."""
    return math.exp(flame.g("CO2", T) - flame.g("CO", T) - 0.5 * flame.g("O2", T))


def split_alone(T, n2, P=1.0):
    """Fraction x of CO2 that is split if this is the only dissociation, in 1 CO2 + 1 H2O + n2 N2."""
    def left(x):
        return x / (1 - x) * math.sqrt(P * x / 2 / (2 + n2 + x / 2))
    lo, hi = 0.0, 0.999
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if left(m) < k_co(T) else (lo, m)
    return lo


def split_program(y):
    """mol of CO, H2, OH, H, O, NO per mol CH2 at the flame temperature, and that temperature."""
    T = flame.flame_equilibrium(y, fire.HEAT)
    p, _ = flame.equilibrium(T, 1.0, y)
    c = p["CO2"] + p["CO"]
    return T, {k: p[k] / c for k in ("CO", "H2", "OH", "H", "O", "NO")}


# ---- lesson e: crossings of the production curve and the loss line ----------
def crossings(T_wall, factor=1.0, T_ref=400 + C0):
    """Temperatures (K) where production = loss for a wall at T_wall; factor = change of delta p_O / h
    against the layer whose critical wall temperature is T_ref. None if there is none."""
    k = fire.strength(T_ref) + math.log(factor)

    def excess(T):                                    # > 0: more heat made than lost
        return k - E / (R * T) - math.log(T - T_wall)
    # excess has its least value where 1/(T - T_wall) = E/(R T^2)
    Tm = fire.tangent(T_wall)
    if excess(Tm) > 0:
        return None
    out = []
    for lo, hi in ((T_wall + 1e-9, Tm), (Tm, 1800.0)):
        s = excess(hi) > 0
        for _ in range(100):
            m = (lo + hi) / 2
            lo, hi = (lo, m) if (excess(m) > 0) == s else (m, hi)
        out.append(lo)
    return out


# ---- lesson f: very fast opening ---------------------------------------------
def shock(r, g=1.4):
    """Ideal shock tube, same gas and temperature on both sides, pressure ratio r. Returns the Mach
    number of the shock and (P/P1, T/T1) behind the reflected shock."""
    def ratio(M):
        p21 = 1 + 2 * g / (g + 1) * (M * M - 1)
        return p21 * (1 - (g - 1) / (g + 1) * (M - 1 / M)) ** (-2 * g / (g - 1))
    lo, hi = 1.0, 5.0
    for _ in range(80):
        M = (lo + hi) / 2
        lo, hi = (M, hi) if ratio(M) < r else (lo, M)
    M2 = M * M
    p21 = 1 + 2 * g / (g + 1) * (M2 - 1)
    p52 = ((3 * g - 1) * p21 - (g - 1)) / ((g - 1) * p21 + g + 1)
    t51 = (2 * (g - 1) * M2 + 3 - g) * ((3 * g - 1) * M2 - 2 * (g - 1)) / ((g + 1) ** 2 * M2)
    return M, p21 * p52, t51


def main():
    lines = []
    y = fire.YO
    n2 = 1.5 * (1 - y) / y
    T, d = split_program(y)
    dh = {"CO": 283.0, "H2": 241.8, "OH": (flame.h("OH", 298.15) - .5 * flame.h("H2O", 298.15)) / 1000,
          "H": (flame.h("H", 298.15) - .5 * flame.h("H2O", 298.15)) / 1000,
          "O": flame.h("O", 298.15) / 1000, "NO": flame.h("NO", 298.15) / 1000}
    heat = {k: d[k] * dh[k] for k in d}
    lines += [f"air: flame {T:.0f} K; per mol CH2: " + ", ".join(f"{k} {v:.4f}" for k, v in d.items()),
              "  heat taken (kJ): " + ", ".join(f"{k} {v:.1f}" for k, v in heat.items())
              + f"; sum {sum(heat.values()):.1f}",
              f"  heat balance with C = 288.7 J/K: phi = {1 - 288.7 * (T - 298.15) / fire.HEAT:.3f}",
              f"K for CO2 = CO + 1/2 O2: 2000 K {k_co(2000):.5f}, 2265 K {k_co(2265):.5f}, 2400 K {k_co(2400):.5f}",
              f"  CO2 alone at 2265 K: x = {split_alone(2265, n2):.3f}; for x = 0.11 left side "
              f"{.11 / .89 * math.sqrt(.055 / (2 + n2 + .055)):.4f}"]
    a, b = crossings(388 + C0)
    u = crossings(T0, 151.01 / .21)
    lines += [f"wall 388 C: crossings at {a - C0:.0f} and {b - C0:.0f} C",
              f"wall 20 C, O2 151 bar: crossings at {u[0] - C0:.1f} and {u[1] - C0:.0f} C",
              f"ten times thicker with h = k/delta: factor 100, {fire.critical_wall_simple(673.15, 100) - C0:.0f}"
              f" C (simple), {fire.critical_wall(673.15, 100) - C0:.0f} C (exact)"]
    T2 = comp.variable(P2 / P1, T0)
    n, _ = comp.slug(P1, T0, T2, 1.0, .003)
    q = n * (flame.h("O2", T2) - flame.h("O2", 498.15))
    ell = P1 / P2 * T2 / T0
    share = .003 / (.003 + 2 * ell)
    lines += [f"slug to 225 C: {q:.1f} J, mean cp {q / n / (T2 - 498.15):.1f} J/(mol K); length {1000 * ell:.1f} mm;"
              f" closed end {share:.3f} of the surface: {share * q:.2f} J = {share * q / (2 * 205) * 1000:.1f} mg of"
              f" grease to 225 C, which burns to {share * q / (2 * 205) * fire.OIL:.0f} J",
              f"cp at the end {flame.cp('O2', T2):.1f}, ratio {flame.cp('O2', T2) / flame.cp('O2', T0):.2f};"
              f" conductivity ratio {comp.conductivity(T2) / comp.conductivity(T0):.2f};"
              f" density ratio {P2 / P1 * T0 / T2:.1f}"]
    c = math.sqrt(1.4 * R * T0 / .031998)
    M, p, t = shock(P2 / P1)
    lines += [f"sound in O2 at 20 C {c:.0f} m/s, 1 m in {1000 / c:.1f} ms",
              f"instant opening, ideal: shock Mach {M:.2f}; behind the reflected shock {p * P1:.0f} bar,"
              f" {t * T0 - C0:.0f} C; then without loss to 151 bar"
              f" {t * T0 * (P2 / P1 / p) ** (2 / 7) - C0:.0f} C; slow and without loss"
              f" {comp.ideal(P2 / P1, T0) - C0:.0f} C (all gamma 1.4)"]
    melt = fire.burn_ratio("Cu")[1]
    cu = 170.7 / (2 * 63.546)
    lines += [f"Cu to Cu2O: {cu:.2f} kJ/g, burn ratio {cu / melt:.1f}, smallest share {100 * melt / cu:.0f} %",
              f"cellulose C6H10O5 + 6 O2: O-C and O-H pairs in the products per O2 {(6 * 4 + 5 * 2) / 6:.2f}",
              f"leak that gives 28 % per unit of ventilation: {fire.leak_limit(1, .93, .28):.3f}"]
    write_output(__file__, "i_limits", [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


if __name__ == "__main__":
    main()
