"""Chapter 7, lessons a to d: a closed tank that cools, a vessel that warms while it is
filled, a well-mixed tank, and the same tank followed with explicit and implicit steps.

    python companion/ch07/balances.py
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
R = constant("gas_constant")
T0 = 298.15
MOLAR_VOLUME = R * 273.15 / 101325                    # m3/mol at 0 C, 101.325 kPa


def save(name: str, head: list[str], rows) -> None:
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def moles(p, v, t):
    return p * v / (R * t)


# [start: fill]
def filled_temperature(p, p0=0.0, t0=T0, tin=T0, gamma=1.4):
    """Temperature after adiabatic filling of a rigid vessel from p0 to p."""
    start = p0 / t0
    return p / (start + (p - p0) / (gamma * tin))
# [end: fill]


def filled_by_steps(p, p0, t0, tin, gamma, steps=20000):
    """The same vessel without the formula: small portions of gas, energy counted."""
    cv, cp, v = R / (gamma - 1), R * gamma / (gamma - 1), 1.0
    n = moles(p0, v, t0)
    u = n * cv * t0
    dn = moles(p, v, tin) / steps
    while u * R / (cv * v) < p:                       # p = nRT/V = U R / (cv V)
        n, u = n + dn, u + dn * cp * tin
    return u / (n * cv)


def tank(t, tau, y0, yin):
    """Mole fraction in a well-mixed tank after the inlet has changed to yin."""
    return yin + (y0 - yin) * math.exp(-t / tau)


# [start: euler]
def explicit(y, yin, h):
    """One explicit Euler step; h = step / time constant."""
    return y + h * (yin - y)


def implicit(y, yin, h):
    """One implicit Euler step: the new value stands on both sides."""
    return (y + h * yin) / (1 + h)
# [end: euler]


def march(step, h, total=1.0, y0=1.0, yin=0.0):
    y, out = y0, [y0]
    for _ in range(round(total / h)):
        y = step(y, yin, h)
        out.append(y)
    return out


def main() -> None:
    v, p1, dt = constant("tank_volume"), 6.00e5, 12.0
    n = moles(p1, v, T0)
    p2 = p1 * (T0 - dt) / T0
    seen = n - moles(5.76e5, v, T0)
    write_output(__file__, "a_tank", [
        f"tank {v:.0f} m3, 6.00 bar, 25 C: n = {n:.1f} mol",
        f"5.76 bar read as a leak at constant T: {seen:.2f} mol, {seen / 10:.3f} mol/h,"
        f" {seen / 10 * MOLAR_VOLUME * 1000:.1f} NL/h",
        f"no leak, 25 C to 13 C: p = {p2 / 1e5:.3f} bar",
        f"n after, 5.76 bar and 13 C: {moles(5.76e5, v, T0 - dt):.1f} mol",
        f"1 K wrong: {100 / T0:.3f} % of p = {p1 / 1e5 / T0:.4f} bar = {n / T0:.2f} mol",
    ])

    full, vac = filled_temperature(6e5, 1e5), filled_temperature(6e5)
    e, rb, cs = constant("example_bed_void"), constant("example_bed_density"), constant("lilsx_heat_capacity") * 1000
    small = e * 5e5 / (rb * cs)
    qq = 0.662 * constant("lilsx_n2_heat") / cs
    write_output(__file__, "b_fill", [
        f"1 to 6 bar, gas 25 C: T = {full:.1f} K = {full - 273.15:.1f} C",
        f"from vacuum: T = {vac:.1f} K = {vac - 273.15:.1f} C (gamma T_in)",
        f"by 20000 small portions: {filled_by_steps(6e5, 1e5, T0, T0, 1.4):.1f} K",
        f"pressure after cooling to 25 C: {6 * T0 / full:.2f} bar",
        f"bed: eps {e}, rho_b {rb}, c_s {cs:.0f}: rise {small:.3f} K for 5 bar",
        f"heat of adsorption of 0.662 mol/kg N2 alone: {qq:.1f} K",
        *[f"  p/p0 = {r:3.0f}: T = {filled_temperature(r * 1e5, 1e5) - 273.15:6.1f} C" for r in (1, 2, 3, 6, 10, 100)],
    ])
    save("ch07-fill.csv", ["r", "T"], [(1 + 9 * i / 90, filled_temperature(1e5 * (1 + 9 * i / 90), 1e5) - 273.15)
                                       for i in range(91)])

    vdot = constant("tank_actual_flow")
    tau = v / vdot * 60
    t90 = tau * math.log((93 - 85) / (90 - 85))
    write_output(__file__, "c_mixed", [
        f"tau = {tau:.1f} min; 93 % to 85 % at the inlet: 90 % after {t90:.2f} min",
        *[f"  t = {k:3.1f} tau: {tank(k, 1, 93, 85):6.2f} %, left {math.exp(-k):.4f}" for k in (0, 0.5, 1, 2, 3, 5)],
        f"1 % left after {math.log(100):.2f} tau = {tau * math.log(100):.1f} min",
    ])
    save("ch07-tank.csv", ["t", "y"], [(i / 2, tank(i / 2, tau, 93, 85)) for i in range(121)])

    lines = ["share left after one time constant; exact 0.36788", "  h      explicit  error    implicit  error"]
    for h in (0.5, 0.25, 0.125, 0.0625):
        a, b = march(explicit, h)[-1], march(implicit, h)[-1]
        lines.append(f"{h:7.4f} {a:8.4f} {a - math.exp(-1):8.4f} {b:8.4f} {b - math.exp(-1):8.4f}")
    lines += ["successive values from 1"]
    for h in (0.5, 1.5, 2.5):
        lines += [f"h {h}: explicit " + " ".join(f"{x:.3f}" for x in march(explicit, h, 5 * h)),
                  f"       implicit " + " ".join(f"{x:.3f}" for x in march(implicit, h, 5 * h))]
    write_output(__file__, "d_steps", lines)
    save("ch07-steps.csv", ["k", "e", "i", "x"],
         [(2.5 * k, a, b, math.exp(-2.5 * k)) for k, (a, b) in
          enumerate(zip(march(explicit, 2.5, 10), march(implicit, 2.5, 10)))])
    save("ch07-steps-small.csv", ["k", "e", "i"],
         [(0.5 * k, a, b) for k, (a, b) in enumerate(zip(march(explicit, 0.5, 5), march(implicit, 0.5, 5)))])


if __name__ == "__main__":
    main()
