"""Chapter 13: heat in the bed, from the balance to the cold spot and the wall.

    python companion/ch13/heat.py          # tables of lessons a to d, a second
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402

R = constant("gas_constant")
CG = 29.1                                         # J/(mol K), gas and adsorbed molecules
RHO_B, RHO_P = constant("lilsx_bed_density"), constant("lilsx_pellet_density")
C_S = 1000 * constant("lilsx_heat_capacity")      # J/(kg K)
Q_N = constant("lilsx_n2_heat")
EPS, P_HIGH, T_MEAN = 0.60, 6.403 * 101325, 296.15
FLUX, T_ADS = 17.0, 24.0                          # mol/(m2 s) and s, adsorption step of the teaching bed
LAMBDA_GAS = 0.026                                # W/(m K), air near 25 C, assumed
LAMBDA_BED = 0.75                                 # W/(m K), as in the alumina model of shi2018


# [start: balance]
def bed_heat_capacity(q, p, T):
    """Heat capacity of one cubic metre of bed, J/(m3 K): solid, adsorbed molecules, gas."""
    return RHO_B * C_S, RHO_B * q * CG, EPS * p / (R * T) * CG


def lag(diameter):
    """Time for pellet and gas to reach one temperature, still gas around the pellet, s."""
    h = 2 * LAMBDA_GAS / diameter                 # the smallest value a sphere can have
    return RHO_P * C_S * diameter / (6 * h)


def lag_conductivity(flux, diameter):
    """The lag of the pellets behind the gas spreads heat like this extra conductivity, W/(m K)."""
    surface = 6 * RHO_B / RHO_P / diameter        # m2 of pellet per m3 of bed
    return (flux * CG)**2 / (2 * LAMBDA_GAS / diameter * surface)


def thermal_speed(u, c, capacity):
    return u * c * CG / capacity
# [end: balance]


# [start: fronts]
def gas_for_front(dq, dy, rho, c):
    """Moles of gas that must pass to move the concentration front through 1 m3 of bed."""
    return rho * dq / dy + EPS * c


def front_ratio(dq, dy, c, c_solid=C_S, rho=RHO_B):
    """Speed of the thermal wave over speed of the concentration front."""
    return gas_for_front(dq, dy, rho, c) * CG / (rho * c_solid)


def temperature_step(heat, dq, dy, c, c_solid=C_S, rho=RHO_B):
    """Heat of adsorption spread between the front and the thermal wave (speeds cu/N)."""
    return heat * dq / c_solid / abs(1 - front_ratio(dq, dy, c, c_solid, rho))
# [end: fronts]


# [start: cold]
def back_flow_ratio(recovery, y_product, y_oxygen=0.2095):
    """Moles that leave through the feed end, per mole of net product."""
    return y_product / (recovery * y_oxygen) - 1


def forward_temperature(t_product, ratio, delta):
    """Mean temperature of the forward gas at a section of an adiabatic bed."""
    return t_product - ratio * delta


def wall_decay(u_wall, diameter, cycle, product):
    """1/m: how fast the wall ends the temperature difference along the bed.
    product: net product per cycle and per square metre of bed, mol/m2."""
    return 4 * u_wall * cycle / (diameter * product * CG)
# [end: cold]


def loading_of_feed():
    """N2 + O2 on the zeolite in equilibrium with the feed, extended Langmuir of chapter 9, mol/kg."""
    p, y = P_HIGH / 1e3, constant("air_nitrogen")                 # kPa
    n = constant("lilsx_n2_b0") * math.exp(Q_N / R / T_MEAN) * p * y
    o = constant("lilsx_o2_b0") * math.exp(constant("lilsx_o2_heat") / R / T_MEAN) * p * (1 - y)
    return constant("lilsx_saturation") * (n + o) / (1 + n + o)


def main():
    dq, q_end = read("ch13", "bed_working_nitrogen"), loading_of_feed()
    solid, ads, gas = bed_heat_capacity(q_end, P_HIGH, T_MEAN)
    c = P_HIGH / R / T_MEAN
    cap = solid + ads + gas
    u, t = FLUX / c, T_ADS
    v = thermal_speed(u, c, cap)
    rows = ["per m3 of bed, kJ/K: solid %.0f, adsorbed %.1f, gas %.2f" % tuple(x / 1e3 for x in (solid, ads, gas)),
            f"gas {c:.1f} mol/m3, superficial velocity {u:.4f} m/s",
            f"thermal wave {1e3 * v:.2f} mm/s = {100 * v * t:.2f} cm in 24 s; for 15 cm {0.15 / v:.0f} s",
            f"N2 loading taken up {dq:.3f}, N2 + O2 in equilibrium with the feed {q_end:.2f} mol/kg",
            f"heat of adsorption: {RHO_B * Q_N * dq / 27 / 1e3:.0f} kW/m3 during the 27 s of feed",
            f"carried by gas for 1 K per 10 cm: {c * u * CG * 10 / 1e3:.1f} kW/m3",
            f"axial conduction, 20 K bend over 10 cm: {LAMBDA_BED * 20 / 0.1**2 / 1e3:.2f} kW/m3",
            f"wall, U = 5, D = 0.3 m, 20 K: {4 * 5 / 0.3 * 20 / 1e3:.2f} kW/m3",
            f"pressure term, 5.4 atm in 6 s: {EPS * 5.403 * 101325 / 6 / 1e3:.0f} kW/m3, over a cycle zero"]
    feed, back = read("ch13", "bed_feed_per_cycle"), read("ch13", "bed_back_per_cycle")
    parts = [((feed - FLUX * t) / 3, 3), (FLUX, t), ((back - 4.4 * 24) / 3, 3), (4.4, 24)]     # flux, time
    mean = sum(lag_conductivity(g, 0.45e-3) * s for g, s in parts) / 60
    rows += ["lag of 0.45 mm pellets as a conductivity, W/(m K): " + ", ".join(
        f"{lag_conductivity(g, 0.45e-3):.2f} at {g:.0f}" for g, _ in parts) + f" mol/(m2 s); mean of a cycle {mean:.1f}",
        f"thermal wave per cycle: {100 * feed * CG / cap:.1f} cm in zeolite,"
        f" {100 * feed * CG / 870 / 784:.1f} cm in alumina"]
    rows += [f"pellet {1e3 * d:.2f} mm: lag {lag(d):.2f} s" for d in (0.45e-3, 1.0e-3, read("design", "bed_pellet_diameter"), 2.0e-3)]
    rise = Q_N * dq / C_S
    rows += [f"adiabatic rise Q dq/c_s = {rise:.1f} K for dq = {dq:.3f}",
             f"temperature that changes b by e: R T^2/Q = {R * T_MEAN**2 / Q_N:.1f} K; ratio {rise * Q_N / R / T_MEAN**2:.2f}"]
    table("a_balance", rows)

    from ch13 import water as w
    y, pw = w.Y_WATER, w.P_WATER / 1e3
    qz, qa = w.zeolite(pw, 298.15), w.alumina_at(pw, 298.15)
    c_a = constant("alumina_heat_capacity")
    mean_heat = sum(w.heat_at((i + 0.5) * qz / 20, w.zeolite) for i in range(20)) / 20       # J/mol
    cases = [("N2 on LiLSX", Q_N, dq, constant("air_nitrogen"), C_S, RHO_B),
             ("water on alumina", constant("alumina_water_heat"), qa, y, c_a, constant("alumina_bulk_density")),
             ("water on 5A", mean_heat, qz, y, C_S, RHO_B)]
    rows = [f"mean heat of water on 5A from dry to {qz:.1f} mol/kg: {mean_heat / 1e3:.0f} kJ/mol",
            "front              gas for front   gas for heat   speed ratio   step of T",
            "                      mol/m3          mol/m3    heat/front        K"]
    for name, heat, step, dy, cs, rho in cases:
        rows.append(f"{name:18s} {gas_for_front(step, dy, rho, c):11.4g} {rho * cs / CG:14.4g}"
                    f" {front_ratio(step, dy, c, cs, rho):12.3g} {temperature_step(heat, step, dy, c, cs, rho):11.1f}")
        rows.append(f"    limits: Q dq/c_s = {heat * step / cs:.1f}, Q dy/C_p = {heat * dy / CG:.1f} K; gas space {EPS * c:.0f} mol/m3")
    table("b_fronts", rows)

    f2k = lambda f: (f - 32) / 1.8  # noqa: E731
    feed, cold = f2k(constant("collins_feed_temperature_f")), f2k(constant("collins_cold_temperature_f"))
    drop, ratio = feed - cold, back_flow_ratio(0.267, 0.66)
    dry = back_flow_ratio(0.347, 0.75)
    rows = [f"Collins: feed {feed:.1f} C, coldest {cold:.1f} C, difference {drop:.1f} K",
            f"same bed: recovery 0.267 at 0.66: nB/nP = {ratio:.2f}; needed delta - delta_0 = {drop / ratio:.2f} K",
            f"dried feed: fall {15 / 1.8:.1f} K, recovery 0.347 at 0.75: nB/nP = {dry:.2f}; {15 / 1.8 / dry:.2f} K",
            "fall T_P - T_F in K for delta = 5 K, product 0.93 O2",
            "recovery   nB/nP    fall"]
    for k in (30, 40, 50, 60, 70):
        n = back_flow_ratio(k / 100, 0.93)
        rows.append(f"  {k / 100:.2f}   {n:6.2f}  {5 * n:6.1f}")
    table("c_cold_spot", rows)

    rows = ["U = 5 W/(m2 K), cycle 60 s, net product 60 mol/m2 per cycle",
            "  D, m   4U/D   time of the bed, h   decay length, m"]
    for d in (0.05, 0.1, 0.2, 0.305, 0.5, 1.0, 2.0):
        rows.append(f" {d:5.3f} {20 / d:6.0f} {cap * d / 20 / 3600:14.1f} {1 / wall_decay(5, d, 60, 60):17.2f}")
    table("d_wall", rows)


def table(name, rows):
    write_output(__file__, name, [w for v in rows for w in textwrap.wrap(
        v, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


if __name__ == "__main__":
    main()
