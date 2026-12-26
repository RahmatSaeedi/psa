"""Chapter 13: water in the feed air, its isotherms, its front and the guard layer.

    python companion/ch13/water.py          # tables of lessons e to h, seconds
"""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402

R = constant("gas_constant")
P_HIGH, P_LOW = 6.403 * 101325, 101325.0          # Pa
RHO_Z, RHO_A = constant("lilsx_bed_density"), constant("alumina_bulk_density")
Z5A = {"a0": constant("zeolite5a_water_a0"), "b0": constant("zeolite5a_water_b0"), "e": constant("zeolite5a_water_e"),
       "t0": constant("zeolite5a_water_t0"), "c": constant("zeolite5a_water_c")}
ALU = {"q1": constant("alumina_water_q1"), "q2": constant("alumina_water_q2"),
       "k1": constant("alumina_water_k1"), "k2": constant("alumina_water_k2")}
Q_A, Q_Z = constant("alumina_water_heat"), R * Z5A["e"]
T_F = 296.15                                      # K, feed of the teaching bed
T_H, T_L = 27.0, 27.0                             # s: feed enters (filling, adsorption); waste leaves


def p_sat(t):
    """Vapour pressure of water in kPa, t in Celsius: the Magnus formula of chapter 5."""
    return 0.61094 * math.exp(17.625 * t / (t + 243.04))


P_WATER = 1e3 * p_sat(5.0)                        # Pa, pressure dew point 5 C (teaching bed; the project has 3 C)
Y_WATER = P_WATER / P_HIGH


# [start: isotherms]
def zeolite(p, T):
    """Water on zeolite 5A, Toth isotherm; p in kPa, mol/kg."""
    e = math.exp(Z5A["e"] / T)
    t = Z5A["t0"] + Z5A["c"] / T
    a, b = Z5A["a0"] * e, Z5A["b0"] * e
    return a * p / (1 + (b * p)**t)**(1 / t)


def alumina(phi, T):
    """Water on activated alumina F-200; phi is the relative humidity, mol/kg."""
    return ALU["q1"] * phi**(ALU["k1"] * T) + ALU["q2"] * math.erf(ALU["k2"] / (T * math.log(1 / phi)))
# [end: isotherms]


def alumina_at(p, T):
    return alumina(p / p_sat(T - 273.15), T)


def pressure_at(q, T, isotherm):
    """Water pressure (kPa) over an adsorbent that holds q mol/kg."""
    lo, hi = math.log(1e-14), math.log(0.999 * p_sat(T - 273.15))
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if isotherm(math.exp(mid), T) < q else (lo, mid)
    return math.exp(hi)


def heat_at(q, isotherm, t1=288.15, t2=298.15):
    """Heat of adsorption at a loading, from the isotherm at two temperatures (Clausius-Clapeyron), J/mol."""
    return R * math.log(pressure_at(q, t2, isotherm) / pressure_at(q, t1, isotherm)) / (1 / t1 - 1 / t2)


# [start: layer]
def theta(heat, t_back, t_forward):
    """Equilibrium pressure at the feed temperature over that at the purge temperature."""
    return math.exp(heat / R * (1 / t_back - 1 / t_forward))


def decay_length(k, u_high, time_high, time_low, volume_ratio, th=1.0):
    """Length over which the water of the guard layer falls by e = 2.718, m.
    volume_ratio: actual volume of feed over actual volume of waste, per cycle."""
    return u_high * (1 + th * time_high / time_low) / (k * (1 - th * volume_ratio))
# [end: layer]


# [start: life]
def life(depth, feed, rho, q_w, y_w=Y_WATER):
    """Cycles until a front that is never pushed back reaches a depth (m); feed in mol/m2."""
    return depth * rho * q_w / (feed * y_w)
# [end: life]


READ_OFF = ((0.8, 90), (2, 74), (2.5, 70), (3.1, 55), (6.6, 17), (6.9, 14), (7.5, 11), (11, 9), (13.9, 7), (14.6, 6))


def simulated_recovery(t):
    """Feed temperature (C), recovery (%) and the mark of a run that was not fully steady: table of companion/psa."""
    with open(os.path.join(ROOT, "companion", "psa", "expected", "table_feed_temperature.txt"), encoding="utf-8") as fh:
        line = next(s for s in fh if s.startswith(f"feed {t} C "))
    return t, float(line.split()[4]), line.rstrip().endswith("*")


def project(volume_factor, feed_factor, th):
    """The layer of the hospital plant. Its flows, times and pressures are read by name; two corrections of the volumes
    and theta are taken from the teaching bed, because the temperature profile of the plant is not known (U-062)."""
    d = lambda key: read("design", key)  # noqa: E731
    p_h, p_l = 1e5 * d("cycle_pressure_high"), 1e5 * d("cycle_pressure_low")
    t_h = d("cycle_pressurise_time") + d("cycle_adsorb_time")                    # the other bed gives waste as long
    per_bed = d("cycle_time") / 2 / 3600 / d("bed_area") * 101325 / (R * 273.15)  # Nm3/h of one train to mol/m2
    feed, back = d("feed_flow") * per_bed, d("balance_waste_flow") * per_bed
    y = 1e3 * p_sat(d("feed_pressure_dew_point")) / p_h
    u = feed_factor * feed * R * (273.15 + d("feed_temperature")) / p_h / t_h
    plain = feed / back * p_l / p_h
    ratio, folds = volume_factor * plain, math.log(y / 1e-6)
    length = decay_length(30, u, t_h, t_h, ratio, th)
    t = 273.15 + d("feed_temperature")
    limit = t - 1 / (1 / t + R / Q_A * math.log(1 / ratio))
    rows = [f"project bed, per m2 and cycle: feed {feed:.0f}, waste {back:.0f} mol; {t_h:.0f} s each; P {p_h / 1e5:.2f}"
            f" and {p_l / 1e5:.3f} bar",
            f"dew point {d('feed_pressure_dew_point'):.0f} C: {p_sat(d('feed_pressure_dew_point')):.3f} kPa, y = {1e6 * y:.0f} ppm,"
            f" ln = {folds:.2f}; {p_sat(d('feed_pressure_dew_point')) * 1e3 / P_WATER:.2f} of the pressure at 5 C",
            f"same water at the dryer, 6.5 bar: {p_sat(d('feed_pressure_dew_point')) / 650 * 1e6:.0f} ppm,"
            f" ln = {math.log(p_sat(d('feed_pressure_dew_point')) / 650 * 1e6):.2f}",
            f"VH/VL at P_H and P_L {plain:.3f}, times {volume_factor:.2f} of the teaching bed {ratio:.3f};"
            f" u_H {u:.4f} m/s (volume of feed times {feed_factor:.2f})",
            f"theta {th:.2f}: theta VH/VL {th * ratio:.2f}; waste may be colder by {limit:.1f} K at"
            f" {d('feed_temperature'):.0f} C",
            f"k = 30: decay length {100 * length:.2f} cm, layer {100 * folds * length:.1f} cm; layer of the project"
            f" {100 * d('bed_guard_height'):.0f} cm, enough down to k = {30 * folds * length / d('bed_guard_height'):.0f} 1/s",
            f"zeolite of the four beds: {4 * d('bed_zeolite_mass'):.0f} kg"]
    table("p_project", rows)
    return folds * length


def main():
    T = 298.15
    feed, back = read("ch13", "bed_feed_per_cycle"), read("ch13", "bed_back_per_cycle")
    vf, vb = read("ch13", "bed_feed_volume"), read("ch13", "bed_back_volume")
    dT, t_f, bare = read("ch13", "bed_layer_delta"), read("ch13", "bed_layer_forward"), read("ch13", "bed_bare_feed")
    p = P_WATER / 1e3
    rows = [f"5 C: {p_sat(5):.3f} kPa; 25 C: {p_sat(25):.3f}; 35 C: {p_sat(35):.3f} kPa",
            f"P_H {P_HIGH / 1e3:.1f} kPa: y = {Y_WATER:.3e} (dew point 5 C), {p_sat(35) / P_HIGH * 1e3:.2e} (35 C),"
            f" ratio {p_sat(35) / p_sat(5):.2f}",
            f"relative humidity in the bed at 25 C: {p / p_sat(25):.3f}",
            "p, kPa     5A, mol/kg   alumina, mol/kg   at 25 C"]
    for x in (1e-4, 1e-3, 1e-2, 1e-1, p):
        rows.append(f"{x:8.4f} {zeolite(x, T):10.2f} {alumina_at(x, T):13.2f}")
    for name, f in (("5A", zeolite), ("alumina", alumina_at)):
        half = pressure_at(f(p, T) / 2, T, f)
        rows.append(f"{name}: half of the loading held at {half:.2e} kPa = inlet pressure / {p / half:.0f}")
    table("e_isotherms", rows)
    csv = ["p,zeolite,alumina"]
    for i in range(0, 101):
        x = 10**(-4 + i * (math.log10(3.0) + 4) / 100)
        csv.append(f"{x:.5e},{zeolite(x, T):.4f},{alumina_at(x, T):.4f}")
    save("ch13-isotherms", csv)

    rows = ["heat of adsorption from the isotherms between 15 and 25 C, kJ/mol", "mol/kg     5A   alumina"]
    for q in (1, 2, 3, 4.9, 10, 12.9):
        rows.append(f"{q:6.1f} {heat_at(q, zeolite) / 1e3:6.0f} {heat_at(q, alumina_at) / 1e3 if q < 6 else float('nan'):8.0f}")
    table("e_heats", rows)

    n_w, qz, qa = bare * Y_WATER, zeolite(p, T), alumina_at(p, T)
    rows = [f"feed {bare:.0f} mol/m2 per cycle: water {n_w:.3f} mol/m2, {n_w * 18.015:.1f} g/m2",
            f"front, never pushed back: 5A {1e3 * n_w / RHO_Z / qz:.4f} mm per cycle, alumina"
            f" {1e3 * n_w / RHO_A / qa:.4f} mm",
            f"1.2 m of zeolite: {life(1.2, bare, RHO_Z, qz):.0f} cycles = {life(1.2, bare, RHO_Z, qz) / 1440:.1f} days",
            f"0.15 m of alumina: {life(0.15, feed, RHO_A, qa):.0f} cycles = {life(0.15, feed, RHO_A, qa) / 60:.1f} h"]
    y35, q35 = 1e3 * p_sat(35) / P_HIGH, zeolite(p_sat(25) * 0.999, T)
    rows.append(f"without the dryer (35 C saturated): {life(1.2, bare, RHO_Z, q35, y35):.0f} cycles, {life(1.2, bare, RHO_Z, q35, y35) / 1440:.1f} days,"
                f" loading {q35:.1f} mol/kg (bed at 25 C, saturated)")
    x, y = zip(*READ_OFF[:7])
    mx, my = sum(x) / 7, sum(y) / 7
    slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sum((a - mx)**2 for a in x)
    rows += [f"read off Fig. 1 of the patent: line up to 7.5 % by mass, {slope:.1f} points per 1 %, at zero {my - slope * mx:.0f}",
             f"water on 5A at the feed pressure: {qz * 1.8015:.1f} % by mass"]
    table("f_front", rows)
    save("ch13-damage", ["water,capacity"] + [f"{a},{b}" for a, b in READ_OFF])

    ratio = vf / vb
    rows = [f"feed {feed:.0f} mol = {vf:.2f} m3, waste {back:.0f} mol = {vb:.2f} m3 per m2 and cycle; ratio {ratio:.4f}",
            f"all at P_H and P_L: {feed * R * 296.15 / P_HIGH:.2f} and {back * R * 294.9 / P_LOW:.2f} m3, ratio"
            f" {feed * P_LOW / back / P_HIGH:.3f}",
            f"end of the layer: forward {t_f - 273.15:.2f} C, back {t_f - dT - 273.15:.2f} C",
            "waste colder than feed by   theta, theta VH/VL: feed at 23 C    forward gas of the layer end"]
    for d in (0, 1.3, round(dT, 1), 5, 10, 15, 20):
        a, z = theta(Q_A, 296.15 - d, 296.15), theta(Q_A, t_f - d, t_f)
        rows.append(f"  {d:5.1f} K  {a:16.2f} {a * ratio:8.2f} {z:18.2f} {z * ratio:8.2f}")
    for t in (296.15, t_f):
        x = R / Q_A * math.log(1 / ratio)
        rows.append(f"forward gas at {t - 273.15:.1f} C: the condition fails when the waste is colder by {t - 1 / (1 / t + x):.1f} K")
    table("g_condition", rows)
    csv = ["d,feed,cold"]
    csv += [f"{d / 2},{theta(Q_A, 296.15 - d / 2, 296.15) * ratio:.4f},{theta(Q_A, t_f - d / 2, t_f) * ratio:.4f}"
            for d in range(0, 61)]
    save("ch13-condition", csv)

    u, th = vf / T_H, theta(Q_A, t_f - dT, t_f)
    folds = math.log(Y_WATER / 1e-6)
    rows = [f"u_H {u:.4f} m/s, theta {th:.3f} at {dT:.2f} K, VH/VL {ratio:.4f}",
            f"from {1e6 * Y_WATER:.0f} ppm to 1 ppm: ln = {folds:.2f}",
            "k, 1/s   decay length, cm   layer for 1 ppm, cm   contact time, s"]
    for k in (30, 50, 105, 150, 200):
        length = decay_length(k, u, T_H, T_L, ratio, th)
        rows.append(f" {k:4d} {100 * length:12.2f} {100 * folds * length:18.1f} {folds * length / u:20.2f}")
    l1, n_w = decay_length(50, u, T_H, T_L, ratio, th), feed * Y_WATER
    rows += [f"with the waste 10 K colder, k = 50: {100 * decay_length(50, u, T_H, T_L, ratio, theta(Q_A, t_f - 10, t_f)):.1f} cm",
             f"water held by the first decay length, k = 50: {RHO_A * qa * l1:.1f} mol/m2; one cycle brings {n_w:.2f},"
             f" {100 * n_w / (RHO_A * qa * l1):.1f} %"]
    hot = read("design", "bed_air_temperature_hot")                    # air to the beds, hot day, Herat
    rows.append(f"nitrogen, b at 5 C and at {hot} C over b at 25 C: " + ", ".join(
        f"{theta(constant('lilsx_n2_heat'), 273.15 + t, T):.2f}" for t in (5, hot)))
    rows.append("recovery in the simulator of the cycle, %: " + ", ".join(
        f"{x:.1f} at {t} C{' (not fully steady)' if star else ''}" for t, x, star in map(simulated_recovery, (5, 25)))
        + f"; design of the project {100 * read('design', 'recovery_design'):.0f}")
    table("h_layer", rows)
    needed = project(ratio * back * P_HIGH / feed / P_LOW, vf * P_HIGH / (feed * R * T_F), theta(Q_A, t_f - dT, t_f))
    csv = ["z,k30,k50,k150"]
    ls = [100 * decay_length(k, u, T_H, T_L, ratio, th) for k in (30, 50, 150)]
    csv += [f"{z / 4}," + ",".join(f"{max(1e6 * Y_WATER * math.exp(-z / 4 / v), 1e-3):.5g}" for v in ls) for z in range(0, 81)]
    save("ch13-layer", csv)
    rec = lambda v, u, n: {"value": round(float(v), 4), "unit": u, "note": n, "tag": "computed",  # noqa: E731
                           "source": "companion/ch13/water.py", "retrieved": "2026-12-25"}
    with open(os.path.join(HERE, "expected", "handover.json"), encoding="utf-8") as fh:
        old = json.load(fh)
    old["guard_decay_length"] = rec(l1, "m", "guard layer, alumina, k = 50 1/s, teaching bed of ch 13")
    old["water_front_days"] = rec(life(1.2, bare, RHO_Z, qz) / 1440, "d", "front through 1.2 m of zeolite, no purge effect")
    old["project_guard_thickness"] = rec(needed, "m", "alumina layer of the project for 1 ppm of water, k = 30 1/s, theta 1.40")
    publish("ch13", old)


def table(name, rows):
    write_output(__file__, name, [w for v in rows for w in textwrap.wrap(
        v, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def save(name, lines):
    with open(os.path.join(ROOT, "diagrams", "data", name + ".csv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
