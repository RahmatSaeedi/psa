"""The whole design of the running project, link by link: Herat, then Kabul.

    python companion/ch45/chain45.py

Every function is one relation of chapter 45. main() walks from the demand
to the comparison of plants and writes expected/chain.txt, the CSV files of
the figures and the values published as "ch45".
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, write_output           # noqa: E402
from ch29 import power_site                                    # noqa: E402
from ch31.vessel31 import anchor_pull, life, quake_ratio       # noqa: E402
from ch45.basis45 import (CAPACITY_ALT, CHOICE, STAFFED,       # noqa: E402
                          TRAINS_ALT, design, site)
from design import demand, outdoor, process                             # noqa: E402

R, P0, T0 = constant("gas_constant"), 101325.0, 273.15
MOL = P0 / (R * T0)                            # mol per Nm3
CP = 3.5 * R                                   # J/(mol K), air
Y_O = constant("air_oxygen")
DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams",
                    "data")


# [start: demand]
def basis(beds=None):
    """Demand basis (Nm3/h) of a hospital: busiest hour + 1.645 s, winter,
    year 10. `beds` replaces the number of beds of some areas."""
    areas = [a._replace(beds=(beds or {}).get(a.name, a.beds))
             for a in demand.AREAS]
    grow, z = demand.growth(demand.YEARS), demand.Z95
    mean = [sum(demand.average(a, True) * demand.wave(a, h) for a in areas)
            + demand.theatres(h) for h in range(24)]
    p = [demand.probability(a, True) for a in areas]
    variance = grow * sum(a.beds * x * (1 - x) * a.flow**2
                          for a, x in zip(areas, p))
    return demand.nm3h((grow * max(mean) + z * math.sqrt(variance))
                       / (1 - demand.LEAK))
# [end: demand]


# [start: capacity]
def train_capacity(trains, peak, surge):
    """Least capacity of ONE train: (peak with one out, surge with all)."""
    return peak / (trains - 1), surge / trains
# [end: capacity]


def normal(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


# [start: air]
def feed(product):
    """Dry air from the oxygen balance: F = y_P P / (psi y_F)."""
    return design("product_purity") * product / (
        design("recovery_design") * Y_O)


def free_air(P, T, p_w):
    """beta: m3 of outdoor air that hold one Nm3 of dry air."""
    return P0 / (P - p_w) * T / T0


def plate(volume, P, tolerance=None):
    """Plate (m3/h) of the compressor that brings `volume` to the beds:
    V_plate = V P/(P - dP_filter) / ((1 - l)(1 - d))."""
    if tolerance is None:
        tolerance = design("compressor_flow_tolerance")
    drop = design("compressor_intake_drop") * 1e5
    return volume * P / (P - drop) / (
        (1 - design("compressor_air_lost")) * (1 - tolerance))


def power(volume, P1, P2, efficiency):
    """Power (kW) for `volume` m3/h sucked at P1: one adiabatic stage."""
    k = 2 / 7
    return P1 * volume / 3600 / k * ((P2 / P1)**k - 1) / efficiency / 1000
# [end: air]


def package(volume, P, P2):
    """Electric power (kW) of the compressor package, behind its filter."""
    return power(volume, P - design("compressor_intake_drop") * 1e5, P2,
                 design("compressor_package_efficiency"))


def energy_full():
    """(x, P_plate, P_mean, rest, kWh/Nm3) at full product, Herat:
    e = [P_plate (x0 + (1 - x0) x) + P_rest]/V_P, x = needed/plate."""
    s, V = site("herat"), design("compressor_suction_flow")
    t = design("site_herat_temperature_mean") + T0
    x = plate(feed(design("train_capacity")) * free_air(s["P"], t, 0.0),
              s["P"], 0.0) / V
    full = package(V, s["P"], CHOICE["service_pressure"])
    x0 = design("compressor_idle_share")
    mean = full * (x0 + (1 - x0) * x)
    rest = design("load_generator_active") - design("compressor_power_rated")
    return x, full, mean, rest, (mean + rest) / design("train_capacity")


def engine_limit(compressor, factor):
    """Least plate (kVA) of a diesel set for one train: P/(0.8 f)."""
    rest = design("load_generator_active") - design("compressor_power_rated")
    return (compressor + rest) / (0.8 * factor)


def start_limit():
    """Least plate (kVA) for the start of the compressor motor in star:
    S_G = X S_s (1 - d)/d from the dip d = X/(X + S_G/S_s)."""
    d = design("generator_dip_allowed")
    return (design("generator_reactance") * design("motor_start_power_star")
            * (1 - d) / d)


# [start: tank]
def tank_gas(volume, high, low, T):
    """Nm3 that a tank gives from `high` to `low` (bar), constant T."""
    return volume * (high - low) * 1e5 / P0 * T0 / T


def tank_volume(gas, high, low, T):
    """m3 of a tank that gives `gas` Nm3 from `high` to `low` (bar)."""
    return gas / tank_gas(1.0, high, low, T)
# [end: tank]


def n_feed(F):
    """mol/s of F Nm3/h."""
    return F * MOL / 3600


def lifting(P_bed, P_feed):
    """u / u_mf when the small feed valve opens at bed pressure P_bed."""
    u = process.FEED_START * P_feed * R * process.BASE.T_feed / P_bed
    return u / process.lift_velocity(
        P_bed, process.BASE.T_feed, process.LILSX.d_p,
        process.BASE.bed.eps_b, process.LILSX.pellet_density)


# [start: vessel]
def wall_pressure():
    """Plate (mm) for the pressure: t = P R/(S E - 0.6 P) + corrosion."""
    p, ca = CHOICE["design_pressure"], CHOICE["corrosion"]
    radius = 500 * design("vessel_inner_diameter") + ca
    return p * radius / (CHOICE["allowable"] - 0.6 * p) + ca


def swing_bar():
    """Range of the bed pressure in one cycle, bar, sea level."""
    return design("cycle_pressure_high") - design("cycle_pressure_low")


def stress_range(wall, k, swing=None):
    """Local stress range (MPa) of one cycle, wall already corroded."""
    ca = CHOICE["corrosion"]
    t = wall - ca
    swing = swing or swing_bar()
    mean = 1000 * design("vessel_inner_diameter") + 2 * ca + t
    return k * swing / 10 * mean / (2 * t)


def wall_life(k, swing=None):
    """Plate (mm) for 10 years of cycles: t_c = (D + 2 c)/(2 s/(k dP) - 1),
    s = 66.7 (2e6/N)^(1/3) while N < 5e6 (chapter 31)."""
    s = 90 / 1.35 * (2e6 / design("cycles_in_life"))**(1 / 3)
    ca, swing = CHOICE["corrosion"], swing or swing_bar()
    return ((1000 * design("vessel_inner_diameter") + 2 * ca)
            / (2 * s / (k * swing / 10) - 1)) + ca
# [end: vessel]


# [start: states]
def states(trains):
    """[(probability, trains that can run)] of a plant of equal trains.

    U1 = MTTR/(MTBF + MTTR); beta of it stops all at once; planned work
    takes one train out; without electricity nothing runs.
    """
    u1 = design("train_mttr") / (design("train_mtbf") + design("train_mttr"))
    beta = design("train_common_cause")
    q, common = (1 - beta) * u1, beta * u1
    dark = design("grid_outage_fraction") * design("generator_failure")
    plan = trains * design("train_planned_hours") / 8760
    out = [0.0] * (trains + 1)
    out[0] = 1 - (1 - common) * (1 - dark)
    for share, m in ((1 - plan, trains), (plan, trains - 1)):
        for down in range(m + 1):
            out[m - down] += ((1 - out_0(common, dark)) * share
                              * math.comb(m, down)
                              * q**down * (1 - q)**(m - down))
    return [(p, n) for n, p in enumerate(out)]


def out_0(common, dark):
    return 1 - (1 - common) * (1 - dark)


def missing(trains, capacity, flow):
    """(hours without any train, hours below `flow`, Nm3 missing) a year."""
    s = states(trains)
    short = [(p, flow - n * capacity) for p, n in s if n * capacity < flow]
    return (8760 * s[0][0], 8760 * sum(p for p, _ in short),
            8760 * sum(p * d for p, d in short))
# [end: states]


def openings():
    """[(case, bed pressure when the feed valve opens, largest u/u_mf of
    the simulator, lowest tank pressure)]. Pressure and u/u_mf: chapter 22,
    two-stage feed valve, feed at 6 bar absolute. Tank pressure: the small
    valve alone, the lower bound. The start pressure of the first line is
    the one the design publishes."""
    def stored(*path):
        with open(os.path.join(os.path.dirname(HERE), *path),
                  encoding="utf-8") as fh:
            return json.load(fh)
    cases = stored("design", "expected", "process_cases.json")
    kabul = stored("ch45", "expected", "lift_kabul.json")
    two = stored("ch22", "expected", "variants22.json")

    def ratio(name):
        return two[name]["loads"]["pressurise"]["ratio"]
    return [("sea level", process.lifting()["pressure"], ratio("design"),
             cases["project, feed soft"]["tank"]),
            ("Herat", two["Herat"]["start"], ratio("Herat"),
             cases["the last in Herat"]["tank"]),
            ("Kabul", two["Kabul"]["start"], ratio("Kabul"), kabul["tank"])]


# [start: bedside]
def bedside_ratio(flow, inhaled):
    """Bedside flow in Kabul over that in Herat for the same partial pressure
    of inhaled oxygen (chapter 1). flow, inhaled: L/min in Herat, reference
    litres; the same VOLUME is inhaled, so fewer reference litres in Kabul."""
    PH, PK = site("herat")["P"], site("kabul")["P"]
    wet = constant("airway_water_pressure") * 133.322
    r = (PH - wet) / (PK - wet)
    rich = design("product_purity") - Y_O
    return PK / PH * (r + (r - 1) * Y_O / rich * inhaled / flow)
# [end: bedside]


def bolt_pull(acceleration):
    """kN on one anchor bolt of the bed vessel; acceleration in g."""
    W = design("vessel_mass_operating") * constant("standard_gravity")
    M = acceleration * W * design("vessel_centre_height") / 1000
    return anchor_pull(M, W, design("vessel_anchor_bolts"), .7) / 1000


def cost_ratio(n1, c1, n2, c2):
    """Cost of n1 trains of size c1 over n2 of size c2: C ~ c^m."""
    return n1 * c1**CHOICE["cost_exponent"] / (
        n2 * c2**CHOICE["cost_exponent"])


def cycles():
    """Simulated Herat and Kabul cycles of chapter 29."""
    path = os.path.join(os.path.dirname(HERE), "ch29", "expected",
                        "kabul_cycle.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


# [start: place]
def place(name, volume):
    """One train at a site whose compressor sucks `volume` m3/h."""
    s = site(name)
    beta = free_air(s["P"], s["T"], s["p_w"])
    air = volume / beta                                    # Nm3/h, dry
    P2 = s["P"] + CHOICE["discharge_gauge"]
    size = plate(volume, s["P"])
    product = air / feed(1.0)
    return {"beta": beta, "air": air, "product": product, "plate": size,
            "ratio": P2 / (s["P"] - design("compressor_intake_drop") * 1e5),
            "kw": package(size, s["P"], P2)}
# [end: place]


def table(name, header, rows):
    with open(os.path.join(DATA, name), "w", encoding="utf-8",
              newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    C = design("train_capacity")
    peak, mean = design("demand_design_peak"), design("demand_design_average")
    short, surge = design("demand_design_short_peak"), design(
        "demand_emergency_average")
    out = ["Demand (Nm3/h, winter, year 10)"]
    one, two = basis(), basis(STAFFED)
    rule = demand.nm3h(200 * 10)
    out.append("area               beds      p  flow  w(13 h)    mean  "
               "variance")
    total = [0.0, 0.0]
    for a in demand.AREAS:
        p, w = demand.probability(a, True), demand.wave(a, 13)
        m, v = a.beds * p * a.flow * w, a.beds * p * (1 - p) * a.flow**2
        total = [total[0] + m, total[1] + v]
        out.append(f"{a.name:17}{a.beds:6}{p:7.3f}{a.flow:6}{w:9.3f}"
                   f"{m:8.1f}{v:10.1f}")
    usual = sum(demand.average(a, True) for a in demand.AREAS)
    rooms = sum(demand.theatres(i) for i in range(24)) / 24
    grow, kept = demand.growth(demand.YEARS), 1 - demand.LEAK
    out += [f"sum {total[0]:.1f}, {total[1]:.0f}; theatres 13 h "
            f"{demand.theatres(13):.0f}, day {rooms:.1f}; usual day mean "
            f"{usual:.1f}; growth {demand.growth(10):.4f}",
            f"mean day {demand.nm3h(grow * (usual + rooms) / kept):.2f}, "
            f"outbreak {demand.nm3h((grow * usual + 600) / kept):.2f}, "
            f"short event {demand.nm3h(200):.2f} Nm3/h"]
    out += [f"200 beds, 10 intensive care: {one:.2f}; 20 intensive care and "
            f"35 surgery: {two:.2f}; x {two / one:.3f}",
            f"200 x 10 L/min: {rule:.1f}; over basis {rule / one:.2f}, "
            f"{rule / two:.2f}",
            f"one bed: intensive care {demand.nm3h(15 * .85):.3f}, surgery "
            f"{demand.nm3h(5 * .085):.4f}, ratio {15 * .85 / (5 * .085):.0f}"]
    out += ["", "Capacity"]
    for n in (2, 3, 4):
        a, b = train_capacity(n, peak, surge)
        out.append(f"{n} trains: one out {a:.2f}, surge {b:.2f}; installed "
                   f"{n * max(a, b):.1f}")
    s = CHOICE["demand_uncertainty"]
    z = (C - peak) / s
    out += [f"load {mean / C:.3f} {peak / C:.3f} {surge / 2 / C:.3f}; one "
            f"train misses in surge {surge - C:.2f}",
            f"demand uncertain by {s}: z {z:.3f}, chance above one train "
            f"{1 - normal(z):.3f}; above two "
            f"{1 - normal((2 * C - peak) / s):.1e}",
            f"short event {short - C:.2f} Nm3/h, {(short - C) / 4:.2f} Nm3"]
    gas = (short - C) / 4
    F = feed(C)
    V = F * free_air(*site("herat").values())
    h = place("herat", V)
    x, full, mean_kw, rest, e = energy_full()
    P_H, own = site("herat")["P"], design("compressor_suction_flow")
    psi = design("recovery_design")
    low = [design("recovery_estimate") * CHOICE["model_equal_purity"]
           / design("recovery_factor_model"),
           design("product_purity") / CHOICE["maker_air_factor"] / Y_O]
    out += ["", "Air, Herat",
            f"F {F:.1f} Nm3/h, {F * MOL / 3600:.3f} mol/s, factor {F / C:.2f};"
            f" beta {h['beta']:.4f}; free air {V:.1f} m3/h",
            f"plate needed {h['plate']:.1f}, really sucked "
            f"{plate(V, P_H, 0.0):.1f}, measured from "
            f"{plate(V, P_H, 0.0) / (1 - 1.645 * .01):.1f}; chosen {own:.0f}",
            f"power of the chosen plate "
            f"{package(own, P_H, P_H + 7.5e5):.1f} kW; pressure ratio "
            f"{h['ratio']:.3f}, bracket {(h['ratio']**(2/7) - 1):.4f}",
            f"service: x {x:.3f}, plate {full:.1f} kW, mean {mean_kw:.1f}, "
            f"rest {rest:.1f}; {e:.3f} kWh/Nm3",
            f"recovery at equal purity {low[0]:.3f}, maker {low[1]:.3f}: "
            f"product of {F:.0f} Nm3/h air {C * low[0] / psi:.1f}, "
            f"{F / CHOICE['maker_air_factor']:.1f}; D "
            f"{design('bed_diameter_needed') * (psi / low[0])**.5:.3f}"]
    g = process.bed()["feed_per_area"]
    n = F * MOL / 3600
    out += ["", "Bed",
            f"g_F {g:.2f} mol/(s m2), area {n / g:.4f}, D "
            f"{math.sqrt(4 * n / g / math.pi):.3f} m",
            f"nitrogen (Nm3/h) {design('balance_feed_n2')} - "
            f"{design('balance_product_n2')}; used "
            f"{design('bed_nitrogen_used')}",
            "lifting, first valve: bed at opening (bar), formula, "
            "simulator, largest valve (1e-5 mol/(s m2 Pa))"]
    for label, start, seen, _ in openings():
        z = lifting(start, design("feed_pressure") * 1e5)
        out.append(f"  {label:18}{start / 1e5:6.3f}{z:7.3f}{seen:6.2f}"
                   f"{1e5 * process.FEED_START * .7 / z:6.2f}")
    rows, per_year = [], design("cycles_per_year")
    out += ["", f"Vessel: plate for pressure {wall_pressure():.2f} mm; "
            f"{per_year:.0f} cycles a year"]
    for t in (5, 6, 7, 8, 9, 10, 12):
        r = [stress_range(t, CHOICE[k]) for k in ("k_side", "k_crown")]
        y = [life(x) / per_year for x in r]
        rows.append([t, round(y[0], 2), round(y[1], 2)])
        out.append(f"plate {t:2d}: side {r[0]:6.2f} MPa {y[0]:7.2f} y; crown "
                   f"{r[1]:6.2f} MPa {y[1]:7.2f} y")
    table("ch45-life.csv", ["plate", "side", "crown"], rows)
    for dp in (swing_bar(), CHOICE["swing_herat"]):
        r = [stress_range(8, k, dp) for k in (2.5, 2.0)]
        out.append(f"swing {dp:.3f} bar: plate for 10 years crown "
                   f"{wall_life(2.0, dp):.2f}, side {wall_life(2.5, dp):.2f}"
                   f" mm; plate 8 side {r[0]:.1f} MPa "
                   f"{life(r[0]) / 1e6:.2f}e6, {life(r[0]) / per_year:.1f} y;"
                   f" crown {r[1]:.1f} MPa {life(r[1]) / 1e6:.1f}e6, "
                   f"{life(r[1]) / per_year:.1f} y")

    out += ["", "Reserve"]
    keys = ("common", "double", "planned", "power")
    out.append("U terms " + " ".join(
        f"{design('unavailability_' + k):.5f}" for k in keys)
        + f"; {design('outage_hours_generation')} h/year")
    B, u = design("backup_volume"), design("manifold_cylinder_gas")
    out += [f"24 h x mean {24 * mean:.1f}; 12 h x surge {12 * surge:.1f}; "
            f"cylinders {B / u:.2f}",
            f"lasts {B / mean:.1f}, {B / surge:.1f}, {B / (surge - C):.1f} h"]
    table("ch45-reserve.csv", ["hours", "day", "surge", "onetrain"],
          [[t] + [round(max(0, B - q * t), 1) for q in (mean, surge, surge - C)]
           for t in sorted([*range(0, 33), B / surge, B / mean])])
    need = {c: site(c)["P"] / 1e5 + design("pipeline_set_pressure")
            + design("pipeline_regulator_drop") for c in ("herat", "kabul")}
    t42 = site("herat")["T"]
    one = design("oxygen_tank_volume") / 1.01325 * T0 / t42      # Nm3/bar
    k2, n = 2 / 7, n_feed(C)
    for (label, *_, tank), c in zip(openings()[1:], need):
        z = design("oxygen_tank_stop") / tank * 1e5
        w = n * R * t42 / k2 * (z**k2 - 1) / CHOICE["booster_efficiency"] / 1000
        out.append(f"{label}: tank of the train {tank / 1e5:.2f} bar, needed "
                   f"{need[c]:.2f}, holds {tank / 1e5 - need[c] + design('pipeline_set_pressure'):.2f} "
                   f"gauge; booster ratio {z:.2f}, {w:.2f} kW")
    on = design("oxygen_tank_start")
    out.append(f"delivery tank: {one:.3f} Nm3 per bar; from {on} bar "
               f"{one * (on - need['herat']):.2f} Nm3; event ends at "
               f"{on - gas / one:.2f} bar; least volume "
               f"{tank_volume(gas, on, need['herat'], t42):.2f} m3")
    back = peak * design("plant_restart_time") / 60
    held = tank_gas(design("oxygen_tank_volume"), on, need["herat"], t42)
    out.append(f"restart after a grid cut: {back:.2f} Nm3, least volume "
               f"{tank_volume(back, on, need['herat'], t42):.2f} m3; the tank "
               f"holds the peak for {60 * held / peak:.1f} min, cooling "
               f"{design('oxygen_tank_time_cooling')}, no heat "
               f"{design('oxygen_tank_time_adiabatic')}; first tank "
               f"{design('first_tank_time_peak')} min; after the event "
               f"{60 * (held - gas) / peak:.1f} min")
    win = mean * design("plant_restart_time") / (C - mean)
    out.append(f"one train wins the gas of a restart back in {win:.0f} min "
               f"at the mean flow (published {design('oxygen_tank_refill_time')}"
               f"), in {back / (C - peak):.1f} h at the design peak")

    out += ["", "Kabul, the same machine",
            f"{'':22}{'Herat':>9}{'Kabul':>9}{'ratio':>8}"]
    k = place("kabul", V)
    cyc = cycles()
    gain = cyc["kabul, same gauge"]["recovery"] / cyc["herat"]["recovery"]
    for key in ("beta", "air", "product", "ratio"):
        out.append(f"{key:22}{h[key]:9.3f}{k[key]:9.3f}{k[key] / h[key]:8.4f}")
    best = k["product"] * gain
    summer = demand.nm3h(demand.summary(False, 10)["peak"])
    m = place("kabul", F * k["beta"])
    plain = C * own / m["plate"]
    out += [f"missing to basis {peak - k['product']:.2f}; two trains "
            f"{2 * k['product']:.1f} against {surge}",
            f"summer basis after 10 years {summer:.2f}: margin "
            f"{k['product'] / summer - 1:.3f}",
            f"free air needed {F * k['beta']:.1f}; plate {m['plate']:.1f}, "
            f"with the gain {gain:.4f} {m['plate'] / gain:.1f}; plate "
            f"{own:.0f} gives {plain:.1f}, with the gain {plain * gain:.1f}",
            f"really sucked {plate(m['beta'] * F, site('kabul')['P'], 0):.1f}, "
            f"measured from "
            f"{plate(m['beta'] * F, site('kabul')['P'], 0) / .98355:.1f}",
            f"power of the needed plates {h['kw']:.1f} {m['kw']:.1f} kW, x "
            f"{m['kw'] / h['kw']:.4f}; shaft Kabul "
            f"{(m['kw'] - CHOICE['fan']) * design('motor_efficiency'):.1f} of "
            f"{design('kabul_motor_limit')} kW; ratio {m['ratio']:.3f}, "
            f"bracket {m['ratio']**(2 / 7) - 1:.4f}"]
    eng = [power_site.engine_factor(constant(f"elevation_{c}"),
                                    design(f"site_{c}_temperature_hot"))
           for c in ("herat", "kabul")]
    low = {c: cyc[c]["high"] - cyc[c]["low"] for c in cyc}
    sets = [engine_limit(design("compressor_power_rated"), eng[0]),
            engine_limit(m["kw"], eng[1])]
    out += [f"engine factor {eng[0]:.4f} {eng[1]:.4f}; generator limit "
            f"{sets[0]:.1f} {sets[1]:.1f} kVA, x {sets[1] / sets[0]:.3f}; "
            f"start limit {start_limit():.0f}; load of the engine "
            f"{sets[0] / design('generator_size'):.3f} "
            f"{sets[1] / design('kabul_generator_size'):.3f}; "
            f"sizes {design('generator_size')} "
            f"{design('kabul_generator_size')}",
            f"pressure swing same gauge x "
            f"{low['kabul, same gauge'] / low['herat']:.4f}, same absolute x "
            f"{low['kabul, same absolute'] / low['herat']:.4f}, life x "
            f"{(low['kabul, same absolute'] / low['herat'])**-5:.3f} (slope "
            f"5)"]
    winter = {c: free_air(site(c)["P"], design(f"site_{c}_temperature_cold")
                          + T0, 0.0) for c in ("herat", "kabul")}
    out.append(f"cold day beta {winter['herat']:.4f} {winter['kabul']:.4f}; "
               f"air of the same machine {V / winter['herat']:.1f} "
               f"{V / winter['kabul']:.1f} Nm3/h")
    rows = []
    for t in range(-20, 47, 2):
        rows.append([t] + [round(V / free_air(site(c)["P"], t + T0,
                           min(site(c)["p_w"], 1000 * outdoor.psat(t))) / feed(1), 2)
                           for c in ("herat", "kabul")])
    table("ch45-product.csv", ["t", "herat", "kabul"], rows)

    wet = constant("airway_water_pressure") * 133.322
    PH, PK = site("herat")["P"], site("kabul")["P"]
    inhaled = CHOICE["inhaled_flow"] * PH / P0
    out.append(f"the same patient in Kabul: airways {wet / 1000:.2f} kPa, "
               f"r {(PH - wet) / (PK - wet):.4f}, volume {PK / PH:.4f}, "
               f"inhaled in Herat {inhaled:.1f} reference L/min")
    for flow in (6, 15):
        q = bedside_ratio(flow, inhaled)
        out.append(f"  {flow} L/min in Herat: x {q:.3f}; basis {peak * q:.1f},"
                   f" outbreak {surge * q:.1f} Nm3/h; plate for that basis "
                   f"{m['plate'] * peak * q / C:.0f} m3/h")
    table("ch45-bedside.csv", ["flow", "ratio"],
          [[q, round(bedside_ratio(q, inhaled), 4)] for q in range(4, 21)])
    out.append("earthquake, bed vessel: teaching value 0.4 g, bolt "
               f"{bolt_pull(.4):.1f} kN; deep anchor " + ", ".join(
                   f"{c} {a:.3f} g {bolt_pull(a):.1f} kN" for c, a in (
                       (c, quake_ratio(constant(f"vessel31_ss_{c}"),
                                       constant(f"vessel31_soil_{c}"), 2.5))
                       for c in ("herat", "kabul"))))

    out += ["", "Factory test"]
    f = site("factory")
    bf = free_air(**{"P": f["P"], "T": f["T"], "p_w": 0.0})
    out.append(f"beta factory {bf:.4f}")
    ut = CHOICE["test_uncertainty"]
    for c, vol in (("herat", V), ("kabul", F * k["beta"])):
        b = free_air(*site(c).values())
        out.append(f"{c}: suction {vol:.0f} m3/h gives {vol / bf:.0f} Nm3/h "
                   f"in the factory; if all is used product {C * b / bf:.1f}")
    out.append(f"feed of the bed 15 to 45 C: recovery 0.577 to 0.632, "
               f"{100 * math.log(.632 / .577) / 30:.2f} % per K")
    out.append(f"accept from {C / (1 - 1.645 * ut):.2f} for 35, "
               f"{peak / (1 - 1.645 * ut):.2f} for {peak}")
    out.append(f"a Herat train that shows 40 in the factory without throttle:"
               f" {40 * bf / h['beta']:.1f} in Herat, "
               f"{40 * bf / k['beta']:.1f} in Kabul")

    out += ["", "Alternatives (Herat, mean flow of the design day)"]
    c3 = CAPACITY_ALT
    for n, c in ((1, C), (2, C), (TRAINS_ALT, c3)):
        a = missing(n, c, mean)
        b = missing(n, c, peak)
        out.append(f"{n} x {c:.0f}: no train {a[0]:.1f} h; below mean "
                   f"{a[1]:.1f} h, {a[2]:.0f} Nm3; below peak {b[1]:.1f} h; "
                   f"installed {n * c:.0f}, surge margin "
                   f"{n * c / surge - 1:+.3f}, Kabul "
                   f"{n * c * k['product'] / C / surge - 1:+.3f}")
    for n in (2, 3):
        out.append(f"chance of {n} trains ready ... 0: " + " ".join(
            f"{p:.5f}" for p, _ in reversed(states(n))))
    fail = 8760 / (design("train_mtbf") + design("train_mttr"))
    out += [f"repairs a year {2 * fail:.1f} and {3 * fail:.1f}; beds 4 and 6; "
            f"zeolite {2 * C * design('bed_size_factor'):.0f} and "
            f"{3 * c3 * design('bed_size_factor'):.0f} kg",
            f"cost of 3 x 20 over 2 x 35: {cost_ratio(3, c3, 2, C):.3f}"]
    rows = []
    for i in range(30, 111, 5):
        x = i / 100
        rows.append([i] + [round(v, 1) for v in
                           (C * x, 2 * C * x, 2 * c3 * x, 3 * c3 * x)])
    table("ch45-share.csv", ["share", "one35", "two35", "two20", "three20"],
          rows)
    out.append(f"least share of the rated flow: one of 35 for the peak "
               f"{peak / C:.3f}, two of 20 {peak / 40:.3f}; surge "
               f"{surge / 70:.3f}, {surge / 60:.3f}; mean {mean / C:.3f}")
    x = CHOICE["pessimistic_product"] / C
    days = design("demand_outbreak_duration")
    out += [f"pessimistic share {x:.3f}: one train of 35 lacks "
            f"{peak - C * x:.2f} Nm3/h, in one repair of 48 h "
            f"{48 * (peak - C * x):.0f} Nm3; two give {2 * C * x:.1f}",
            f"  three of 20 give {60 * x:.1f}, lack {surge - 60 * x:.2f}, in "
            f"{days} days {24 * days * (surge - 60 * x):.0f} Nm3; two of 20 "
            f"give {40 * x:.1f}"]
    t_out = 24 * days
    out += [f"outbreak, one train out for 48 h, rated: two of 35 lack "
            f"{48 * (surge - C):.0f}, three of 20 {48 * (surge - 40):.0f} Nm3;"
            f" share {x:.3f}: {48 * (surge - C * x):.0f}, "
            f"{48 * (surge - 40 * x):.0f}",
            f"chance of a failure in the outbreak: two trains "
            f"{1 - math.exp(-2 * t_out / design('train_mtbf')):.2f}, three "
            f"{1 - math.exp(-3 * t_out / design('train_mtbf')):.2f}",
            f"cost of oxygen (USD/Nm3): plant {design('cost_plant_unit')}, "
            f"liquid {design('cost_liquid_unit')}, cylinders "
            f"{design('cost_cylinder_unit')}; liquid without "
            f"our added road {design('cost_liquid_unit_delivered')}; all payments "
            f"{design('cost_plant_lcc')} over "
            f"{design('cost_oxygen_discounted')} Nm3"]
    least = V / feed(peak)
    out.append(f"the Herat machine meets {peak} in Kabul below "
               f"{least * T0 * (site('kabul')['P'] - site('kabul')['p_w']) / P0 - T0:.1f} C")
    clinic = feed(24) * k["beta"]
    a50 = math.pi * .25 / 4
    out += ["", "Examples",
            f"clinic, Kabul: free air {clinic:.1f}, plate "
            f"{place('kabul', clinic)['plate']:.1f}, "
            f"{place('kabul', clinic)['kw']:.1f} kW; bed 0.50 m: area {a50:.4f}, zeolite "
            f"{a50 * 1.2 * design('bed_bulk_density'):.1f} kg, N2 used "
            f"{design('bed_nitrogen_used') * 24 / 35 * (.6 / .5)**2:.3f}",
            f"psi .40: free air {F * .45 / .40 * k['beta']:.1f}, plate "
            f"{m['plate'] * .45 / .40:.1f}, {m['kw'] * .45 / .40:.1f} kW, "
            f"shaft {(m['kw'] * 1.125 - CHOICE['fan']) * design('motor_efficiency'):.1f}; D "
            f"{math.sqrt(4 * n_feed(F * .45 / .40) / g / math.pi):.3f}",
            f"20 Nm3/h train in Kabul: suction {feed(20) * k['beta']:.0f}"]
    out += ["", "Exercises",
            f"1 beds: basis with 15 intensive care, 40 surgery "
            f"{basis({'intensive care': 15, 'surgery': 40}):.2f}",
            f"2 clinic 24 Nm3/h: F {feed(24):.1f}, suction Herat "
            f"{feed(24) * h['beta']:.0f}, Kabul {feed(24) * k['beta']:.0f}, "
            f"D {math.sqrt(4 * feed(24) * MOL / 3600 / g / math.pi):.3f}",
            f"3 psi .40: F {feed(C) * .45 / .40:.1f}, suction Kabul "
            f"{feed(C) * .45 / .40 * k['beta']:.0f}",
            f"4 7 mm side {stress_range(7, 2.5):.2f} MPa; swing 10 % less: "
            f"{life(.9 * stress_range(7, 2.5)) / per_year:.2f} y, crown "
            f"{life(.9 * stress_range(7, 2.0)) / per_year:.2f}",
            f"5 delay 24 h: {36 * mean:.0f} Nm3, "
            f"{math.ceil(36 * mean / u)} cylinders",
            f"6 beta 0.05: U {design('unavailability_common') / 2 + (.95 * .0234375)**2 + design('unavailability_planned') + .001:.5f}",
            f"7 test 37.0, u 1 %: lower {37 * (1 - 1.645 * .01):.2f}",
            f"8 Kabul 40 C: beta {free_air(site('kabul')['P'], 313.15, 1080):.4f}, "
            f"product {V / free_air(site('kabul')['P'], 313.15, 1080) / feed(1):.2f}"]
    out = [x for line in out for x in (textwrap.wrap(
        line, 78, subsequent_indent="    ") or [""])]
    write_output(__file__, "chain", out)

    note = "one train of the project, hot design day, recovery 0.45"
    publish("ch45", {
        key: {"value": round(v, d), "unit": u, "note": n, "tag": "computed",
              "source": "companion/ch45/chain45.py", "retrieved":
              "2026-12-25"} for key, v, u, d, n in (
            ("free_air_kabul", F * k["beta"], "m3/h", 0,
             "V = F beta, outdoor air that must REACH the beds; " + note),
            ("compressor_plate_kabul", m["plate"], "m3/h", 0,
             "the same with filter, leaks and tolerance of the plate, "
             "without the recovery gain of Ch 29; " + note),
            ("product_herat_beds_air_kabul", k["product"], "Nm3/h", 1,
             "35 beta_H/beta_K, no recovery gain; " + note),
            ("compressor_power_kabul", m["kw"], "kW", 1,
             "package at that plate, 7.5 bar gauge; " + note))})


if __name__ == "__main__":
    main()
