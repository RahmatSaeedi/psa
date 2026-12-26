"""Process design of the plant: capacity, beds, cycle, balance, backup.

    python companion/design/process.py

A textbook example, not an approved design. Order of the calculation:

 1. capacity    demand -> one train carries the peak; two equal trains
 2. recovery    the simulator, reduced by three reasoned factors
 3. feed        F = y_P P / (y_F psi)
 4. bed         area from the feed that 1 m2 of bed takes, then rounded;
                checks: lifting, pressure drop, nitrogen capacity
 5. balance     N2, O2, Ar and water of one train
 6. backup      availability of the trains, then the stored volume

Gas volumes are dry, 0 C, 101.325 kPa (Nm3). Pressures are absolute.
Subscripts: F feed, P product, W waste, H and L high and low pressure.
"""
from __future__ import annotations

import json
import math
import os
import sys
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402
from ch06.gasflow import ergun, lift_velocity, viscosity  # noqa: E402
from design import demand, outdoor  # noqa: E402
from psa.parameters import (AIR, LILSX, MOL_PER_NM3,  # noqa: E402
                            Cycle, R)
from psa.physics import equilibrium  # noqa: E402

TODAY = "2026-12-25"
BASE = Cycle()                 # the base case of the simulator (Ch 17)
M_WATER = constant("molar_mass_water") / 1000             # kg/mol
M_AIR = constant("molar_mass_dry_air")                    # kg/mol
HOURS = 8760                   # h in a year

# ---- choices (assumed, chosen for teaching) ------------------------------
# [start: choices]
TRAINS = 2                     # one on duty, one in reserve (N + 1)
BEDS = 2                       # beds of one train
CAPACITY = 35.0                # Nm3/h of product, one train
PURITY = 0.93                  # mole fraction of O2 in the product
DIAMETER = 0.60                # m, inside; the same vessel for every bed
GUARD = 0.15                   # m, activated alumina below the zeolite
BALLS = 0.15                   # m, inert balls above the zeolite
VOID_BALLS = 0.40              # void fraction of the inert balls
STRAINER_TOP = 0.080           # m, strainer of N2 inside the upper head
TOP_LOST = 0.5                 # part of the top gas that does no purging
AGEING = 0.91                  # water, ageing, uneven flow
FEED_START = 3.4e-5            # mol/(s Pa m2), feed valve, first stage
FEED_FULL_AT = 4.0e5           # Pa, bed pressure at which it opens fully
EQUALISE = 4.5e-5              # mol/(s Pa m2), equalising valve
TIMES = {"t_pr": 7.0, "t_ad": 32.0, "t_eq": 4.0}     # s, half a cycle
# [end: choices]
PLAN = replace(BASE, C_eq=EQUALISE, **TIMES)     # the cycle of the project
RECOVERY = 0.45                # design value; recovery_estimate() backs it
MEASURED, SIMULATED = 31.4, 34.1    # recovery %, Sun et al. 2023, Table 5,
#                                     and companion/psa/validate_sun.py
DEW_POINT = 3.0                # C, pressure dew point after the dryer

MTBF, MTTR = 2000.0, 48.0      # h, one train (assumed)
COMMON = 0.10                  # share of failures that stop both trains
PLANNED = 100.0                # h/year of planned work on each train
GRID_OUT = 0.05                # part of the time without grid power
GENERATOR_FAILS = 0.02         # chance that the generator does not serve
DECIDE, DELIVER, DELAY = 2.0, 10.0, 12.0    # h, cylinders from the supplier
BACKUP_VOLUME = 720.0          # Nm3, chosen; backup() checks it


def table(name):
    path = os.path.join(os.path.dirname(HERE), "psa", "expected", name)
    with open(path, encoding="utf-8") as fh:
        return fh.read().splitlines()


def cycle_pressures():
    """Rows t (s), P_A, P_B, P_tank (Pa) of the simulated base case."""
    rows = [s.split() for s in table("base_pressures.txt")[1:]]
    return [[float(r[0])] + [float(x) * 1e5 for x in r[1:4]] for r in rows]


def simulated(case):
    """Stored result of simulate_cases() for the valves of the project."""
    path = os.path.join(HERE, "expected", "process_cases.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)[case]


# [start: capacity]
def reserve():
    """Product flows (Nm3/h) of the design year against the capacity.

    N trains must carry the hourly peak: N = ceil(V_peak / C). One more
    is the reserve (N + 1). What the duty train cannot give during the
    short event of t_e hours comes from the product tank:
    V = (V_short - C) t_e.
    """
    flow = {k: demand.nm3h(v)
            for k, v in demand.summary(True, demand.YEARS).items()}
    flow["emergency"] = demand.nm3h(demand.emergency())
    flow["needed"] = math.ceil(flow["peak"] / CAPACITY)
    flow["event_gas"] = (max(0.0, flow["short_peak"] - CAPACITY)
                         * demand.EVENT_MINUTES / 60)
    return flow
# [end: capacity]


# [start: volumes]
def volumes():
    """Volumes of one vessel (m3). A 2:1 elliptical head holds pi D^3/24.

    The lower head and the space above the zeolite hold inert balls; the
    upper head too, so that little gas is lost at every blowdown.
    """
    area = math.pi * DIAMETER**2 / 4
    head = math.pi * DIAMETER**3 / 24
    guard = 0.7                 # gas in and between alumina pellets (assumed)
    return {"area": area, "head": head,
            "zeolite": area * BASE.bed.length,
            "guard": area * GUARD,
            "gas_low": VOID_BALLS * head + guard * area * GUARD,
            "gas_top": VOID_BALLS * (head + area * BALLS)}


def top_free(length=STRAINER_TOP):
    """Upper head above the end of the strainer of N2 (m3), without balls.

    The balls come through N2, where the strainer sits afterwards, so they
    can stand no higher than its end, h = D/4 - length above the tangent
    line. Slices pi a^2 (1 - z^2/b^2) of the head, a = D/2, b = D/4:
    V = pi a^2 b (2/3 - x + x^3/3), x = h/b."""
    a, b = DIAMETER / 2, DIAMETER / 4
    x = (b - length) / b
    return math.pi * a**2 * b * (2 / 3 - x + x**3 / 3)
# [end: volumes]


# [start: recovery]
def recovery_estimate():
    """Recovery of a real plant from that of the simulator:

        psi = psi_sim f_model f_dead f_age

    f_model = measured / simulated recovery of the small plant of Sun 2023
    f_dead  = (1 - x_top) / (1 + x_low): gas outside the zeolite.
              x_low = n_low / n_F, extra air per half cycle,
              x_top = TOP_LOST n_top / n_P, product blown away,
              n = V (P1 - P2) / (R T) between equalised and waste pressure
    f_age   = water, ageing and uneven flow (assumed)
    """
    sim, v = read("psa", "recovery"), volumes()
    rows = cycle_pressures()
    drop = rows[0][2] - min(r[2] for r in rows)       # Pa, bed on blowdown
    low, top = (drop * v[k] / (R * BASE.T_feed)
                for k in ("gas_low", "gas_top"))
    half = PLAN.t_cycle / 2
    product = CAPACITY * MOL_PER_NM3 / 3600 * half    # mol per half cycle
    feed = feed_flow(sim) * MOL_PER_NM3 / 3600 * half
    model = MEASURED / SIMULATED
    dead = (1 - TOP_LOST * top / product) / (1 + low / feed)
    return {"simulated": sim, "model": model, "dead": dead, "age": AGEING,
            "low": low, "top": top, "drop": drop,
            "estimate": sim * model * dead * AGEING}


def dead_of_bed(free=0.0):
    """f_dead with the flows of the 0.60 m bed itself.

    The published value takes n_F and n_P of a bed without dead gas that
    makes 35 Nm3/h. The real bed takes F(0.45) and makes 35 WITH the loss;
    without the dead gas it would be n_F - n_low and n_P + TOP_LOST n_top.
    `free` (m3) of the upper head holds no balls: it adds (1 - void) free."""
    r, half = recovery_estimate(), PLAN.t_cycle / 2
    top = r["top"] + (1 - VOID_BALLS) * free * r["drop"] / (R * BASE.T_feed)
    n_f = feed_flow(RECOVERY) * MOL_PER_NM3 / 3600 * half - r["low"]
    n_p = CAPACITY * MOL_PER_NM3 / 3600 * half + TOP_LOST * top
    return (1 - TOP_LOST * top / n_p) / (1 + r["low"] / n_f)


def feed_flow(psi, product=CAPACITY):
    """Dry air (Nm3/h): O2 out = psi x O2 in, F = y_P P / (y_F psi)."""
    return PURITY * product / (AIR[1] * psi)
# [end: recovery]


# [start: bed]
def bed():
    """Diameter, zeolite and checks of one bed.

    1 m2 of bed takes the air flow g_F = g_P r (mol/(s m2)) of the
    simulator, r = mol air / mol product. The needed area is
    A = n_F / g_F, D = sqrt(4 A / pi). Zeolite: m = rho_b A L.
    """
    v = volumes()
    per_area = read("psa", "product_flow") * read("psa", "specific_feed")
    n_feed = feed_flow(RECOVERY) * MOL_PER_NM3 / 3600             # mol/s
    need = math.sqrt(4 * n_feed / per_area / math.pi)
    rho_b = (1 - BASE.bed.eps_b) * LILSX.pellet_density
    mass = rho_b * v["zeolite"]
    return {"feed_per_area": per_area, "diameter_needed": need,
            "bulk_density": rho_b, "mass": mass,
            "size_factor": BEDS * mass / CAPACITY,
            "guard_mass": constant("alumina_bulk_density") * v["guard"]}


def simulated_air():
    """Air (Nm3/h) that the simulator lets into the 0.60 m bed.

    F_sim = g_F A f: g_F flux of the base cycle (fine grid), f = flux of
    the project cycle with the two-stage valve / base cycle, both on the
    fast grid (companion/ch22/variants22.py). feed_flow() is what the
    balance asks for 35 Nm3/h; this is what the bed takes."""
    path = os.path.join(os.path.dirname(HERE), "ch22", "expected",
                        "variants22.json")
    with open(path, encoding="utf-8") as fh:
        flux = json.load(fh)["design"]["feed"]
    factor = flux / simulated("base case")["feed"]
    air = (bed()["feed_per_area"] * volumes()["area"] * factor * 3600
           / MOL_PER_NM3)
    return {"factor": factor, "air": air,
            "product": air * AIR[1] * RECOVERY / PURITY}


def lifting(size=FEED_START, pressure=None):
    """Largest upward velocity against the lifting velocity u_mf.

    A feed valve of size C passes at most G = C P_F (choked,
    mol/(s m2)). In a bed at pressure P this is u = G R T / P, so the
    worst moment is the opening, at the lowest pressure. u_mf is where
    the Ergun gradient equals the weight (1 - eps)(rho_p - rho) g.
    The one-stage valve of the simulator would reach u = u_mf; so the
    valve opens in two stages: FEED_START, then fully at FEED_FULL_AT.
    """
    if pressure is None:
        pressure = cycle_pressures()[0][1]
    u = size * BASE.P_feed * R * BASE.T_feed / pressure
    u_mf = lift_velocity(pressure, BASE.T_feed, LILSX.d_p, BASE.bed.eps_b,
                         LILSX.pellet_density)
    return {"pressure": pressure, "u": u, "u_mf": u_mf, "ratio": u / u_mf}


def velocity_down():
    """Downward flow (m/s) into the empty bed at the first moment of the
    equalisation: u = C_eq P_H R T / P_L (choked). It presses the bed on
    its support; the inert balls spread the jet."""
    p = [r[1] for r in cycle_pressures()]
    return PLAN.C_eq * max(p) * R * BASE.T_feed / min(p)


def pressure_drop(molar_flux, pressure):
    """Ergun over the zeolite (Pa), at the feed velocity everywhere."""
    u = molar_flux * R * BASE.T_feed / pressure
    rho = pressure * M_AIR / (R * BASE.T_feed)
    viscous, inertial = ergun(u, rho, viscosity(BASE.T_feed), LILSX.d_p,
                              BASE.bed.eps_b)
    return (viscous + inertial) * BASE.bed.length


def drops():
    """During adsorption (mean feed, highest pressure) and at the opening
    of the two stages of the feed valve (choked flow): upper bound."""
    area = volumes()["area"]
    half = PLAN.t_cycle / 2
    flux = (feed_flow(RECOVERY) * MOL_PER_NM3 / 3600 / area
            * half / (half - PLAN.t_eq))
    high = max(r[1] for r in cycle_pressures())
    return {"adsorption": pressure_drop(flux, high),
            "pressurise": max(
                pressure_drop(FEED_START * BASE.P_feed,
                              lifting()["pressure"]),
                pressure_drop(BASE.C_feed * BASE.P_feed, FEED_FULL_AT))}


def nitrogen_check():
    """Nitrogen held per kg in one half cycle against what the zeolite can
    hold: equilibrium swing at the feed temperature plus gas in the voids.

        need  = (n_N,F - n_N,P) t_half / m
        swing = q*(P_H, air) - q*(P_L, waste) + eps_t dp_N / (rho_b R T)
    """
    b, m = bed(), balance()
    held = (m["feed"][0] - m["product"][0]) * MOL_PER_NM3 / 3600
    need = held * PLAN.t_cycle / 2 / b["mass"]
    rows = cycle_pressures()
    y_w = m["waste"] / m["waste"].sum()
    high = AIR * max(r[1] for r in rows)
    low = y_w * min(r[1] for r in rows)
    q = [equilibrium(LILSX, p[:, None], BASE.T_feed)[0, 0]
         for p in (high, low)]
    eps = BASE.bed.eps_b + (1 - BASE.bed.eps_b) * LILSX.eps_p
    gas = eps * (high[0] - low[0]) / (b["bulk_density"] * R * BASE.T_feed)
    return {"need": need, "swing": q[0] - q[1] + gas,
            "used": need / (q[0] - q[1] + gas)}
# [end: bed]


# [start: balance]
def balance():
    """N2, O2, Ar of one train at full load, Nm3/h: waste = feed - product.
    Argon keeps the Ar/O2 ratio of the simulated product."""
    feed = feed_flow(RECOVERY) * AIR
    argon = read("psa", "argon_in_product")
    product = CAPACITY * np.array([1 - PURITY - argon, PURITY, argon])
    return {"feed": feed, "product": product, "waste": feed - product}


def water(p_w, p_air):
    """Water (kg/h) of one train: with the intake air, in the dried feed
    (saturated at the pressure dew point) and removed as condensate.
    Water per dry air: w = p_w / (P - p_w), mole per mole."""
    dry = feed_flow(RECOVERY) * MOL_PER_NM3 * M_WATER     # kg/h if w = 1
    line = (BASE.P_feed + BASE.P_extra) / 1000            # kPa
    p_s = outdoor.psat(DEW_POINT)
    inlet = dry * p_w / (p_air - p_w)
    beds = dry * p_s / (line - p_s)
    return {"intake": inlet, "beds": beds, "condensate": inlet - beds}
# [end: balance]


# [start: availability]
def availability():
    """Part of the time in which one train can serve the hospital.

        U1 = MTTR / (MTBF + MTTR)         one train under repair
        U  = beta U1                      one cause stops both
           + ((1 - beta) U1)^2            two separate failures
           + 2 (t_p / 8760) U1            failure during planned work
           + u_grid u_gen                 no electricity
        A  = 1 - U      (small terms add; products are left out)
    """
    u1 = MTTR / (MTBF + MTTR)
    parts = {"common": COMMON * u1, "double": ((1 - COMMON) * u1)**2,
             "planned": 2 * PLANNED / HOURS * u1,
             "power": GRID_OUT * GENERATOR_FAILS}
    return {"one": 1 - u1 - PLANNED / HOURS, "both": (1 - u1)**2,
            "parts": parts, "plant": 1 - sum(parts.values())}
# [end: availability]


# [start: backup]
def backup():
    """Stored gas (Nm3) needed when no train runs.

    Ordinary days: until cylinders arrive even with a closed road,
    t = decide + deliver + delay. Outbreak: decide + deliver, at the
    higher mean flow. V = max(V_day t_day, V_out t_out), rounded up.
    """
    f = reserve()
    day, out = DECIDE + DELIVER + DELAY, DECIDE + DELIVER
    needs = f["average"] * day, f["emergency"] * out
    return {"day": day, "outbreak": out, "needs": needs,
            "lasts_day": BACKUP_VOLUME / f["average"],
            "lasts_outbreak": BACKUP_VOLUME / f["emergency"],
            "lasts_one_train": BACKUP_VOLUME / (f["emergency"] - CAPACITY)}
# [end: backup]


def rows():
    """(key, value, unit, digits, formula or meaning)."""
    f, v, b, m = reserve(), volumes(), bed(), balance()
    full = lifting(BASE.C_feed, FEED_FULL_AT)
    one, soft = simulated("project, feed full"), simulated(
        "project, feed soft")
    site, base = simulated("the last in Herat"), simulated("base case")
    lift, dp, n2, rec = lifting(), drops(), nitrogen_check(), \
        recovery_estimate()
    a, back, sim = availability(), backup(), simulated_air()
    herat = outdoor.conditions("herat")
    hot = water(herat["water_pressure_hot"], herat["pressure_standard"])
    wet = water(herat["water_pressure_wet"], herat["pressure_standard"])
    ps = cycle_pressures()
    half, per_year = PLAN.t_cycle / 2, HOURS * 3600 / PLAN.t_cycle
    beds = TRAINS * BEDS
    out = [
        ("plant_capacity", TRAINS * CAPACITY, "Nm3/h", 1,
         "trains x capacity of one train; both running"),
        ("plant_trains_needed", f["needed"], "", 0,
         "N = ceil(peak / train capacity); the plant has N + 1"),
        ("plant_load_average", f["average"] / CAPACITY, "", 3,
         "design-day mean / capacity of the duty train"),
        ("plant_load_peak", f["peak"] / CAPACITY, "", 3,
         "design peak / capacity of the duty train"),
        ("plant_load_emergency", f["emergency"] / (TRAINS * CAPACITY), "",
         3, "outbreak mean / capacity of both trains; no reserve left"),
        ("plant_event_tank_gas", f["event_gas"], "Nm3", 2,
         "(short peak - train capacity) x event time; from the tank"),
        ("plant_beds", beds, "", 0, "trains x beds per train"),
        ("recovery_factor_model", rec["model"], "", 3,
         "measured / simulated recovery, Sun et al. 2023: 31.4 / 34.1"),
        ("recovery_factor_dead_gas", rec["dead"], "", 3,
         "(1 - x_top)/(1 + x_low), gas in heads and guard layer"),
        ("recovery_factor_dead_gas_bed", dead_of_bed(), "", 3,
         "the same with the flows of the 0.60 m bed itself; sensitivity "
         "only, the design keeps recovery_factor_dead_gas"),
        ("recovery_factor_dead_gas_filled", dead_of_bed(top_free()), "", 3,
         "flows of the bed, and no balls above the end of the strainer of "
         "N2: the vessel as it can be filled"),
        ("recovery_estimate", rec["estimate"], "", 3,
         "psi_sim f_model f_dead f_age; the design value is rounded"),
        ("feed_flow", feed_flow(RECOVERY), "Nm3/h", 1,
         "F = y_P P / (y_F psi), dry air to one train at full load"),
        ("feed_flow_molar", feed_flow(RECOVERY) * MOL_PER_NM3 / 3600,
         "mol/s", 3, "the same flow in moles"),
        ("feed_flow_simulated", sim["air"], "Nm3/h", 1,
         "g_F A f: air that the simulator lets into the 0.60 m bed in the "
         "project cycle, f = 0.979 of the base cycle; feed_flow is what "
         "the balance asks for"),
        ("feed_product_simulated", sim["product"], "Nm3/h", 1,
         "F_sim y_F psi/y_P: product with that air and recovery 0.45, sea "
         "level"),
        ("feed_air_factor", feed_flow(RECOVERY) / CAPACITY, "", 2,
         "F / P, Nm3 of dry air per Nm3 of product"),
        ("feed_free_air_herat_hot",
         feed_flow(RECOVERY) * herat["free_air_hot"], "m3/h", 0,
         "F x outdoor m3 per Nm3; one train, hot day in Herat"),
        ("bed_diameter_needed", b["diameter_needed"], "m", 3,
         "D = sqrt(4 n_F / (pi g_F)), g_F from the simulator"),
        ("bed_diameter_needed_site", b["diameter_needed"]
         * math.sqrt(base["feed"] / site["feed"]), "m", 3,
         "D x sqrt(g_F,base / g_F), small feed valve, Herat pressure"),
        ("bed_area", v["area"], "m2", 4, "A = pi D^2 / 4"),
        ("bed_zeolite_volume", v["zeolite"], "m3", 4, "V = A L"),
        ("bed_bulk_density", b["bulk_density"], "kg/m3", 1,
         "rho_b = (1 - eps_b) rho_p"),
        ("bed_zeolite_mass", b["mass"], "kg", 1, "m = rho_b A L, one bed"),
        ("plant_zeolite_mass", beds * b["mass"], "kg", 0,
         "m x beds of the plant"),
        ("bed_size_factor", b["size_factor"], "kg h/Nm3", 2,
         "zeolite of one train / its capacity"),
        ("bed_guard_mass", b["guard_mass"], "kg", 1,
         "alumina of one bed, bulk density x A x height"),
        ("vessel_shell_length", GUARD + BASE.bed.length + BALLS, "m", 3,
         "cylindrical part: guard layer + zeolite + inert balls"),
        ("vessel_volume", v["area"] * (GUARD + BASE.bed.length + BALLS)
         + 2 * v["head"], "m3", 4,
         "A x shell length + 2 heads of pi D^3 / 24 (2:1 elliptical)"),
        ("bed_velocity_up_max", lift["u"], "m/s", 3,
         "u = C P_F R T / P when the feed valve opens, superficial; P of "
         "the sea-level base case"),
        ("bed_lift_velocity", lift["u_mf"], "m/s", 3,
         "Ergun gradient = weight of the bed, same pressure"),
        ("bed_lift_ratio", lift["ratio"], "", 3,
         "u / u_mf at opening; allowed up to fluidization_margin"),
        ("bed_lift_ratio_full", full["ratio"], "", 3,
         "the same when the second stage opens the valve fully"),
        ("bed_lift_ratio_one_stage", lifting(BASE.C_feed)["ratio"], "", 3,
         "the same if the valve opened fully at once: NOT allowed"),
        ("bed_lift_ratio_equalise", max(r["lift"]["equalise"] for r in (
            one, soft, site)), "", 3,
         "largest u / u_mf while equalising, from the simulator"),
        ("recovery_simulated_project", one["recovery"], "", 3,
         "simulator with the project cycle, fast grid; base case 0.594"),
        ("bed_velocity_down_max", velocity_down(), "m/s", 3,
         "u = C_eq P_H R T / P_L, start of equalisation, downwards"),
        ("feed_valve_start_flow", FEED_START * BASE.P_feed * v["area"],
         "mol/s", 2, "C P_F A, choked, first stage, one bed"),
        ("feed_valve_full_flow", BASE.C_feed * BASE.P_feed * v["area"],
         "mol/s", 2, "C P_F A, choked, fully open, one bed"),
        ("bed_pressure_drop", dp["adsorption"] / 1e5, "bar", 4,
         "Ergun x L, adsorption at full load"),
        ("bed_pressure_drop_max", dp["pressurise"] / 1e5, "bar", 4,
         "Ergun x L, choked feed valve; upper bound"),
        ("bed_nitrogen_needed", n2["need"], "mol/kg", 3,
         "(n_N,F - n_N,P) t_half / m"),
        ("bed_nitrogen_swing", n2["swing"], "mol/kg", 3,
         "equilibrium swing + void gas, isothermal"),
        ("bed_nitrogen_used", n2["used"], "", 3, "needed / swing"),
        ("cycle_time", PLAN.t_cycle, "s", 0, "2 (t_pr + t_ad + t_eq)"),
        ("cycle_half_time", half, "s", 0, "t_pr + t_ad + t_eq"),
        ("cycles_per_year", per_year, "1/year", 0,
         "8760 x 3600 / t_cycle, a train that never stops"),
        ("cycles_in_life", per_year * demand.YEARS, "", 0,
         "cycles per year x 10 years, never stopped: upper bound"),
        ("cycle_pressure_low", min(r[1] for r in ps) / 1e5, "bar", 3,
         "lowest mean bed pressure, absolute, simulated at sea level"),
        ("cycle_pressure_high", max(r[1] for r in ps) / 1e5, "bar", 3,
         "highest mean bed pressure, absolute, simulated"),
        ("product_pressure_min", one["tank"] / 1e5, "bar", 2,
         "lowest tank pressure, absolute, sea level, large feed valve"),
        ("product_pressure_min_herat", site["tank"] / 1e5, "bar", 2,
         "the same in Herat with the small feed valve only: lower bound"),
        ("equalise_valve_flow", EQUALISE * BASE.P_feed * v["area"],
         "mol/s", 2, "C P A, choked, first moment, upper bound"),
    ]
    for stream in ("feed", "product", "waste"):
        for gas, x in zip(("n2", "o2", "ar"), m[stream]):
            out.append((f"balance_{stream}_{gas}", x, "Nm3/h", 2, {
                "feed": "y_i,air F", "product": "y_i,P P",
                "waste": "feed - product"}[stream] + ", one train"))
    out += [
        ("balance_waste_flow", m["waste"].sum(), "Nm3/h", 1,
         "F - P, dry, one train"),
        ("balance_waste_o2_fraction", m["waste"][1] / m["waste"].sum(), "",
         4, "O2 in the waste / dry waste"),
        ("water_intake_hot", hot["intake"], "kg/h", 2,
         "F p_w/(P - p_w) M_w, one train, hot day in Herat"),
        ("water_intake_wet", wet["intake"], "kg/h", 2,
         "the same in the wet case of Herat"),
        ("water_to_beds", hot["beds"], "kg/h", 3,
         "F p_s/(P - p_s) M_w at the dryer dew point, 6.5 bar"),
        ("water_condensate_hot", hot["condensate"], "kg/h", 2,
         "intake - to beds, hot day"),
        ("water_condensate_wet", wet["condensate"], "kg/h", 2,
         "intake - to beds, wet case"),
        ("availability_one_train", a["one"], "", 4,
         "1 - MTTR/(MTBF + MTTR) - t_p/8760"),
        ("availability_generation", a["plant"], "", 5,
         "1 - U, at least one train runs with power"),
        ("outage_hours_generation", (1 - a["plant"]) * HOURS, "h/year", 1,
         "U x 8760: hours on stored gas"),
        ("backup_duration_day", back["lasts_day"], "h", 1,
         "backup volume / design-day mean, no train runs"),
        ("backup_duration_outbreak", back["lasts_outbreak"], "h", 1,
         "backup volume / outbreak mean, no train runs"),
        ("backup_duration_outbreak_one_train", back["lasts_one_train"], "h",
         1, "backup volume / (outbreak mean - one train)"),
    ]
    out += [(f"unavailability_{k}", x, "", 5, "term of U: " + t)
            for (k, x), t in zip(a["parts"].items(), (
                "beta U1, one cause stops both trains",
                "((1 - beta) U1)^2, two separate failures",
                "2 (t_p/8760) U1, failure during planned work",
                "u_grid u_gen, no electricity"))]
    return out


CHOICES = [
    ("train_count", TRAINS, "", "equal trains: one on duty + one reserve"),
    ("train_beds", BEDS, "", "beds of one train"),
    ("train_capacity", CAPACITY, "Nm3/h", "product of ONE train, 93 % O2"),
    ("product_purity", PURITY, "", "mole fraction of O2, dry"),
    ("recovery_design", RECOVERY, "", "psi, rounded from recovery_estimate"),
    ("recovery_factor_ageing", AGEING, "", "f_age: water, ageing, flow"),
    ("vessel_inner_diameter", DIAMETER, "m", "D, the same for every bed"),
    ("bed_height", BASE.bed.length, "m", "L of the zeolite"),
    ("bed_guard_height", GUARD, "m", "activated alumina at the feed end"),
    ("bed_balls_height", BALLS, "m", "inert balls above the zeolite"),
    ("bed_pellet_diameter", LILSX.d_p, "m", "d_p of the zeolite"),
    ("cycle_pressurise_time", PLAN.t_pr, "s", "t_pr"),
    ("cycle_adsorb_time", PLAN.t_ad, "s", "t_ad"),
    ("cycle_equalise_time", PLAN.t_eq, "s", "t_eq"),
    ("feed_pressure", BASE.P_feed / 1e5, "bar", "receiver, absolute"),
    ("feed_valve_full_at", FEED_FULL_AT / 1e5, "bar",
     "bed pressure (absolute) at which the feed valve opens fully"),
    ("feed_temperature", BASE.T_feed - 273.15, "C", "air to the beds"),
    ("feed_pressure_dew_point", DEW_POINT, "C", "air after the dryer"),
    ("train_mtbf", MTBF, "h", "mean time between failures of one train"),
    ("train_mttr", MTTR, "h", "mean time to repair of one train"),
    ("train_common_cause", COMMON, "", "beta: failures that stop both"),
    ("train_planned_hours", PLANNED, "h/year", "t_p, planned work"),
    ("grid_outage_fraction", GRID_OUT, "", "u_grid, time without grid"),
    ("generator_failure", GENERATOR_FAILS, "", "u_gen, chance it fails"),
    ("backup_time_decide", DECIDE, "h", "to notice and to order"),
    ("backup_time_deliver", DELIVER, "h", "normal delivery of cylinders"),
    ("backup_time_delay", DELAY, "h", "closed road or closed supplier"),
    ("backup_duration_required", DECIDE + DELIVER + DELAY, "h",
     "decide + deliver + delay"),
    ("backup_volume", BACKUP_VOLUME, "Nm3",
     "max(24 h x design mean, 12 h x outbreak mean), rounded up"),
]


def chapter(key):
    """Owner chapter of a key of this module."""
    late = ("train_", "plant_", "availability", "unavailability", "outage",
            "backup", "grid_", "generator_")
    if key == "plant_zeolite_mass":
        return 22
    return 23 if key.startswith(late) else 22


def records():
    """Records for bookdata.publish; the note begins with the formula."""
    out = {}
    for key, value, unit, note in CHOICES:
        out[key] = {"value": round(value, 6), "unit": unit, "note": note,
                    "tag": "assumed", "retrieved": TODAY, "source":
                    "chosen for teaching (companion/design/process.py)"}
    for key, value, unit, digits, note in rows():
        value = float(value)
        out[key] = {"value": round(value, digits) if digits else round(value),
                    "unit": unit, "note": note, "tag": "computed",
                    "source": "companion/design/process.py; illustrative, "
                    "with assumed inputs", "retrieved": TODAY}
    return out


def report():
    lines = ["Process design, one train at full load unless stated"]
    for key, r in records().items():
        mark = "*" if r["tag"] == "assumed" else " "
        lines.append(f"{key:36}{r['value']:>12.10g}{mark} {r['unit']}")
    return lines + ["* chosen for teaching"]


# ---- the simulator with the valve and the site of the project ------------
PROJECT = {"C_eq": EQUALISE, **TIMES}
CASES = {                      # changes of the base case, SI units
    "base case": {},
    "project, feed full": PROJECT,
    "project, feed soft": {**PROJECT, "C_feed": FEED_START},
    "the last in Herat": {**PROJECT, "C_feed": FEED_START,
                          "P_waste": 90093.0},
}


def simulate_case(name):
    """One case on the fast grid. The two-stage valve of the project lies
    between "feed full" (one large stage) and "feed soft" (one small
    stage), because the simulator has one size per valve. Then one more
    half cycle in which the
    pressure gradient of every cell with upward flow is compared with the
    weight of the bed (1 - eps)(rho_p - rho) g."""
    from psa.cycle import FAST, Plant, simulate
    cy = replace(BASE, purity=PURITY, **CASES[name])
    r = simulate(cy, halves=60)
    seen = dict.fromkeys(("pressurise", "adsorb", "equalise"), 0.0)

    class Watch(Plant):
        def run_step(self, step, *args, **kw):
            self.now = step
            super().run_step(step, *args, **kw)

        def watch(self, log, trace):
            super().watch(log, trace)
            c, n = self.col, self.N
            ct = c.c.sum(0)
            inner = np.r_[1:n, n + 1:2 * n]    # no face between the beds
            u = np.append(c.J[:n - 1], -c.J[n:]) / ct[inner]
            rho = c.c[:, inner].T @ np.array([28.0134, 31.9988, 39.948]) / 1e3
            temp = c.T[inner]
            a, b = ergun(1.0, rho, 1.84e-5 * (temp / 298.15)**0.7,
                         LILSX.d_p, cy.bed.eps_b)
            weight = ((1 - cy.bed.eps_b) * (LILSX.pellet_density - rho)
                      * constant("standard_gravity"))
            u_mf = (-a + np.sqrt(a * a + 4 * b * weight)) / (2 * b)
            if log["t"] > 0.1:          # the flow of the step before is gone
                seen[self.now] = max(seen[self.now], (u / u_mf).max())

    plant = Watch(cy, FAST)
    plant.set_state(r.state)
    trace = []
    plant.half(trace)
    return {"case": name, "recovery": r.recovery, "product": r.product,
            "feed": r.feed, "argon": r.Ar, "u_up": r.u_up,
            "u_down": r.u_down, "lift": {k: float(x) for k, x in seen.items()},
            "start": r.trace[0][1], "low": r.P_low, "high": r.P_high,
            "equal": r.trace[0][2], "tank": r.trace[:, 3].min(),
            "steady": bool(r.steady), "seconds": r.seconds}


def simulate_cases():
    """python companion/design/process.py simulate   (several minutes)"""
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(simulate_case, CASES))
    with open(os.path.join(HERE, "expected", "process_cases.json"), "w",
              encoding="utf-8", newline="\n") as fh:
        json.dump({r["case"]: r for r in out}, fh, indent=1)
    lines = ["Simulator, fast grid (20 cells), 93 % O2, bed 1.2 m, 86 s",
             "                    recov. prod.  feed   bed, bar  tank"
             "  u/u_mf, largest",
             "                      %   mol/(m2 s)   low  high   min"
             "  press ads  eq"]
    for r in out:
        lift = "".join(f"{x:5.2f}" for x in r["lift"].values())
        lines.append(
            f"{r['case']:19}{100 * r['recovery']:6.1f}{r['product']:6.2f}"
            f"{r['feed']:7.2f}{r['low'] / 1e5:6.2f}"
            f"{r['high'] / 1e5:6.2f}{r['tank'] / 1e5:6.2f} {lift}"
            f"{'' if r['steady'] else ' *'}")
    lines.append("* temperatures still drift slowly")
    write_output(__file__, "process_cases", lines)


if __name__ == "__main__":
    if "simulate" in sys.argv[1:]:
        simulate_cases()
    else:
        write_output(__file__, "process", report())
