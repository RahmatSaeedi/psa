"""Appendix E: the calculations behind the process documents of the sample plant.

    python companion/app_e/plant.py        # prints and stores expected/*.txt

Demand, site and air factor come from companion/design/, the valve sequence from companion/ch28/.
Everything typed here in ASSUMED is a first estimate of this appendix; the chapters that own the sizing
(22 to 31) replace it. Change a value here, run lists.py, and every table of the appendix follows.
"""
from __future__ import annotations

import functools
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402
from ch06.gasflow import valve_mass_flow  # noqa: E402
from ch28 import sequence as seq  # noqa: E402
from ch31.vessel31 import life  # noqa: E402
from design import demand, outdoor, rules, vessel  # noqa: E402

R, T0, P0, VN = constant("gas_constant"), 273.15, 1.01325, 22.414        # J/(mol K), K, bar, m3/kmol
MO, MAR, MN = constant("oxygen_molar_mass"), 39.948, 28.0134             # kg/kmol
MW = 18.015

ASSUMED = {
    "product": 34.0,            # Nm3/h, the design peak 33.54 rounded up
    "p_discharge_g": 7.5,       # bar gauge at the compressor (least value asked by WHO 2020)
    "treatment_loss": 0.5,      # bar over separator, dryer and filters
    "bed_loss": 0.5,            # bar over feed valve, bed and product valve
    "p_receiver_g": 6.0,        # bar gauge, full product receiver
    "p_receiver_low_g": 4.7,    # bar gauge, lowest pressure at which the regulator still delivers
    "hold_minutes": 5.0,        # the backup must be on line within this time
    "air_swing": 0.3,           # bar, allowed swing of the air receiver
    "t_after_cooler": 10.0,     # K above the outdoor air
    "t_feed": 40.0, "t_waste": 25.0, "t_product": 35.0, "t_supply": 30.0,     # C
    "silencer": 0.10,           # bar over the silencer: vent header above the outdoor air
    "dp_vent": 0.25,            # bar over the vent valve while the bed is purged
    "dp_feed": 0.2, "dp_product": 0.1,     # bar, allowed drop of the valves
    "x_t": 0.70,                # choking ratio of the valves, as in chapter 6
    "v_air": 6.1,               # m/s = 20 ft/s, header of compressed air (ORNL training slides)
    "v_waste": 20.0,            # m/s, waste gas at low pressure
    "volts": 400.0,
    "purge_dew_point": 3.0,     # C under pressure: the dryer
}
BORE = {15: 15.8, 20: 20.9, 25: 26.6, 32: 35.1, 40: 40.9, 50: 52.5, 65: 62.7, 80: 77.9, 100: 102.3, 125: 128.2}


@functools.lru_cache(None)
def design(key):
    """A project value: published by companion/design if it exists, otherwise from its programs."""
    try:
        return read("design", key)
    except (OSError, KeyError):
        for module in (demand, outdoor, rules):
            if key in (r := module.records()):
                return r[key]["value"]
        raise


# [start: streams]
def feed(product, y_p, recovery, y_f):
    """Dry feed from the definition of recovery: y_P P = psi y_F F."""
    return y_p * product / (recovery * y_f)


def waste(f, p, y_f, y_p):
    """Waste flow and its mole fraction, from the total balance and one component balance."""
    w = f - p
    return w, (y_f * f - y_p * p) / w
# [end: streams]


def actual(nm3h, p, t):
    """Volume flow (m3/h) at p (bar absolute) and t (C)."""
    return nm3h * P0 / p * (t + T0) / T0


def diameter(volume, v):
    """Bore (mm) for a volume flow in m3/h and a velocity in m/s."""
    return 1000 * math.sqrt(4 * volume / 3600 / (math.pi * v))


def dn(bore):
    return next(k for k, b in BORE.items() if b >= bore)


def velocity(volume, size):
    return volume / 3600 / (math.pi / 4 * (BORE[size] / 1000) ** 2)


def water(nm3h, p_w, p):
    """kg/h of vapour carried by nm3h of dry gas when the vapour pressure is p_w at total pressure p."""
    return nm3h / VN * p_w / (p - p_w) * MW


# [start: valves]
def open_time(valve, steps=seq.STEPS):
    return sum(t for t, s in steps if valve in s)


def openings(valve, steps=seq.STEPS):
    """Openings in one cycle: steps in which the valve is open and was closed before."""
    s = [v for _, v in steps]
    return sum(valve in b and valve not in a for a, b in zip([s[-1]] + s[:-1], s))


def flow_while_open(mean, opened, cycle):
    """All the gas of a cycle passes in the open time."""
    return mean * cycle / opened


def kv(nm3h, molar_mass, p1, dp, t, x_t):
    """Kv (m3/h) by the gas relation of chapter 6; p in bar absolute, not choked."""
    m = nm3h / VN * molar_mass
    rho = p1 * 1e5 * molar_mass / 1000 / (R * (t + T0))
    y = 1 - dp / p1 / (3 * x_t)
    return m / (math.sqrt(1000) * y * math.sqrt(dp * rho))
# [end: valves]


def drop_for(kv_given, nm3h, molar_mass, p2, t, x_t):
    """Pressure drop (bar) that a given valve needs for this flow into the pressure p2: bisection."""
    lo, hi = 1e-4, x_t * p2 / (1 - x_t)
    for _ in range(60):
        dp = (lo + hi) / 2
        lo, hi = (dp, hi) if kv(nm3h, molar_mass, p2 + dp, dp, t, x_t) > kv_given else (lo, dp)
    return dp


# [start: receiver]
def receiver(nm3, dp, t):
    """Volume (m3) that gives up nm3 of gas while its pressure falls by dp (bar)."""
    return nm3 * P0 / dp * (t + T0) / T0
# [end: receiver]


def compressor(volume, p1, p2, eta, g=1.4):
    """kW from the suction volume (m3/h) and absolute pressures (bar)."""
    return g / (g - 1) * p1 * 1e5 * volume / 3600 * ((p2 / p1) ** ((g - 1) / g) - 1) / eta / 1000


# [start: loads]
def total_load(rows, volts):
    """rows: (kW, cos phi). Active and reactive powers add separately."""
    p = sum(a for a, _ in rows)
    q = sum(a * math.tan(math.acos(c)) for a, c in rows)
    s = math.hypot(p, q)
    return p, q, s, 1000 * s / (math.sqrt(3) * volts)
# [end: loads]


def modules(points, spare, size):
    return math.ceil(round(points * (1 + spare) / size, 9))


def vapour(d):
    """kPa of vapour behind the cooler on the hot day: the mole fraction of the outdoor air is kept."""
    return design("site_herat_water_pressure_hot") * d["p2"] / d["amb"]


# [start: deviation]
def false_alarm(limit, bound):
    """Chance that two sound analysers differ by more than limit; errors uniform in +-bound, independent."""
    return max(0.0, 2 * bound - limit) ** 2 / (2 * bound) ** 2
# [end: deviation]


# [start: fatigue]
def fatigue(d):
    """The book's vessel in the cycle of this plant: its crown weld decides (chapter 31).

    Both ranges are the upper bound P_F - P_atm in Herat. Returned: range (bar), stress of the weld per bar
    (MPa/bar, from the design), stress range (MPa), allowed cycles, years."""
    swing = d["p3"] - d["amb"]
    book = design("vessel_pressure_range_herat")
    per_bar = vessel.fatigue(book / 10)["crown nozzles N1 N2"][1] / book
    n = life(per_bar * swing)
    return swing, per_bar, per_bar * swing, n, n / d["per_year"]
# [end: fatigue]


def loads(c101):
    """tag: (name, connected kW, running kW on the hot day, cos phi)"""
    return {
        "C-101": ("compressor package", 55 / 0.954, c101, 0.86),
        "D-101": ("dryer", 1.5, 1.5, 0.80),
        "FN-101": ("room fan", 1.1, 1.1, 0.80),
        "UC-101": ("control panel and instruments", 0.4, 0.4, 0.95),
        "H-101": ("drain heaters, winter only", 0.5, 0.0, 1.0),
        "LT-101": ("room lighting", 0.5, 0.5, 0.95)}


def plant(city="herat", product=None):
    a, d = ASSUMED, {}
    y_o, y_ar = constant("air_oxygen"), constant("air_argon")
    P = d["P"] = product or a["product"]
    y_p = d["y_P"] = design("rule_product_purity_nominal")
    psi = d["psi"] = y_p / (y_o * design("rule_feed_air_air_factor"))
    F = d["F"] = feed(P, y_p, psi, y_o)
    ar_p = d["ar_P"] = y_p * y_ar / y_o                     # argon follows oxygen
    W, d["y_W"] = waste(F, P, y_o, y_p)
    d["W"], d["ar_W"] = W, waste(F, P, y_ar, ar_p)[1]
    amb = d["amb"] = design(f"site_{city}_pressure_standard") / 100
    hot = d["hot"] = design(f"site_{city}_temperature_hot")
    e = design(f"site_{city}_water_pressure_hot") / 100
    d["p2"] = a["p_discharge_g"] + amb
    d["p3"] = d["p2"] - a["treatment_loss"]
    d["p5"], d["p_rec"] = d["p3"] - a["bed_loss"], a["p_receiver_g"] + amb
    d["p4"] = amb + a["silencer"]
    d["p6"] = design("rule_delivery_pipeline_nominal") / 100 * (1 + design("rule_delivery_pipeline_loss")) + amb
    d["t2"] = hot + a["t_after_cooler"]
    d["suction"] = F * P0 / (amb - e) * (hot + T0) / T0
    # most air the relief valves can meet: the chosen compressor on the cold day, vapour left out
    d["C101"] = math.ceil(d["suction"] / 10) * 10
    d["cold_flow"] = d["C101"] * amb / P0 * T0 / (design(f"site_{city}_temperature_cold") + T0)
    # water, kg/h: hot day and wet night
    d["w1"] = water(F, e, amb)
    wet = design(f"site_{city}_water_pressure_wet") / 100
    d["w1_wet"] = water(F, wet, amb)
    d["w3"] = water(F, outdoor.psat(a["purge_dew_point"]) / 100, d["p3"])
    d["w2_max"] = water(F, outdoor.psat(d["t2"]) / 100, d["p2"])
    d["cond"], d["cond_wet"] = d["w1"] - d["w3"], d["w1_wet"] - d["w3"]
    # where it condenses: the separator takes what is above saturation behind the cooler, the dryer the rest
    wet_after = design(f"site_{city}_temperature_wet") + a["t_after_cooler"]
    d["w2_max_wet"] = water(F, outdoor.psat(wet_after) / 100, d["p2"])
    d["sep"], d["sep_wet"] = max(0.0, d["w1"] - d["w2_max"]), max(0.0, d["w1_wet"] - d["w2_max_wet"])
    d["dry"], d["dry_wet"] = d["cond"] - d["sep"], d["cond_wet"] - d["sep_wet"]
    d["ratio"] = d["p2"] / amb
    d["ideal"] = compressor(d["suction"], amb, d["p2"], 1)
    d["power"] = compressor(d["suction"], amb, d["p2"], design("rule_compressor_overall_efficiency"))
    # cycle
    cyc = d["cycle"] = sum(t for t, _ in seq.STEPS)
    per = {k: open_time(k + "_A") + open_time(k + "_B") for k in ("feed", "vent", "product")}
    d["open"] = per
    d["F_open"] = flow_while_open(F, per["feed"], cyc)
    d["W_open"] = flow_while_open(W, per["vent"], cyc)
    d["P_open"] = flow_while_open(P, per["product"], cyc)
    m = lambda o, r: o * MO + r * MAR + (1 - o - r) * MN                      # noqa: E731
    d["M_F"], d["M_W"], d["M_P"] = m(y_o, y_ar), m(d["y_W"], d["ar_W"]), m(y_p, ar_p)
    d["kv_feed"] = kv(d["F_open"], d["M_F"], d["p3"], a["dp_feed"], a["t_feed"], a["x_t"])
    d["kv_vent"] = kv(d["W_open"], d["M_W"], d["p4"] + a["dp_vent"], a["dp_vent"], a["t_waste"], a["x_t"])
    d["kv_product"] = kv(d["P_open"], d["M_P"], d["p5"], a["dp_product"], a["t_product"], a["x_t"])
    # vessels
    d["deficit"] = (d["F_open"] - F) * per["feed"] / 2 / 3600                 # Nm3 in one feed step
    d["V101"] = receiver(d["deficit"], a["air_swing"], a["t_feed"])
    d["held"] = P * a["hold_minutes"] / 60
    d["V301"] = receiver(d["held"], a["p_receiver_g"] - a["p_receiver_low_g"], a["t_product"])
    d["zeolite"] = P * design("rule_adsorbent_per_flow")
    d["zeolite_simulator"] = P * read("psa", "bed_size_factor")
    d["bulk"] = constant("lilsx_pellet_density") * (1 - constant("lilsx_bed_void"))
    d["V_bed"] = d["zeolite"] / 2 / d["bulk"]
    d["D_bed"] = 0.60                                                         # m, chosen
    d["L_bed"] = d["V_bed"] / (math.pi / 4 * d["D_bed"] ** 2)
    # lines: tag -> (from-to, Nm3/h, bar, C, m/s allowed)
    d["lines"] = {}
    for tag, q, p, t, v in (("L-101", F, d["p2"], d["t2"], a["v_air"]),
                            ("L-102", d["F_open"], d["p3"], a["t_feed"], a["v_air"]),
                            ("L-201", d["W_open"], d["p4"], a["t_waste"], a["v_waste"]),
                            ("L-202", d["P_open"], d["p5"], a["t_product"], a["v_air"]),
                            ("L-301", design("demand_design_short_peak"), d["p6"], a["t_supply"], a["v_air"])):
        vol = actual(q, p, t)
        b = diameter(vol, v)
        d["lines"][tag] = {"q": q, "p": p, "t": t, "vmax": v, "vol": vol, "bore": b, "dn": dn(b),
                           "v": velocity(vol, dn(b))}
    d["loads"] = loads(d["power"])
    d["P_el"], d["Q_el"], d["S_el"], d["I_el"] = total_load([(r, c) for _, _, r, c in d["loads"].values()], a["volts"])
    d["connected"] = sum(x[1] for x in d["loads"].values())
    d["I_naive"] = 1000 * d["P_el"] / math.sqrt(3) / a["volts"]
    d["energy"] = d["P_el"] / P
    d["per_year"] = 8760 * 3600 / cyc
    return d


def main():
    d, k = plant(), plant("kabul")
    a = ASSUMED
    write_output(__file__, "b_streams", [
        f"P {d['P']:.0f}, y_P {d['y_P']}, recovery {d['psi']:.4f}, F {d['F']:.1f}, W {d['W']:.1f} Nm3/h",
        f"O2 in feed {constant('air_oxygen') * d['F']:.2f}, in product {d['y_P'] * d['P']:.2f},"
        f" in waste {d['y_W'] * d['W']:.2f} Nm3/h",
        f"waste: O2 {d['y_W']:.4f}, Ar {d['ar_W']:.5f}; product Ar {d['ar_P']:.4f}",
        f"with 12.0 % O2 in the waste: missing {constant('air_oxygen') * d['F'] - d['y_P'] * 34 - .12 * d['W']:.2f} Nm3/h",
        f"  recovery implied by that waste {1 - .12 * d['W'] / (constant('air_oxygen') * d['F']):.3f}",
        f"suction {d['suction']:.1f} m3/h; ambient {d['amb']:.4f} bar, {d['hot']} C",
        f"water, hot day {d['w1']:.2f} kg/h, wet night {d['w1_wet']:.2f}, to the beds {d['w3']:.3f}",
        f"  most vapour after the cooler {d['w2_max']:.2f}; condensate {d['cond']:.2f}, wet {d['cond_wet']:.2f}",
        f"  separator: hot {d['sep']:.2f}, wet {d['sep_wet']:.2f}; dryer: hot {d['dry']:.2f}, wet {d['dry_wet']:.2f}",
        f"  hot day after the cooler: vapour {vapour(d):.1f} kPa, saturation {outdoor.psat(d['t2']):.1f} kPa"])
    write_output(__file__, "c_lines", ["line    Nm3/h    bar     C   m3/h  bore mm   DN   m/s"] + [
        f"{t}  {x['q']:6.1f} {x['p']:6.2f} {x['t']:5.0f} {x['vol']:6.2f} {x['bore']:8.1f} {x['dn']:4d} {x['v']:5.2f}"
        for t, x in d["lines"].items()] + [
        f"L-102 as DN 50: {velocity(d['lines']['L-102']['vol'], 50):.2f} m/s"])
    write_output(__file__, "d_equipment", [
        f"air receiver: takes {d['F']:.0f}, gives {d['F_open']:.1f} Nm3/h; deficit {d['deficit']:.3f} Nm3;"
        f" V {d['V101']:.2f} m3",
        f"product receiver: {d['held']:.3f} Nm3 in {a['hold_minutes']:.0f} min; V {d['V301']:.2f} m3",
        f"  5 min in 3 m3 need {receiver(d['held'], 1, a['t_product']) / 3:.2f} bar",
        f"  with 3 m3: {3 / d['V301'] * a['hold_minutes']:.1f} min; air receiver of 2.5 m3 swings"
        f" {d['V101'] / 2.5 * a['air_swing']:.2f} bar",
        f"zeolite {d['zeolite']:.0f} kg (pilot plant), {d['zeolite_simulator']:.0f} kg (simulator)",
        f"bulk density {d['bulk']:.1f} kg/m3; bed {d['V_bed']:.3f} m3, D {d['D_bed']} m, L {d['L_bed']:.2f} m",
        f"compressor ratio {d['ratio']:.3f}, ideal {d['ideal']:.1f} kW, electric {d['power']:.1f} kW",
        f"compressor of {d['C101']} m3/h on the cold day: {d['cold_flow']:.1f} Nm3/h, {d['cold_flow'] / d['F']:.3f} x feed",
        f"book, Herat: tank needs {design('pipeline_tank_pressure_needed')} bar abs, beds give {design('product_pressure_min_herat')};"
        f" here the beds give {d['p5']:.2f}",
        "vessel of ch 31 here: {:.2f} bar, {:.2f} MPa/bar, {:.1f} MPa".format(*fatigue(d)[:3]),
        "  allowed cycles {:.3g}, {:.1f} years".format(*fatigue(d)[3:]),
        f"  in the cycle of the book, Herat: {design('vessel_pressure_range_herat')} bar, {design('vessel_life_crown_herat')} years",
        f"book, cold day: {design('compressor_delivery_cold')} Nm3/h from a plate of {design('compressor_suction_flow')} m3/h",
        f"  cycle valves {design('valve_count_train')}, here {len(seq.VALVES)}; dryer {design('dryer_plate')}, with room air {design('dryer_plate_room_air')} m3/h",
        f"  delivery tanks {design('oxygen_tank_count')} x {design('oxygen_tank_volume_each')} m3; peak {design('oxygen_tank_time_peak')} min,"
        f" {design('oxygen_tank_time_cooling')} cooling",
        f"  restart {design('plant_restart_time')} min; generator {design('generator_size')} kVA",
        "two sound analysers beyond 1.0, 1.5, 2.0 points: " + ", ".join(f"{false_alarm(x, 1):.4f}" for x in (1, 1.5, 2))])
    write_output(__file__, "e_valves", [
        f"cycle {d['cycle']} s; open per cycle, both beds {d['open']}",
        f"while open: feed {d['F_open']:.1f}, waste {d['W_open']:.1f}, product {d['P_open']:.2f} Nm3/h",
        f"molar mass feed {d['M_F']:.3f}, waste {d['M_W']:.3f}, product {d['M_P']:.3f}",
        f"needed Kv: feed {d['kv_feed']:.2f}, vent {d['kv_vent']:.2f}, product {d['kv_product']:.2f}",
        f"vent valve of Kv 16: drop {drop_for(16, d['W_open'], d['M_W'], d['p4'], 25, .7):.2f} bar,"
        f" bed at {d['p4'] + drop_for(16, d['W_open'], d['M_W'], d['p4'], 25, .7):.2f} bar",
        f"cycles per year {d['per_year']:.0f}", "openings per cycle: " + ", ".join(f"{v} {openings(v)}" for v in ("feed_A", "vent_A", "equal", "purge")),
        f"soft parts: {design('rule_valves_service_soft') / d['per_year']:.2f} years at one opening per cycle,"
        f" {design('rule_valves_service_soft') / d['per_year'] / 2:.2f} at two",
        f"  hours open per year, feed_A {8760 * open_time('feed_A') / d['cycle']:.0f}"])
    write_output(__file__, "g_loads", [
        *(f"{t:7s} {n:32s} {c:6.1f} {r:6.1f} {f:5.2f}" for t, (n, c, r, f) in d["loads"].items()),
        f"connected {d['connected']:.1f} kW",
        f"running P {d['P_el']:.1f} kW, Q {d['Q_el']:.1f} kvar, S {d['S_el']:.1f} kVA, cos phi {d['P_el'] / d['S_el']:.3f}",
        f"current {d['I_el']:.1f} A; without the power factor {d['I_naive']:.1f} A",
        f"specific energy {d['energy']:.2f} kWh/Nm3 at full flow, hot day"])
    f = d["suction"] / k["suction"]
    low = plant("kabul", d["P"] * f)
    write_output(__file__, "i_kabul", [
        "quantity                      Herat    Kabul   ratio",
        *(f"{n:26s} {x:8.2f} {y:8.2f} {y / x:7.3f}" for n, x, y in (
            ("ambient pressure, bar", d["amb"], k["amb"]), ("suction volume, m3/h", d["suction"], k["suction"]),
            ("pressure ratio", d["ratio"], k["ratio"]), ("compressor power, kW", d["power"], k["power"]),
            ("feed, Nm3/h", d["F"], k["F"]), ("line L-102, m/s", d["lines"]["L-102"]["v"], k["lines"]["L-102"]["v"]),
            ("feed valve Kv", d["kv_feed"], k["kv_feed"]),
            ("vent valve Kv", d["kv_vent"], k["kv_vent"]),
            ("vent header bore, mm", d["lines"]["L-201"]["bore"], k["lines"]["L-201"]["bore"]), ("product receiver, m3", d["V301"], k["V301"]),
            ("current, A", d["I_el"], k["I_el"]))),
        f"same compressor in Kabul: product {d['P'] * f:.1f} Nm3/h, power {low['power']:.1f} kW;"
        f" design peak {design('demand_design_peak')}"])
    yo = constant("air_oxygen")
    fx = feed(10, .93, .36, yo)
    wx, yx = waste(fx, 10, yo, .93)
    qx = flow_while_open(fx, 50, 60)
    vx = actual(qx, 7, 40)
    m2 = total_load([(30, .85), (7.5, .8), (3, 1)], 400)
    held = 25 * 10 / 60
    air = lambda gap: d["F"] * gap / 3600                                    # noqa: E731
    write_output(__file__, "m_examples", [
        f"1: F {fx:.1f}, W {wx:.1f}, y_W {yx:.4f}; open flow {qx:.1f} Nm3/h, {vx:.2f} m3/h,"
        f" bore {diameter(vx, 6.1):.1f}",
        f"   DN {dn(diameter(vx, 6.1))}, {velocity(vx, dn(diameter(vx, 6.1))):.2f} m/s",
        f"2: P {m2[0]:.1f}, Q {m2[1]:.2f}, S {m2[2]:.1f}, I {m2[3]:.1f} A; naive {40.5e3 / 692.82:.1f}",
        f"3: held {held:.3f} Nm3, V {receiver(held, .8, 35):.2f} m3",
        f"ex 2: out {.145 * 340 + 31.62:.2f} in {yo * d['F']:.2f} Nm3/h",
        f"ex 3: gap 8 s, deficit {air(8):.3f} Nm3, V {receiver(air(8), .3, 40):.2f} m3",
        f"ex 4: cycle 50 s, per year {8760 * 3600 / 50:.0f}; deficit {air(25 / 7):.3f}, V {receiver(air(25 / 7), .3, 40):.2f} m3",
        "ex 8: cards " + ", ".join(str(modules(n, .2, k)) for n, k in ((14, 8), (34, 16), (19, 16), (1, 4)))])
    pairs = [(d["suction"], k["suction"]), (d["kv_vent"], k["kv_vent"]),
             (d["lines"]["L-201"]["bore"], k["lines"]["L-201"]["bore"]), (d["power"], k["power"]), (d["I_el"], k["I_el"]),
             (d["lines"]["L-102"]["v"], k["lines"]["L-102"]["v"]), (d["V301"], k["V301"])]
    with open(os.path.join(DATA, "app-e-kabul.csv"), "w", newline="\n") as fh:
        fh.write("row,change\n" + "".join(f"{7 - i},{100 * (y / x - 1):.1f}\n" for i, (x, y) in enumerate(pairs)))
    with open(os.path.join(DATA, "app-e-kv.csv"), "w", newline="\n") as fh:
        fh.write("p,feed,vent\n")
        for i in range(0, 72):
            p = 1.2 + i * 0.1
            fh.write(f"{p:.1f},{kv(d['F_open'], d['M_F'], p, .2, 40, .7):.3f},{kv(d['W_open'], d['M_W'], p, .2, 25, .7):.3f}\n")
    with open(os.path.join(DATA, "app-e-receiver.csv"), "w", newline="\n") as fh:
        fh.write("t,out,p\n")
        p, out = d["p3"], [t for t in range(0, 141)]
        for t in out:
            on = any(lo <= t % 70 < hi for lo, hi in ((0, 30), (35, 65)))
            fh.write(f"{t},{d['F_open'] if on else 0:.1f},{p:.4f}\n")
            p += (d["F"] - (d["F_open"] if on else 0)) / 3600 * P0 / 2.5 * (a["t_feed"] + T0) / T0


if __name__ == "__main__":
    main()
