"""Chapter 40: gas in the plant room, stored energy, fault tree, layers, emergency time.

    python companion/ch40/risk40.py

Flows into the room are in m3/h at the temperature and pressure of the room.
Frequencies are per year, test intervals in years.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, load_constants, publish, read, write_output  # noqa: E402

TODAY = "2026-12-25"
TABLE = load_constants()                        # read once: used in loops


def constant(name):
    return TABLE[name]["value"]


R = constant("gas_constant")
Y0, YN = constant("air_oxygen"), constant("air_nitrogen")
P0 = 101325.0                                   # Pa, by definition
GAMMA = 1.4                                     # diatomic ideal gas (chapter 5)
HI, LO = constant("oxygen_enriched_limit"), constant("oxygen_deficient_limit")

# Teaching example of this chapter (assumptions of the ledger; not the project's values;
# the project's own values are read by name in project() below)
ROOM, PRODUCT, YP, RECOVERY = 120.0, 20.0, 0.93, 0.35     # m3, m3/h, -, -
LEAK_RATE, FAN, MON_RATE, MON_TEST = 0.1, 0.02, 0.05, 1.0   # 1/yr, -, 1/yr, yr
TRIP_RATE, TRIP_DAYS = 0.5, 3.5                 # 1/yr; mean days until it is seen
BETA = 0.10
SHUT = 0.01                                     # automatic isolation fails on demand


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def plot(name, header, rows):
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, f"ch40-{name}.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])


# ---- room -------------------------------------------------------------------
# [start: room]
def steady(air, leak, y_gas):
    """Oxygen fraction of a mixed room: fresh air and one gas stream flow in."""
    return (air * Y0 + leak * y_gas) / (air + leak)


def after(t, air, leak, y_gas, volume, y_start=Y0):
    """Oxygen fraction after t hours, room pressure constant."""
    end = steady(air, leak, y_gas)
    return end + (y_start - end) * math.exp(-(air + leak) * t / volume)


def time_to(y, air, leak, y_gas, volume):
    """Hours until the room reaches y; infinite if it never does."""
    end = steady(air, leak, y_gas)
    ratio = (end - y) / (end - Y0)
    return -volume / (air + leak) * math.log(ratio) if ratio > 0 else math.inf
# [end: room]


def air_needed(leak, y_gas, limit):
    return leak * (y_gas - limit) / (limit - Y0)


def released(limit, y_gas=YP):
    """Gas released / room volume at which a room without ventilation reaches the limit."""
    return math.log((y_gas - Y0) / (y_gas - limit))


def gas_out(volume, p, p0=P0):
    """m3 at room pressure that leave a vessel of `volume` when it falls from p (Pa) to p0."""
    return volume * (p - p0) / p0


def waste(product, y_p, recovery):
    """Feed, waste (same unit as product) and oxygen fraction of the waste gas."""
    feed = product * y_p / (Y0 * recovery)
    out = feed - product
    return feed, out, Y0 * feed * (1 - recovery) / out


# ---- stored energy ------------------------------------------------------------
def expansion(p, volume, gamma=GAMMA, p0=P0):
    """Work (J) of an ideal gas that expands without heat from p (Pa, absolute) to p0."""
    return p * volume / (gamma - 1) * (1 - (p0 / p) ** ((gamma - 1) / gamma))


def on_air(p, volume, gamma=GAMMA):
    """Part of that work spent on pushing the atmosphere away."""
    return P0 * volume * ((p / P0) ** (1 / gamma) - 1)


def water_work(p, volume):
    """Work (J) that water at p (Pa, absolute) gives back on the way to P0: a spring."""
    return volume * (p - P0) ** 2 / 2 / constant("fat_water_bulk_modulus")


def distance(energy):
    return constant("blast_scaled_distance") * (energy / constant("tnt_specific_energy")) ** (1 / 3)


# ---- closed bed that warms --------------------------------------------------
QMAX = constant("lilsx_saturation")


def affinity(gas, T):                           # 1/Pa
    return constant(f"lilsx_{gas}_b0") / 1000 * math.exp(constant(f"lilsx_{gas}_heat") / R / T)


def mixture(T):
    """mol N2 per kg zeolite in equilibrium with air at P0: extended Langmuir (chapter 9)."""
    x, y = affinity("n2", T) * YN * P0, affinity("o2", T) * Y0 * P0
    return QMAX * x / (1 + x + y)


VOID = 1.0e-3                                   # m3 gas space per kg zeolite (assumed)


def held(p, T, void=VOID):
    """mol N2 per kg zeolite in a closed bed: adsorbed + gas."""
    x = affinity("n2", T) * p
    return QMAX * x / (1 + x) + p * void / (R * T)


def closed_bed(T, p1, T1, void=VOID):
    """Pressure (Pa) after a closed bed of pure N2 goes from T1 to T."""
    n, lo, hi = held(p1, T1, void), 1.0, 1e8
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if held(mid, T, void) < n else (lo, mid)
    return lo


# ---- probability ----------------------------------------------------------------
# [start: tree]
def pfd(rate, interval):
    """Mean probability that a device tested every `interval` is failed."""
    x = rate * interval
    return 1 - (1 - math.exp(-x)) / x


def top_event(leak, fan, monitor, shared):
    """Frequency of: leak AND (shared cause OR (fan off AND monitor failed))."""
    return leak * (1 - (1 - shared) * (1 - fan * monitor))
# [end: tree]


def pair(rate, interval, beta):
    """Two parallel devices, small rate x interval: independent and shared parts."""
    return ((1 - beta) * rate * interval) ** 2 / 3, beta * rate * interval / 2


# ---- the plant of the project ---------------------------------------------------
def project(rebound):
    """Booster, buffer, two delivery tanks and generator; every value is read by name.
    `rebound`: gauge pressure (Pa) of the closed bed of lesson f."""
    d = lambda name: read("design", name)                                      # noqa: E731
    patm = d("site_herat_pressure_standard") * 1000
    tank, count, stop = d("oxygen_tank_volume_each"), d("oxygen_tank_count"), d("oxygen_tank_stop") * 1e5
    buffer, high = d("oxygen_buffer_volume"), d("cycle_pressure_high") * 1e5
    one, small = gas_out(tank, stop, patm), gas_out(buffer, high, patm)
    work = expansion(stop, tank, p0=patm)
    product, y = d("train_capacity"), d("product_purity")
    air, fan = d("room_air_for_product_leak"), d("room_air_flow") * 3600 / d("site_herat_free_air_hot")
    bore = d("vessel_port_outer_diameter") - 2 * d("vessel_port_wall")
    hole = math.pi * (bore / 1000) ** 2 / 4
    peak, restart = d("oxygen_tank_time_peak"), d("plant_restart_time")
    save("n_project", [
        f"Herat {patm / 1e5:.4f} bar; one tank {tank} m3 at {stop / 1e5:.0f} bar abs: gas {one:.2f} m3,"
        f" {count} tanks {count * one:.2f} m3; smallest closed room {one / released(HI):.0f} and"
        f" {count * one / released(HI):.0f} m3",
        f"buffer {buffer} m3 at {high / 1e5:.3f} bar abs: gas {small:.2f} m3; smallest closed room {small / released(HI):.0f} m3",
        f"stored energy of one tank: p1 V/(g-1) = {stop * tank / .4 / 1e6:.2f} MJ, (p0/p1)^(2/7) ="
        f" {(patm / stop) ** (2 / 7):.4f}, W = {work / 1e6:.3f} MJ; both {count * work / 1e6:.2f} MJ",
        f"  against the teaching receiver: {work / expansion(7e5, 2.0):.2f} times",
        f"delivery booster: {d('delivery_booster_power')} kW, ratio {d('delivery_booster_ratio')}, outlet"
        f" {d('delivery_booster_temperature')} C",
        f"leak of all product {product} Nm3/h: air {product * (y - HI) / (HI - Y0):.0f} Nm3/h here, {air} in the design;"
        f" room fan {fan:.0f} Nm3/h = {fan / air:.1f} times; steady {steady(fan, product, y):.4f}",
        f"grid cuts {d('grid_cut_count')} 1/yr x generator fails {d('generator_failure')} ="
        f" {d('grid_cut_count') * d('generator_failure'):.1f} 1/yr without any supply",
        f"tanks at the design peak: {d('oxygen_tank_gas')} Nm3 / {d('demand_design_peak')} Nm3/h ="
        f" {60 * d('oxygen_tank_gas') / d('demand_design_peak'):.1f} min; published {peak}, cooling gas"
        f" {d('oxygen_tank_time_cooling')}; restart {restart} min; margin"
        f" {60 * (d('oxygen_tank_time_cooling') - restart):.0f} s; no heat from the wall"
        f" {d('oxygen_tank_time_adiabatic')} min",
        f"one tank shut: {peak / count:.2f} min; missing gas"
        f" {d('oxygen_tank_restart_gas') - d('oxygen_tank_gas') / count:.2f} Nm3",
        f"cylinders at the design-day mean: {d('manifold_total_time_day')} h",
        f"side port: bore {bore:.2f} mm, area {hole:.5f} m2, force at {rebound / 1e5:.2f} bar gauge"
        f" {hole * rebound / 1000:.2f} kN = {hole * rebound / 9.80665:.0f} kg",
    ])


def main():
    # b: noise (worked example)
    cut = constant("noise_exposure_limit")
    total = 10 * math.log10(10 ** 8.8 + 10 ** 8.5)
    allowed = lambda L: 8 * 2 ** (-(L - cut) / 3)                              # noqa: E731
    dose = 3 / allowed(total)
    save("m_noise", [
        f"88 and 85 dBA together: {total:.2f} dBA; two equal sources: +{10 * math.log10(2):.2f} dB",
        f"allowed: 85 -> {allowed(85):.2f} h, 88 -> {allowed(88):.2f}, 89.76 -> {allowed(total):.3f} h,"
        f" 94 -> {allowed(94):.2f} h, 100 -> {60 * allowed(100):.1f} min",
        f"2 h at the total: dose {2 / allowed(total):.3f}; 3 h: {dose:.3f}",
        f"without the 88 dBA source: 3 h is {3 / allowed(85):.3f}; without the 85 dBA source {3 / allowed(88):.3f}",
        f"same energy rule with 10 log2 = 3.01 dB: {8 * 10 ** (-(total - 85) / 10):.3f} h",
    ])
    # a: frequency
    save("a_frequency", [
        *[f"nu = {nu:g} 1/yr, {T:g} yr: nu T = {nu * T:.4g}, exact probability {-math.expm1(-nu * T):.4g}"
          for nu, T in ((.1, 1), (.1, 10), (.1, 20), (5e-4, 20), (1, 1))],
        f"never in 10 yr at 0.1 1/yr: {math.exp(-1):.4f}; upper 95 % bound after 10 empty years: {-math.log(.05) / 10:.3f} 1/yr",
    ])
    # c: leak
    ach = 6 * ROOM
    natural = 0.5 * ROOM
    need = air_needed(PRODUCT, YP, HI)
    crit = released(HI)
    bottle = gas_out(.040, 150e5)
    tank = gas_out(2.0, 7e5)
    moist = lambda t: (t + 273.15) / 273.15                                    # noqa: E731
    kab = read("design", "site_kabul_pressure_standard") * 1000 / P0
    mm = YP * 31.998 + YP * constant("air_argon") / Y0 * 39.948
    mm += (1 - YP - YP * constant("air_argon") / Y0) * 28.013
    mair = YN * 28.013 + Y0 * 31.998 + constant("air_argon") * 39.948
    save("c_leak", [
        f"leak {PRODUCT} m3/h of {YP}; air needed for {HI}: {need:.1f} m3/h = {need / ROOM:.2f} per h;"
        f" ratio {need / PRODUCT:.2f}",
        f"numbers: {YP} - {HI} = {YP - HI:.4f}; {HI} - {Y0} = {HI - Y0:.6f}",
        *[f"air {g:.0f} m3/h: steady {steady(g, PRODUCT, YP):.4f}, time constant {60 * ROOM / (g + PRODUCT):.1f} min,"
          f" time to {HI}: {60 * time_to(HI, g, PRODUCT, YP, ROOM):.1f} min" for g in (ach, ach / 2, natural, 0)],
        f"largest leak with {ach:.0f} m3/h: {ach * (HI - Y0) / (YP - HI):.1f} m3/h",
        f"gas released / room at the limit, no ventilation: {crit:.4f}; room {ROOM:.0f}: {crit * ROOM:.2f} m3;"
        f" 1/ratio = {1 / crit:.1f}",
        f"cylinder 40 L, 150 bar abs, pure O2: {bottle:.2f} m3 (Z = 1);"
        f" crit for pure O2 {released(HI, 1.0):.4f}, room {bottle / released(HI, 1.0):.0f} m3;"
        f" limit in {ROOM:.0f} m3: {released(HI, 1.0) * ROOM:.2f} m3",
        f"after one cylinder in {ROOM:.0f} m3: {1 - (1 - Y0) * math.exp(-bottle / ROOM):.4f}",
        f"receiver 2 m3, 7 bar abs, if it stood in the room: {tank:.2f} m3; no ventilation"
        f" {YP - (YP - Y0) * math.exp(-tank / ROOM):.4f}; fan on, production goes on, emptied in",
        *[f"  {m} min: flow {tank * 60 / m + PRODUCT:.0f} m3/h, steady {steady(ach, tank * 60 / m + PRODUCT, YP):.4f},"
          f" reached {after(m / 60, ach, tank * 60 / m + PRODUCT, YP, ROOM):.4f}" for m in (1, 5, 15)],
        f"molar mass product {mm:.2f}, air {mair:.2f}, ratio {mm / mair:.3f}",
        f"20 Nm3/h at 20 C: 1 atm {20 * moist(20):.2f} m3/h; Kabul {kab:.3f} atm: {20 * moist(20) / kab:.2f} m3/h,"
        f" air needed {air_needed(20 * moist(20) / kab, YP, HI):.0f} m3/h",
        f"half mixing with {ach:.0f} m3/h: steady {steady(ach / 2, PRODUCT, YP):.4f}",
    ])
    plot("leak", ["t", "none", "natural", "fan"], [
        [m, *[100 * after(m / 60, g, PRODUCT, YP, ROOM) for g in (0, natural, ach)]] for m in range(0, 61)])
    plot("release", ["v", "product", "pure"], [
        [x, *[100 * (y - (y - Y0) * math.exp(-x / ROOM)) for y in (YP, 1.0)]] for x in [.25 * k for k in range(57)]])
    # d: waste gas
    feed, out, yw = waste(PRODUCT, YP, RECOVERY)
    nw = air_needed(out, yw, LO)
    inside = lambda g: (g * Y0 - PRODUCT * YP) / (g - PRODUCT)                  # noqa: E731
    save("d_waste", [
        f"feed {feed:.1f}, waste {out:.1f} m3/h, oxygen in waste {yw:.4f}; feed O2 {feed * Y0:.2f},"
        f" product O2 {PRODUCT * YP:.2f}, waste O2 {out * yw:.2f}",
        f"waste/product {out / PRODUCT:.2f}",
        *[f"recovery {r}: waste O2 {waste(PRODUCT, YP, r)[2]:.4f}, flow {waste(PRODUCT, YP, r)[1]:.0f}"
          for r in (.25, .35, .5, .7)],
        f"air needed for {LO}: {nw:.0f} m3/h = {nw / ROOM:.2f} per h",
        *[f"air {g:.0f}: steady {steady(g, out, yw):.4f}, time to {LO}: "
          f"{60 * time_to(LO, g, out, yw, ROOM):.1f} min, time constant {60 * ROOM / (g + out):.1f} min" for g in (ach, natural, 0)],
        f"partial pressure in Kabul of waste gas: {yw * kab:.4f} atm = {yw * kab:.3f} of sea level air;"
        f" 19.5 % in Kabul: {LO * kab:.4f}; normal air in Kabul {Y0 * kab:.4f}",
        f"compressor also draws from the room: O2 = {inside(ach):.4f} at {ach:.0f}, {inside(natural):.4f} at {natural:.0f};"
        f" limit needs {PRODUCT * (YP - LO) / (Y0 - LO):.0f} m3/h",
        f"exhaust outside, leak of the whole product: {steady(ach, PRODUCT, YP):.4f}",
    ])
    grid = [20 * 1.06 ** k for k in range(0, 74)]
    plot("waste", ["air", "waste", "leak"], [
        [g / ROOM, 100 * steady(g, out, yw), 100 * steady(g, PRODUCT, YP)] for g in grid if g / ROOM < 12.2])
    # e: stored energy
    p1, v = 7e5, 2.0
    w, wa = expansion(p1, v), on_air(p1, v)
    water = water_work(p1, v)
    pc, vc = 150e5, 0.040
    save("e_energy", [
        f"receiver {v} m3, {p1 / 1e5} bar abs: p1 V/(g-1) = {p1 * v / .4 / 1e6:.3f} MJ, (p0/p1)^(2/7) = {(P0 / p1) ** (2 / 7):.4f}",
        f"W = {w / 1e6:.3f} MJ; on the atmosphere {wa / 1e6:.3f}, left {(w - wa) / 1e6:.3f} MJ",
        f"constant volume heating (Brode) {(p1 - P0) * v / .4 / 1e6:.3f} MJ; constant temperature"
        f" {p1 * v * math.log(p1 / P0) / 1e6:.3f} MJ",
        f"end temperature from 293 K: {293.15 * (P0 / p1) ** (2 / 7):.0f} K; end volume {v * (p1 / P0) ** (1 / 1.4):.2f} m3",
        f"TNT {w / constant('tnt_specific_energy'):.3f} kg; distance {distance(w):.1f} m",
        f"car of 1500 kg: {math.sqrt(2 * w / 1500):.1f} m/s = {3.6 * math.sqrt(2 * w / 1500):.0f} km/h",
        f"same vessel full of water: {water:.0f} J; ratio {w / water:.0f}",
        f"cylinder 40 L 150 bar: {expansion(pc, vc) / 1e6:.3f} MJ, distance {distance(expansion(pc, vc)):.1f} m",
        f"half the volume: {expansion(p1, v / 2) / 1e6:.3f}; half the gauge pressure: {expansion((p1 - P0) / 2 + P0, v) / 1e6:.3f} MJ",
        f"test at 1.1 x 8 bar gauge, 2 m3: {expansion(8.8e5 + P0, v) / 1e6:.3f} MJ, distance {distance(expansion(8.8e5 + P0, v)):.1f} m;"
        f" water at 1.3 x 8 bar gauge: {water_work(10.4e5 + P0, v):.0f} J",
    ])
    vols = [v * 1.02 ** k for k in range(0, 200)]
    plot("energy", ["v", "p"], [[x, p1 * (v / x) ** GAMMA / 1e5] for x in vols if p1 * (v / x) ** GAMMA >= P0 * .999])
    # f: closed bed
    T1, T2 = 278.15, 298.15
    pr = closed_bed(T2, P0, T1)
    gasonly = P0 * T2 / T1
    area = math.pi * .5 ** 2 / 4
    rel = mixture(293.15) - mixture(303.15)
    a, b, n = VOID * P0 / R / T2, affinity("n2", T2) * P0, held(P0, T1)          # per atm
    c1 = a + b * (QMAX - n)
    root = (-c1 + math.sqrt(c1 ** 2 + 4 * a * b * n)) / (2 * a * b)
    save("f_closed_bed", [
        f"b N2 at 5 C {affinity('n2', T1) * P0:.3f}, at 25 C {affinity('n2', T2) * P0:.3f} 1/atm",
        f"5 C, 1 atm: adsorbed {held(P0, T1) - P0 * VOID / R / T1:.3f}, gas {P0 * VOID / R / T1:.4f} mol/kg",
        f"closed, 25 C: {pr / P0:.3f} atm; gauge {(pr - P0) / 1e5:.3f} bar; gas alone {gasonly / P0:.3f} atm"
        f" = {(gasonly - P0) / 1e5:.3f} bar gauge",
        f"  adsorbed {held(pr, T2) - pr * VOID / R / T2:.3f}, gas {pr * VOID / R / T2:.4f} mol/kg",
        *[f"  gas space {s} L/kg: {(closed_bed(T2, P0, T1, s / 1000) - P0) / 1e5:.3f} bar gauge" for s in (.7, 1.5)],
        f"  quadratic {a * b:.4f} p2^2 + {c1:.4f} p2 - {n:.4f} = 0 (atm): p2 = {root:.3f}",
        *[f"  air at {T - 273.15:.0f} C: b N2 {affinity('n2', T) * P0:.3f}, O2 {affinity('o2', T) * P0:.3f} 1/atm,"
          f" q N2 {mixture(T):.3f} mol/kg" for T in (293.15, 303.15)],
        f"lid 0.5 m: area {area:.4f} m2, force {area * (pr - P0) / 1000:.1f} kN = {area * (pr - P0) / 9.80665:.0f} kg",
        f"open bed in air, 20 to 30 C: N2 released {rel:.3f} mol/kg; 500 kg: {500 * rel:.0f} mol ="
        f" {500 * rel * R * 303.15 / P0:.2f} m3",
    ])
    plot("rebound", ["T", "bed", "gas"], [
        [c, (closed_bed(c + 273.15, P0, T1) - P0) / 1e5, P0 * ((c + 273.15) / T1 - 1) / 1e5] for c in range(5, 41)])
    project(pr - P0)
    # g: tree
    mon = MON_RATE * MON_TEST / 2
    shared = TRIP_RATE * TRIP_DAYS / 365
    paper = LEAK_RATE * FAN * mon
    real = top_event(LEAK_RATE, FAN, mon, shared)
    sep = top_event(LEAK_RATE, FAN + shared, mon, 0)
    mon4 = MON_RATE * .25 / 2
    sep4 = top_event(LEAK_RATE, FAN + shared, mon4, 0)
    every = LEAK_RATE * (FAN + shared)                      # enriched, warned or not
    save("g_tree", [
        f"monitor: {mon:.4f} (exact mean {pfd(MON_RATE, MON_TEST):.4f}); breaker open unseen: {shared:.5f}",
        f"report: {paper:.3e} 1/yr = once in {1 / paper:.0f} yr",
        f"fan and monitor {FAN * mon:.2e}; with breaker {FAN * mon + shared:.3e}",
        f"with the shared breaker: {real:.3e} 1/yr = once in {1 / real:.0f} yr; ratio {real / paper:.1f}",
        f"part of the breaker: {100 * shared / (shared + FAN * mon):.0f} %",
        f"separate circuits, power loss alarms: {sep:.3e} = once in {1 / sep:.0f} yr; better by {real / sep:.1f}",
        f"and monitor tested every 3 months ({mon4:.5f}): {sep4:.3e} = once in {1 / sep4:.0f} yr; better by {real / sep4:.0f}",
        f"in 20 years: report {-math.expm1(-20 * paper):.5f}, real {-math.expm1(-20 * real):.4f}, final {-math.expm1(-20 * sep4):.5f}",
        f"OR of 0.05 and 0.08: exact {1 - .95 * .92:.4f}, sum {.13:.2f}",
        f"second monitor on the same breaker (pair {sum(pair(MON_RATE, 1, BETA)):.5f}): "
        f"{top_event(LEAK_RATE, FAN, sum(pair(MON_RATE, 1, BETA)), shared):.3e}",
        f"  saves {real - top_event(LEAK_RATE, FAN, sum(pair(MON_RATE, 1, BETA)), shared):.2e} against {real - sep:.2e};"
        f" per unit of cost (3 and 2): {(real - top_event(LEAK_RATE, FAN, sum(pair(MON_RATE, 1, BETA)), shared)) / 3:.2e},"
        f" {(real - sep) / 2:.2e}",
        f"power loss seen at once: tested yearly {LEAK_RATE * FAN * mon:.2e}, every 3 months {LEAK_RATE * FAN * mon4:.2e}",
        f"enriched, warned or not, separate circuits: {every:.3e} 1/yr = {every / sep4:.0f} times the unwarned",
        f"breaker checked every day (mean half a day): {top_event(LEAK_RATE, FAN, mon, TRIP_RATE * .5 / 365):.3e}",
    ])
    # h: layers
    ind, com = pair(MON_RATE, 1, BETA)
    tm = 2 / 8760
    best = math.sqrt(2 * tm / MON_RATE)
    inj = lambda nu, here: nu * here * .1 * .5                                 # noqa: E731
    save("h_layers", [
        f"one monitor {mon:.4f}; two independent {mon ** 2:.6f} (product of means), {(MON_RATE) ** 2 / 3:.6f} (true mean)",
        f"with beta {BETA}: independent {ind:.6f} + shared {com:.4f} = {ind + com:.5f}; ratio {mon / (ind + com):.1f}"
        f" instead of {mon / (MON_RATE ** 2 / 3):.0f}",
        f"test takes 2 h = {tm:.3e} yr: best interval {best:.4f} yr = {365 * best:.0f} days, sum {MON_RATE * best / 2 + tm / best:.5f}",
        f"example 3 layers: 0.1 x 0.1 x 0.1 x 0.01 = {.1 * .1 * .1 * .01:.1e}",
        f"needed: target 1e-5 with nu0 0.1 and valve 0.01, operator 0.1: {1e-5 / (.1 * .1):.1e}; t_p for 0.001 at 0.05: {.001 * 2 / .05:.3f} yr",
        f"individual risk, first design: presence 1 h/day {inj(real, 1 / 24):.2e}, present for repair {inj(real, 1):.2e}",
        f"separate circuits {inj(sep, 1):.2e}; final design {inj(sep4, 1):.2e}",
        f"presence 1 h/day: separate {inj(sep, 1 / 24):.2e}, final {inj(sep4, 1 / 24):.2e}",
        f"enriched, alarm works, person called in: {inj(every, 1):.2e}; with automatic isolation that fails"
        f" 1 time in {1 / SHUT:.0f}: {inj(every * SHUT, 1):.2e}; with the unwarned part {inj(every * SHUT + sep4, 1):.2e}",
        f"vessels: 3 x 2e-6 to 6e-6 = {3 * 2e-6:.0e} to {3 * 6e-6:.1e} 1/yr; present 1 h/day: {3 * 6e-6 / 24:.2e}",
    ])
    plot("pfd", ["tp", "one", "two", "beta"], [
        [m, MON_RATE * m / 24, (MON_RATE * m / 12) ** 2 / 3, sum(pair(MON_RATE, m / 12, BETA))]
        for m in [1 + .25 * k for k in range(0, 93)]])
    saw = []
    for k in range(3):
        saw += [[k + j / 20, 100 * MON_RATE * j / 20] for j in range(21)]
    plot("saw", ["t", "q"], saw)
    # i: time
    ta, tl = (60 * time_to(y, natural, PRODUCT, YP, ROOM) for y in (.22, HI))
    ts = 60 * time_to(.225, natural, PRODUCT, YP, ROOM)
    save("i_time", [
        f"fan off, {natural:.0f} m3/h: end {steady(natural, PRODUCT, YP):.4f}; to 22 %: {ta:.1f} min, 22.5 %: {ts:.1f},"
        f" {HI}: {tl:.1f} min",
        f"margin from 22 %: {tl - ta:.1f} min; from 22.5 %: {tl - ts:.1f} min",
        f"rate at the start {100 * PRODUCT * (YP - Y0) / ROOM / 60:.3f} % per min; approximate 23.5: "
        f"{60 * ROOM * (HI - Y0) / PRODUCT / (YP - Y0):.1f} min",
        f"response 8 min: alarm must come before {100 * after((tl - 8) / 60, natural, PRODUCT, YP, ROOM):.2f} %",
        f"ventilating after isolation, 720 m3/h, from 26 % to 23.5 %: "
        f"{60 * ROOM / 720 * math.log((.26 - Y0) / (HI - Y0)):.1f} min",
        f"  same with {natural:.0f} m3/h: {60 * ROOM / natural * math.log((.26 - Y0) / (HI - Y0)):.0f} min",
        f"rate at 22 %: {100 * (steady(natural, PRODUCT, YP) - .22) / (60 * ROOM / (natural + PRODUCT)):.3f} % per min;"
        f" reading that reaches 22 % {tl - ta - 8:.2f} min later: {100 * after((tl - 8) / 60, natural, PRODUCT, YP, ROOM):.2f} %",
        f"reserve 12 m3 at a demand of 8 m3/h: {12 / 8 * 60:.0f} min",
    ])
    # examples and exercises
    c, store = released(HI, 1.0), gas_out(.040, 137e5)
    feed2, out2, yw2 = waste(12, .93, .30)
    save("x_exercises", [
        f"store of 90 m3 with 40 L cylinders at 137 bar abs: gas {store:.3f} m3, y ="
        f" {1 - (1 - Y0) * math.exp(-store / 90):.4f}; smallest room {store / c:.0f} m3",
        f"1: 0.02 1/yr, 15 yr: {-math.expm1(-.3):.4f}",
        f"2: leak 5 m3/h: air {air_needed(5, YP, HI):.0f}; room 40 m3 {air_needed(5, YP, HI) / 40:.1f} per h; "
        f"no air: {60 * 40 / 5 * released(HI):.1f} min",
        f"3: product 12, recovery 0.30: feed {feed2:.1f}, waste {out2:.1f}, O2 {yw2:.4f}, air for 19.5 {air_needed(out2, yw2, LO):.0f}",
        f"4: 0.5 m3, 5 bar abs: {expansion(5e5, .5) / 1e6:.4f} MJ, distance {distance(expansion(5e5, .5)):.1f} m",
        f"5: 2 of 3 fail, q = 0.02: {3 * .02 ** 2 * .98 + .02 ** 3:.6f}, approx {3 * .02 ** 2:.4f}; one: {.02}",
        f"6: PFD 0.01 with 0.04 1/yr: t_p {.02 / .04:.2f} yr",
        f"7: tree 0.2 x (0.01 x 0.05 + 0.001) = {.2 * (.01 * .05 + .001):.1e}; without shared {.2 * .01 * .05:.1e}",
        f"8: 92 dBA: {8 * 2 ** (-7 / 3):.2f} h; 1 h = {1 / (8 * 2 ** (-7 / 3)):.2f}; two of them {10 * math.log10(2) + 92:.1f}",
        f"9: time for 10 min margin: leak {PRODUCT / 2} m3/h, fan off: 22 % {60 * time_to(.22, natural, 10, YP, ROOM):.1f},"
        f" 23.5 % {60 * time_to(HI, natural, 10, YP, ROOM):.1f} min; end {steady(natural, 10, YP):.4f}",
        f"5b: fan sets the flow out, 720: {Y0 + 20 / 720 * (YP - Y0):.4f} against {steady(720, 20, YP):.4f}",
        *[f"recovery {r}: air for 19.5 {air_needed(waste(20, YP, r)[1], waste(20, YP, r)[2], LO):.0f}" for r in (.25, .5)],
        f"self test: ratio needed for leak doubled is doubled: {air_needed(40, YP, HI):.0f}",
    ])
    rec = lambda v, u, n: {"value": v, "unit": u, "note": n, "tag": "computed",             # noqa: E731
                           "source": "companion/ch40/risk40.py", "retrieved": TODAY}
    publish("ch40", {
        "ventilation_per_leak_93": rec(round(need / PRODUCT, 2), "", "fresh air / leak of 93 % oxygen so that a mixed room stays at 23.5 %"),
        "release_per_room_volume_93": rec(round(crit, 4), "", "released 93 % oxygen / room volume at 23.5 %, no ventilation"),
        "unwarned_enrichment_shared_breaker": rec(real, "1/yr", "teaching example: leak, no fan, no alarm; shared breaker"),
        "unwarned_enrichment_final": rec(sep4, "1/yr", "teaching example: separate circuits, monitor tested every 3 months"),
    })


if __name__ == "__main__":
    main()
