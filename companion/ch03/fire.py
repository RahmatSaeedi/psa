"""Chapter 3: heat of a fire, flame temperature, enriched rooms, ignition, metals, oil films.

    python companion/ch03/fire.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, write_output  # noqa: E402

from ch03 import compression as comp  # noqa: E402
from ch03 import flame  # noqa: E402

R = flame.R
YO = constant("air_oxygen")
C0 = 273.15
E_ACT = 150e3                      # J/mol, assumed for teaching
CAL = 4.184                        # J, thermochemical calorie


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


# ---- a: heat from bonds -----------------------------------------------------
def bond_heat():
    """kJ released by CH2 + 1.5 O2 -> CO2 + H2O(g), from average bond energies."""
    broken = (constant("bond_energy_CC") + 2 * constant("bond_energy_CH")
              + 1.5 * constant("bond_energy_OO_double"))
    formed = 2 * constant("bond_energy_CO_in_CO2") + 2 * constant("bond_energy_OH")
    return broken, formed, formed - broken


def pairs(c, h, cc):
    """Thornton's rule from electron pairs. Fuel with c atoms of C, h of H, cc bonds C-C (h > 0).
    Burning one O2 breaks its 2 pairs and 2 pairs of the fuel, and makes 4 pairs O-C or O-H:
    Q = 4 <OX> - 498 - 2 <fuel>. Returns the two mean pair energies and Q, kJ/mol."""
    ox = (2 * c * constant("bond_energy_CO_in_CO2") + h * constant("bond_energy_OH")) / (4 * c + h)
    hh = 436.0 if c == 0 else 0.0                       # H2 itself: H-H, OpenStax table
    nf = h * (1 if c else 0) + cc + (h / 2 if c == 0 else 0)
    fuel = (cc * constant("bond_energy_CC") + (h if c else 0) * constant("bond_energy_CH") + hh * h / 2) / nf
    return ox, fuel, 4 * ox - constant("bond_energy_OO_double") - 2 * fuel


HEAT = flame.heat_of_ch2(constant("hdpe_heat_of_combustion"),
                         1000 * constant("water_condensation_heat_25C"))   # J/mol CH2, vapour
OIL = HEAT / 14.027                                                        # J/g


# ---- d: a room ----------------------------------------------------------------
# [start: room]
def room_steady(vent, leak, y_leak, y_in=YO):
    """Oxygen fraction after a long time; vent and leak are flows in the same unit."""
    return (vent * y_in + leak * y_leak) / (vent + leak)


def room(t, volume, vent, leak, y_leak, y_in=YO):
    """Oxygen fraction at time t: approaches the steady value with time volume/(vent+leak)."""
    y = room_steady(vent, leak, y_leak, y_in)
    return y + (y_in - y) * math.exp(-t * (vent + leak) / volume)
# [end: room]


def room_time(volume, vent, leak, y_leak, limit, y_in=YO):
    y = room_steady(vent, leak, y_leak, y_in)
    return math.inf if y <= limit else -volume / (vent + leak) * math.log((y - limit) / (y - y_in))


def leak_limit(vent, y_leak, limit, y_in=YO):
    return vent * (limit - y_in) / (y_leak - limit)


# ---- e: ignition ----------------------------------------------------------------
def tangent(T_wall, E=E_ACT):
    """Temperature (K) where the heat-production curve touches the loss line that starts at T_wall."""
    return E / (2 * R) * (1 - math.sqrt(1 - 4 * R * T_wall / E))


def strength(T_wall, E=E_ACT):
    """ln(production constant / loss constant) for which T_wall is the critical wall temperature."""
    T = tangent(T_wall, E)
    return math.log(R * T * T / E) + E / (R * T)


def critical_wall(T_ref, factor, E=E_ACT):
    """Critical wall temperature when production/loss grows by `factor`; exact, by bisection."""
    lo, hi = 250.0, 1500.0
    # strength(T_wall) = ln(K/H) decreases with T_wall: a larger K gives a lower critical T
    goal = strength(T_ref, E) + math.log(factor)
    for _ in range(80):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if strength(m, E) > goal else (lo, m)
    return m


def critical_wall_simple(T_ref, factor, E=E_ACT):
    """1/T2 = 1/T1 + (R/E) ln(factor)"""
    return 1 / (1 / T_ref + R / E * math.log(factor))


# ---- g: metals ----------------------------------------------------------------
MELT = {  # enthalpy of the liquid at the melting point minus solid at 25 C, kJ/mol: NIST (JANAF)
    "Al": (31.75104 * 0.93345 - 0.945684, 26.982, constant("aluminium_heat_of_combustion")),
    "Fe": (46.02400 * 1.809 - 10.80543, 55.845, constant("iron_heat_of_combustion")),
    "Cu": (32.84450 * 1.358 - 1.804901, 63.546, constant("copper_heat_of_combustion"))}


def burn_ratio(metal):
    """(heat of combustion, heat to melt, ratio), kJ/g"""
    H, M, cal = MELT[metal]
    return cal * CAL / 1000, H / M, cal * CAL / 1000 / (H / M)


def main():
    b, f, d = bond_heat()
    mol = HEAT / 1000
    fast = [flame.flame_equilibrium(y, HEAT) - C0 - 400 for y in (YO, .40)]
    save("c_index", [
        f"cotton, read from the graph: 21 % 2.25, 30 % 4.65, 40 % 13.7 cm/s; ratios {4.65 / 2.25:.1f}, {13.7 / 2.25:.1f}",
        f"thin-sheet balance, surface at 400 C: (Tf - Ts) from {fast[0]:.0f} to {fast[1]:.0f}: x{fast[1] / fast[0]:.2f}",
    ])
    save("a_heat", [
        f"bonds of CH2 + 1.5 O2: broken {b:.0f}, formed {f:.0f}, released {d:.0f} kJ/mol CH2",
        f"  per mol O2 {d / 1.5:.0f} kJ; per g O2 {d / 1.5 / 31.998:.2f} kJ",
        f"polyethylene {constant('hdpe_heat_of_combustion') / 1000:.1f} kJ/g gross = "
        f"{constant('hdpe_heat_of_combustion') * 14.027 / 1000:.1f} kJ/mol; water as vapour {mol:.1f} kJ/mol"
        f" = {OIL / 1000:.2f} kJ/g fuel = {mol / 1.5 / 31.998:.2f} kJ/g O2; {mol / 1.5:.0f} kJ/mol O2",
        f"  bonds against measured {100 * (d / mol - 1):+.1f} %",
        *[f"pairs, {name}: O with C or H {ox:.1f}, fuel {fu:.1f} kJ/mol; per O2 {q:.0f} kJ"
          for name, (ox, fu, q) in (("CH2", pairs(1, 2, 1)), ("CH4", pairs(1, 4, 0)), ("H2", pairs(0, 2, 0)))],
        f"same for CH2 if the two pairs of O2 were as strong as the other bonds of O:"
        f" {2 * pairs(1, 2, 1)[0] - 2 * pairs(1, 2, 1)[1]:.0f} kJ per O2",
        f"13.1 kJ/g O2 x 1.429 kg/Nm3 = {13.1 * 1.4290:.1f} MJ per Nm3 of O2",
        f"product 10 Nm3/h at 93 %: {9.3 * 13.1 * 1.4290 / 3.6:.0f} kW if all of it burns",
        f"room of 50 m3 at 20 C: O2 {50 * YO * 101.325 / R / 293.15 * 31.998:.1f} kg,"
        f" {50 * YO * 101.325 / R / 293.15 * 31.998 * 13.1:.0f} MJ",
        f"air 50 m3 with 1 kg polyethylene: O2 needed {1000 / 14.027 * 1.5 * 31.998 / 1000:.2f} kg",
    ])

    ys = (0.15, 0.175, YO, 0.235, 0.30, 0.40, 0.60, 0.93, 1.0)
    # 0.93: rest taken as N2 (4.3 % Ar + 2.7 % N2 in the product)
    rows = [(y, flame.flame_equilibrium(y, HEAT) - C0, flame.flame_complete(y, HEAT) - C0) for y in ys]
    cb, cn = 55.0 + 44.0, 33.5
    air = flame.flame_simple(YO, HEAT, cb, cn)
    save("b_flame", [
        "O2 share   equilibrium  complete combustion   simple   (C)   N2 per CH2",
        "(complete combustion: nan above 3500 K, the end of the gas data)",
        *[f"{y:7.4f}  {a:9.0f}  {c if c < 3500 - C0 else math.nan:14.0f}  {flame.flame_simple(y, HEAT, cb, cn) - C0:14.0f}"
          f"  {1.5 * (1 - y) / y:14.2f}" for y, a, c in rows],
        f"simple, air: N2 {1.5 * (1 - YO) / YO:.2f} mol, heat capacity {cb:.0f} + "
        f"{1.5 * (1 - YO) / YO * cn:.0f} J/K; rise {air - 298.15:.0f} K",
        f"  share of N2 in the heat capacity {1.5 * (1 - YO) / YO * cn / (cb + 1.5 * (1 - YO) / YO * cn):.2f}",
        f"simple, 23.5 %: N2 {1.5 * .765 / .235:.2f} mol, heat capacity {1.5 * .765 / .235 * cn:.0f} + {cb:.0f}",
        *[f"mean cp from 25 C to {T} K: " + ", ".join(
            f"{k} {(flame.h(k, T) - flame.h(k, 298.15)) / (T - 298.15):.1f}" for k in ("CO2", "H2O", "N2"))
          for T in (2265, 3107)],
        f"polyethylene in O2: 1 atm {flame.flame_equilibrium(1, HEAT):.0f} K, "
        f"3000 psia {flame.flame_equilibrium(1, HEAT, P=204.1):.0f} K",
        f"  O2 at 151.3 bar {flame.flame_equilibrium(1, HEAT, P=149.3) - C0:.0f} C",
        f"methane: air {flame.flame_equilibrium(.21, 802300, hc=4):.0f} K, O2 {flame.flame_equilibrium(1, 802300, hc=4):.0f} K",
        "burnt gas in pure O2 at 1 atm (mole fractions): " + ", ".join(
            f"{k} {v:.3f}" for k, v in sorted(flame.equilibrium(flame.flame_equilibrium(1, HEAT), 1, 1.0)[0].items(),
                                              key=lambda kv: -kv[1]) if v > .005),
    ])

    vent, vol = 300.0, 50.0
    save("d_room", [
        f"50 m3, 6 changes per hour, leak 5 m3/h of 93 %: {100 * room_steady(vent, 5, .93):.2f} %",
        f"  time constant {60 * vol / (vent + 5):.1f} min; largest leak for 23.5 %: {leak_limit(vent, .93, .235):.1f} m3/h",
        f"0.5 change per hour, leak 5: steady {100 * room_steady(25, 5, .93):.1f} %, time constant"
        f" {60 * vol / 30:.0f} min, 23.5 % after {60 * room_time(vol, 25, 5, .93, .235):.1f} min;"
        f" largest leak {leak_limit(25, .93, .235):.2f} m3/h",
        f"no ventilation, leak 5: 23.5 % after {60 * room_time(vol, 1e-9, 5, .93, .235):.1f} min",
        f"  simple slope: {60 * vol * (.235 - YO) / (5 * (.93 - YO)):.1f} min",
        f"cylinder 40 L at 150 bar gauge, 20 C, into the room at 20 C: {40 * 150 / 1.01325 / 1000:.2f} m3,"
        f" ideal gas; O2 {100 * (1 - (1 - YO) * math.exp(-40 * 150 / 1.01325 / 1000 / vol)):.1f} %",
        f"  300 m3/h then brings it to 23.5 % in {60 * vol / 300 * math.log((1 - (1 - YO) * math.exp(-40 * 150 / 1.01325 / 1000 / vol) - YO) / (.235 - YO)):.1f} min",
        f"waste gas 13 % O2: largest flow for 19.5 % with 300 m3/h: {leak_limit(vent, .13, .195):.0f} m3/h",
        f"exercise: 30 m3, 60 m3/h, leak 3 of 93 %: {100 * room_steady(60, 3, .93):.2f} %,"
        f" limit leak {leak_limit(60, .93, .235):.2f}, 23.5 % after {60 * room_time(30, 60, 3, .93, .235):.1f} min,"
        f" ventilation needed {3 * (.93 - .235) / (.235 - YO):.0f} m3/h",
    ])

    T1 = 400 + C0
    lines = [f"wall 400 C critical at p(O2) = 0.21 bar: R T^2/E = {R * T1**2 / E_ACT:.1f} K,"
             f" exact {tangent(T1) - T1:.1f} K"]
    for name, k in (("0.235/0.2095", .235 / YO), ("1.0 bar", 1 / .21), ("5.6 bar", 5.6 / .21), ("151 bar", 151.3 / .21),
                    ("layer twice as thick", 2), ("ten times as thick", 10)):
        lines.append(f"{name:22s} x{k:7.2f}: critical wall {critical_wall_simple(T1, k) - C0:5.0f} C (simple),"
                     f" {critical_wall(T1, k) - C0:5.0f} C (exact)")
    lines.append(f"rate at 2077 K against 2265 K, E 150 kJ/mol: {math.exp(-E_ACT / R * (1 / 2077 - 1 / 2265)):.2f}")
    lines.append(f"rate at 410 C against 400 C: {math.exp(E_ACT / R * (1 / 673.15 - 1 / 683.15)):.2f}")
    save("e_ignition", lines)

    p1, T0 = comp.ATM, 293.15
    lines = ["gauge bar   ratio   gamma 1.4   cp(T)   mixed (C)"]
    for gauge in (5, 18, 50, 150, 200):
        r = (gauge + p1) / p1
        lines.append(f"{gauge:7d}  {r:8.2f}  {comp.ideal(r, T0) - C0:8.0f}  {comp.variable(r, T0) - C0:8.0f}"
                     f"  {comp.filled(r, T0) - C0:8.0f}")
    r = (150 + p1) / p1
    T2 = comp.variable(r, T0)
    n, q = comp.slug(p1, T0, T2, 1.0, .003)
    nist = 1000 * math.exp((204.633 - 201.76 + R * math.log(15 / 15.1325)) / 35.3)
    c_fat = 2.0
    lines += [
        f"exponent 0.4/1.4 = {0.4 / 1.4:.4f}; ln ratio {math.log(r):.3f}",
        f"heating share of ln P in the first 10 % of the pressure rise: {math.log((p1 + 15) / p1) / math.log(r):.2f}",
        f"cp of O2: 20 C {flame.cp('O2', T0):.1f}, 800 C {flame.cp('O2', 1073):.1f} J/(mol K)",
        f"NIST real-gas entropy route: {nist - C0:.0f} C",
        f"slug: {n * 1000:.3f} mmol, {q:.1f} J down to 20 C; cooling to 225 C"
        f" {n * (flame.h('O2', T2) - flame.h('O2', 498.15)):.1f} J",
        f"length of 1 m at the end: {1000 * p1 / (150 + p1) * T2 / T0:.0f} mm",
        f"mean cp from 20 C to T2: {q / n / (T2 - T0):.1f} J/(mol K)",
        f"loss time: 20 C, 1 atm {comp.loss_time(T0, p1, .003):.3f} s; at the end {comp.loss_time(T2, 150 + p1, .003):.2f} s",
        f"10 mg grease to 225 C: {.01 * c_fat * 205:.1f} J; it releases {.01 * OIL:.0f} J = {.01 * OIL / q:.0f} x gas",
    ]
    times = (.01, .02, .05, .1, .2, .5, 1, 2, 3, 5, 10, 20, 30)
    lines.append("opening time (s): peak at 150 bar, at 5 bar (C); hose 6 mm")
    for t in times:
        lines.append(f"  {t:6.2f}  {comp.pressurise(p1, 150 + p1, t, T0, .003) - C0:6.0f}"
                     f"  {comp.pressurise(p1, 5 + p1, t, T0, .003) - C0:6.0f}")
    lines.append(f"hose 12 mm, 1 s: {comp.pressurise(p1, 150 + p1, 1, T0, .006) - C0:.0f} C;"
                 f" 3 mm, 1 s: {comp.pressurise(p1, 150 + p1, 1, T0, .0015) - C0:.0f} C")
    r2 = (50 + p1) / p1
    lines.append(f"example: 50 bar gauge at 35 C start: gamma 1.4 {comp.ideal(r2, 308.15) - C0:.0f}, cp(T) {comp.variable(r2, 308.15) - C0:.0f};"
                 f" two steps from 50 to 150: ratio {(150 + p1) / (50 + p1):.2f},"
                 f" {comp.ideal((150 + p1) / (50 + p1), T0) - C0:.0f} C")
    r3 = (200 + .805 * p1) / (.805 * p1)
    lines.append(f"Kabul 200 bar gauge, 0.805 atm: ratio {r3:.0f}, {comp.ideal(r3, T0) - C0:.0f}, {comp.variable(r3, T0) - C0:.0f} C;"
                 f" sea level {comp.ideal((200 + p1) / p1, T0) - C0:.0f}, {comp.variable((200 + p1) / p1, T0) - C0:.0f} C")
    k = R * math.log(r) / math.log(T2 / T0)
    lines.append(f"mean cp over ln T, 20 C to T2: {k:.2f} J/(mol K), exponent R/cp {R / k:.4f},"
                 f" ln(T2/T1) {math.log(T2 / T0):.4f}, factor {T2 / T0:.3f}")
    for n_ in (1, 2, 3, 4):
        lines.append(f"  {n_} equal steps to 151 bar: ratio {r ** (1 / n_):.3f}, {comp.ideal(r ** (1 / n_), T0) - C0:.0f} C; pressures "
                     + ", ".join(f"{p1 * r ** (i / n_):.2f}" for i in range(1, n_ + 1)) + " bar absolute")
    lines.append(f"  steps for 150 C: {math.log(r) / 3.5 / math.log(423.15 / T0):.2f}")
    for Tig in (225, 520):
        lines.append(f"pressure for {Tig} C from 20 C, gamma 1.4: ratio {((Tig + C0) / T0) ** 3.5:.1f}"
                     f" = {((Tig + C0) / T0) ** 3.5 * p1 - p1:.1f} bar gauge")
    save("f_compression", lines)

    grease = .01 * OIL
    lines = ["metal   burns kJ/g   to melt kJ/g   burn ratio   smallest returned share"]
    for m in MELT:
        c, h, B = burn_ratio(m)
        lines.append(f"{m}  {c:8.2f}  {h:8.3f}  {B:8.1f}  {100 / B:8.1f} %   with 10 % returned: x{.1 * B:.2f} per layer")
    al, fe = burn_ratio("Al"), burn_ratio("Fe")
    lines += [
        f"grease 10 mg: {grease:.0f} J; 10 % melts Al {1000 * .1 * grease / 1000 / al[1]:.0f} mg -> burns to {.1 * grease * al[2]:.0f} J",
        f"  Fe {.1 * grease / fe[1]:.0f} mg -> {.1 * grease * fe[2]:.0f} J;"
        f"  Cu {.1 * grease / burn_ratio('Cu')[1]:.0f} mg -> {.1 * grease * burn_ratio('Cu')[2]:.0f} J",
        f"five layers of Al: x{(.1 * al[2]) ** 5:.0f}; Fe x{(.1 * fe[2]) ** 5:.2f}",
        f"particle of iron: v^2/2c with c = 450 J/(kg K): " + ", ".join(
            f"{v} m/s {v * v / 2 / 450:.0f} K" for v in (30, 60, 244, 320)),
    ]
    save("g_metals", lines)

    lim = constant("oxygen_clean_limit")
    area = math.pi * .006 * 1.0
    save("h_clean", [
        f"film of {lim:.0f} mg/m2, density 900 kg/m3: {lim / 900:.2f} um; heat {lim * OIL / 1e6:.2f} kJ/m2",
        f"steel wall 3 mm: {lim * OIL / 1000 / (7850 * .003 * 450):.2f} K;"
        f" polymer film 0.1 mm (2000 kg/m3, 1000 J/kg K): {lim * OIL / 1000 / (2000 * 1e-4 * 1000):.0f} K",
        f"10 mg on 1 cm2: {10 / 1e-4 / 1000:.0f} g/m2 = {10 / 1e-4 / lim:.0f} x limit; steel 1 mm: {10 / 1e-4 * OIL / 1000 / (7850 * .001 * 450):.0f} K",
        f"hose 6 mm x 1 m: {area * 1e4:.0f} cm2, limit {area * lim:.1f} mg; 10 mg spread = {10 / area:.0f} mg/m2",
        f"oil in air 0.01 mg/m3, 500 m3/h, 8000 h: {.01 * 500 * 8000 / 1000:.0f} g; 3 mg/m3: {3 * 500 * 8000 / 1e6:.0f} kg",
        f"oxygen 40 m3/h, 0.01 mg/m3, 8000 h: {.01 * 40 * 8000 / 1000:.1f} g = {.01 * 40 * 8000 / lim:.0f} m2 of film at the limit",
        f"tank 0.8 m x 2 m: area {math.pi * .8 * 2 + 2 * math.pi * .16:.2f} m2, limit {(math.pi * .8 * 2 + 2 * math.pi * .16) * lim / 1000:.2f} g;"
        f" oil pool 2 g on 20 cm2 = {2 / 20e-4:.0f} g/m2",
        f"O2 needed to burn 10 mg: {.01 / 14.027 * 1.5 * 1000:.2f} mmol; in the slug {n * 1000:.2f} mmol,"
        f" in the full 1 m hose {n * 1000 * r:.0f} mmol",
    ])

    # plots
    def table(name, header, rows_):
        folder = os.path.join(ROOT, "diagrams", "data")
        with open(os.path.join(folder, name), "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(header)
            w.writerows([[f"{v:.5g}" for v in row] for row in rows_])

    table("ch03-flame.csv", ("y", "eq", "simple"), [
        (100 * y, flame.flame_equilibrium(y, HEAT) - C0, flame.flame_simple(y, HEAT, cb, cn) - C0)
        for y in [.15 + .0125 * i for i in range(69)]])
    # read by eye from the graph in AIGA 005/10, p. 6
    table("ch03-cotton.csv", ("y", "v"), [(20, 2.0), (25, 3.3), (30, 4.65), (33.5, 5.5), (35.5, 6.4), (37.3, 8.0),
                                          (38.5, 10.6), (40, 13.7), (41, 16)])
    table("ch03-room.csv", ("t", "low", "high"), [
        (m, 100 * room(m / 60, vol, 25, 5, .93), 100 * room(m / 60, vol, 300, 5, .93)) for m in range(0, 241, 4)])
    Tc = tangent(T1)
    top = Tc - T1
    table("ch03-ignition.csv", ("T", "make", "mid", "low", "high"), [
        (T, math.exp(E_ACT / R * (1 / Tc - 1 / (T + C0))), (T + C0 - T1) / top, (T + C0 - T1 + 12) / top,
         (T + C0 - T1 - 8) / top) for T in [380 + 1.5 * i for i in range(69)]])
    table("ch03-opening.csv", ("t", "high", "low"), [
        (t, comp.pressurise(p1, 150 + p1, t, T0, .003) - C0, comp.pressurise(p1, 5 + p1, t, T0, .003) - C0)
        for t in [.01 * 10 ** (i / 10) for i in range(36)]])

    def rec(value, unit, note):
        return {"value": round(value, 4), "unit": unit, "tag": "computed", "retrieved": "2026-12-24",
                "note": note, "source": "companion/ch03/fire.py"}
    publish("ch03", {
        "oil_heat_of_combustion_net": rec(OIL / 1000, "kJ/g", "CH2 chain, water as vapour"),
        "trapped_gas_temperature_150bar": rec(T2 - C0, "C", "oxygen from 1 atm and 20 C to 150 bar gauge, no heat loss, cp(T)"),
        "trapped_gas_temperature_5bar": rec(comp.variable((5 + p1) / p1, T0) - C0, "C", "same, to 5 bar gauge"),
        "room_leak_limit_per_ventilation": rec(leak_limit(1, .93, .235), "", "leak of 93 % oxygen that gives 23.5 %, per unit of ventilation flow"),
    })


if __name__ == "__main__":
    main()
