"""Chapter 1: lungs, bedside mixing, the hospital network, the reserve time.

    python companion/ch01/hospital.py

Pressures in the network are gauge pressures in bar; flows are litres per minute of gas
measured at 20 C and 1 atm. The small hospital of this chapter is invented (ledger).
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
ATM = constant("standard_sea_level_pressure") / 1e5        # bar
MMHG = constant("unit_mmhg") / 1000                        # kPa
Y_AIR, Y_N2, Y_AR = constant("air_oxygen"), constant("air_nitrogen"), constant("air_argon")
P_WATER = constant("airway_water_pressure") * MMHG         # kPa
P_CO2 = constant("alveolar_co2_pressure") * MMHG           # kPa
RQ = constant("respiratory_quotient")
P50, HILL = constant("haemoglobin_p50") * MMHG, constant("haemoglobin_hill_exponent")

SUPPLY, NEED = 4.2, 3.7            # bar gauge: plant room, smallest pressure at the ward
OTHER, BEDS, PER_BED = 110.0, 16, 10.0
PLANT = 400.0                      # L/min at 93 %


def keep(name, lines):
    write_output(__file__, name, [s for x in lines for s in (textwrap.wrap(x, 78, subsequent_indent="    ")
                                                             if len(x) > 78 else [x])])


# ---------------------------------------------------------------- lesson a
def air_pressure(height):
    """kPa, standard atmosphere up to 11 km."""
    t0, lapse = constant("standard_sea_level_temperature"), constant("standard_lapse_rate")
    power = constant("standard_gravity") * constant("molar_mass_dry_air") / (constant("gas_constant") * lapse)
    return ATM * 100 * (1 - lapse * height / t0) ** power


# [start: lungs]
def alveolar(total, fraction=Y_AIR, co2=P_CO2):
    """Partial pressure of oxygen in the alveoli (kPa); total = air pressure (kPa)."""
    return fraction * (total - P_WATER) - co2 / RQ


def saturation(p):
    """Share of the binding sites of haemoglobin that hold oxygen (Hill)."""
    return p ** HILL / (P50 ** HILL + p ** HILL)
# [end: lungs]


def alveolar_exact(total, fraction=Y_AIR, co2=P_CO2):
    """The same with a nitrogen balance: less gas leaves the lungs than enters."""
    return fraction * (total - P_WATER) - co2 * (fraction + (1 - fraction) / RQ)


def content(p, hb=15.0):
    """mL of oxygen in 1 dL of blood: bound, dissolved."""
    return (constant("haemoglobin_capacity") * hb * saturation(p),
            constant("blood_oxygen_solubility") * p / MMHG)


# ---------------------------------------------------------------- lesson b
def inspired(flow, purity, inhaled):
    """Oxygen fraction the patient inhales; inhaled = flow drawn in (L/min)."""
    if flow >= inhaled:
        return purity
    return (flow * purity + (inhaled - flow) * Y_AIR) / inhaled


# ---------------------------------------------------------------- lesson d
def flow_at_purity(y, removal):
    """Product flow when the plant removes `removal` L/min of nitrogen, no oxygen lost."""
    return removal / (y / Y_AIR - 1)


# ---------------------------------------------------------------- lesson e
K1, K2 = 1.0e-5, 1.5e-5            # bar/(L/min)^2, found from the two tests below


# [start: network]
def ward_pressure(ward, other, k1=K1, k2=K2, supply=SUPPLY):
    """Pressure at the last ward: the main line carries both flows, the branch one."""
    return supply - k1 * (ward + other) ** 2 - k2 * ward ** 2


def ward_limit(other, k1=K1, k2=K2, supply=SUPPLY, need=NEED):
    """Largest flow to the last ward that leaves the pressure `need` there."""
    a, b, c = k1 + k2, 2 * k1 * other, k1 * other ** 2 - (supply - need)
    return (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a)
# [end: network]


def ward_pressure_exact(ward, other, k1=K1, k2=K2, supply=SUPPLY):
    """Isothermal gas whose density follows the pressure: P1^2 - P2^2 = 2 P_ref K V^2.
    K is the constant at the density of the plant room."""
    ps = supply + ATM
    sq = ps ** 2 - 2 * ps * (k1 * (ward + other) ** 2 + k2 * ward ** 2)
    return math.sqrt(sq) - ATM


def refit_exact(low=100.0, high=200.0, drop1=.25, drop2=.55, supply=SUPPLY):
    """The two constants found from the same two tests, but with the expanding-gas relation:
    every pressure drop is replaced by (Ps^2 - P2^2) / (2 Ps)."""
    ps = supply + ATM
    d1, d2 = ((ps ** 2 - (ps - d) ** 2) / (2 * ps) for d in (drop1, drop2))
    k1 = (d2 - d1) / (high ** 2 - low ** 2)
    return k1, d1 / low ** 2 - k1


def tube_friction(flow, diameter=.012):
    """Reynolds number and Darcy friction factor of oxygen in new copper tube (Colebrook)."""
    rho_n = 0.032 * ATM * 1e5 / (constant("gas_constant") * 293.15)
    re = 4 * rho_n * flow / 60000 / (math.pi * diameter * constant("oxygen_viscosity_20c"))
    x = 6.0                                                 # x = 1/sqrt(f)
    for _ in range(50):
        x = -2 * math.log10(constant("new_copper_tube_roughness") / diameter / 3.7 + 2.51 * x / re)
    return re, 1 / x ** 2


def ward_pressure_friction(ward, other, supply=SUPPLY):
    """The two tests read with a constant that follows the friction factor of a 12 mm tube."""
    def g(v):
        return tube_friction(v)[1] * v * v if v else 0.0
    a1 = (.55 - .25) / (g(200) - g(100))
    a2 = .25 / g(100) - a1
    return supply - a1 * g(ward + other) - a2 * g(ward)


def pipe_constant(length, diameter, f=0.03, pressure=SUPPLY):
    """K in bar/(L/min)^2 from Darcy-Weisbach. length, diameter in m; oxygen, 20 C."""
    rt = constant("gas_constant") * 293.15
    rho_n = 0.032 * ATM * 1e5 / rt
    rho = 0.032 * (pressure + ATM) * 1e5 / rt
    k_si = 8 * f * length * rho_n ** 2 / (math.pi ** 2 * diameter ** 5 * rho)
    return k_si / 1e5 / 60000 ** 2


# ---------------------------------------------------------------- lesson f
def reserve(volume, high, low, flow):
    """Minutes: gas released between two pressures (bar) divided by the flow (L/min)."""
    return volume * (high - low) / (ATM * flow)


def lines_a():
    out = ["place         P(kPa)  P_O2 inspired  alveolar(kPa) (mmHg)  saturation"]
    rows = []
    for name, h in (("sea level", 0), ("Herat", constant("elevation_herat")), ("Kabul", constant("elevation_kabul"))):
        p = air_pressure(h)
        a = alveolar(p)
        rows.append((p, a, saturation(a)))
        out.append(f"{name:12s} {p:7.1f} {Y_AIR * (p - P_WATER):12.2f} {a:14.2f} {a / MMHG:8.1f} {saturation(a):10.3f}")
    sea, kab = air_pressure(0), air_pressure(constant("elevation_kabul"))
    f = (alveolar(sea) + P_CO2 / RQ) / (kab - P_WATER)
    b, d = content(alveolar(sea))
    b2, d2 = content(alveolar(sea, .93))
    out += [f"water {P_WATER:.2f} kPa, CO2 {P_CO2:.2f} kPa, CO2/R {P_CO2 / RQ:.2f} kPa, P50 {P50:.2f} kPa",
            f"sea level, exact equation: {alveolar_exact(sea):.2f} kPa ({alveolar_exact(sea) / MMHG:.0f} mmHg)",
            f"fraction in Kabul for the alveolar pressure of sea level: {f:.3f}",
            f"oxygen in blood, air: bound {b:.1f}, dissolved {d:.2f} mL/dL",
            f"oxygen in blood, 93 % inspired: alveolar {alveolar(sea, .93):.1f} kPa, bound {b2:.1f}, "
            f"dissolved {d2:.2f} mL/dL",
            "patient: " + "; ".join(f"{p} kPa S {saturation(p):.3f} content {sum(content(p)):.1f} mL/dL" for p in (5.33, 8.0)),
            f"healthy: 13.25 kPa content {sum(content(alveolar(sea))):.1f}, 93 % inspired {sum(content(alveolar(sea, .93))):.1f}, "
            f"rise {alveolar(sea, .93) - alveolar(sea):.1f} kPa",
            f"largest oxygen capacity of haemoglobin {4 * 22414 / constant('haemoglobin_molar_mass'):.2f} mL/g",
            f"saturation at 8 kPa {saturation(8):.3f}, at 4 kPa {saturation(4):.3f}, at 5.33 kPa {saturation(P_CO2):.3f}",
            f"Kabul with CO2 34 mmHg: {alveolar(kab, co2=34 * MMHG):.2f} kPa, "
            f"saturation {saturation(alveolar(kab, co2=34 * MMHG)):.3f}"]
    keep("a_lungs", out)
    with open(os.path.join(DATA, "ch01-saturation.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh)
        w.writerow(["p", "s"])
        for i in range(0, 161):
            w.writerow([i / 10, round(100 * saturation(i / 10), 3)])
    with open(os.path.join(DATA, "ch01-cities.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh)
        w.writerow(["p", "s"])
        w.writerows((round(a, 3), round(100 * s, 2)) for _, a, s in rows)


def lines_b():
    out = ["flow  93 %, 30 L/min   99.5 %, 30    93 %, 60"]
    for v in (1, 5, 8, 10, 15, 30):
        out.append(f"{v:4d} {inspired(v, .93, 30):14.3f} {inspired(v, .995, 30):12.3f} {inspired(v, .93, 60):12.3f}")
    out.append(f"flow of 93 % that equals 10 L/min of 99.5 %: {10 * (.995 - Y_AIR) / (.93 - Y_AIR):.2f} L/min")
    keep("b_bedside", out)
    with open(os.path.join(DATA, "ch01-mixing.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh)
        w.writerow(["v", "a", "b", "c"])
        for i in range(0, 36):
            w.writerow([i] + [round(100 * inspired(i, y, q), 3) for y, q in ((.93, 30), (.995, 30), (.93, 60))])


def lines_d():
    n = PLANT * (.93 / Y_AIR - 1)
    out = [f"nitrogen removed at 400 L/min and 93 %: {n:.0f} L/min; air {PLANT * .93 / Y_AIR:.0f} L/min"]
    out += [f"purity {y:.2f}: {flow_at_purity(y, n):6.0f} L/min, oxygen {y * flow_at_purity(y, n):5.0f}"
            for y in (.95, .93, .90, .85, .82, .5)]
    v = 480.0
    out.append(f"product 480 L/min: purity {Y_AIR * (1 + n / v):.3f}; 440 L/min: {Y_AIR * (1 + n / 440):.3f}")
    out += [f"air with an oxygen recovery of 0.40: {PLANT * .93 / (.40 * Y_AIR):.0f} L/min",
            f"smallest flow of the model (95.7 %): {flow_at_purity(.957, n):.0f} L/min; at 270 it gives {Y_AIR * (1 + n / 270):.3f}"]
    keep("d_three", out)
    with open(os.path.join(DATA, "ch01-purity.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh)
        w.writerow(["v", "y"])
        for i in range(389, 801, 4):
            w.writerow([i, round(100 * Y_AIR * (1 + n / i), 3)])


def lines_e():
    test1, test2 = ward_pressure(100, 0), ward_pressure(100, 100)
    ward = BEDS * PER_BED
    lim = ward_limit(OTHER)
    e1, e2 = refit_exact()
    exact = _bisect(lambda v: ward_pressure_exact(v, OTHER, e1, e2) - NEED, 1, 200)
    rubbed = _bisect(lambda v: ward_pressure_friction(v, OTHER) - NEED, 1, 200)
    out = [f"test 1 (ward 100, other 0): {test1:.2f} bar; test 2 (100, 100): {test2:.2f} bar",
           f"K1 = {K1:.2e}, K2 = {K2:.2e} bar/(L/min)^2",
           f"night: total {ward + OTHER:.0f}, main {K1 * (ward + OTHER) ** 2:.3f}, branch {K2 * ward ** 2:.3f}, "
           f"ward {ward_pressure(ward, OTHER):.2f} bar",
           f"main line junction {SUPPLY - K1 * (ward + OTHER) ** 2:.2f} bar",
           f"alone: limit {ward_limit(0):.1f} L/min; with {OTHER:.0f} L/min in ward 1: {lim:.1f} L/min",
           f"expanding gas, refitted: K1 = {e1:.3e}, K2 = {e2:.3e}; night {ward_pressure_exact(ward, OTHER, e1, e2):.2f} bar; "
           f"limit {exact:.1f} L/min",
           f"friction factor that falls with flow: night {ward_pressure_friction(ward, OTHER):.2f} bar; limit {rubbed:.1f} L/min",
           *(f"12 mm copper tube, {v} L/min: Re {tube_friction(v)[0]:.0f}, f {tube_friction(v)[1]:.4f}, "
             f"K {pipe_constant(150, .012, f=tube_friction(v)[1]):.2e}" for v in (100, 200, 270)),
           f"limit for 3.2 bar: {ward_limit(OTHER, need=3.2):.1f}; for a drop of 5 % ({.95 * SUPPLY:.2f} bar): "
           f"{ward_limit(OTHER, need=.95 * SUPPLY):.1f} L/min",
           f"supply 4.4 bar: {ward_limit(OTHER, supply=4.4):.1f}",
           f"second main line: {ward_limit(OTHER, k1=K1 / 4):.1f}; second branch: {ward_limit(OTHER, k2=K2 / 4):.1f}; "
           f"both: {ward_limit(OTHER, K1 / 4, K2 / 4):.1f}",
           f"second main line, pressure at night {ward_pressure(ward, OTHER, k1=K1 / 4):.2f} bar",
           f"both, pressure at night {ward_pressure(ward, OTHER, K1 / 4, K2 / 4):.2f} bar",
           f"both, junction at night {SUPPLY - K1 / 4 * (ward + OTHER) ** 2:.2f} bar",
           f"80 L/min in the ward: {ward_pressure(80, OTHER):.2f} bar",
           f"roots: {K1 + K2:.2e} V^2 + {2 * K1 * OTHER:.2e} V + {K1 * OTHER ** 2 - SUPPLY + NEED:.3f} = 0",
           f"largest total flow for 3.7 bar at the junction: {math.sqrt(.5 / K1):.0f} L/min",
           f"pipe 12 mm, 150 m, f 0.03: K = {pipe_constant(150, .012):.2e}; 15 mm: {pipe_constant(150, .015):.2e}; "
           f"ratio {(15 / 12) ** 5:.2f}"]
    keep("e_pressure", out)
    with open(os.path.join(DATA, "ch01-pressure.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh)
        w.writerow(["v", "alone", "shared", "second"])
        for i in range(0, 181, 5):
            w.writerow([i, *(round(x, 4) for x in (ward_pressure(i, 0), ward_pressure(i, OTHER),
                                                   ward_pressure(i, OTHER, k1=K1 / 4)))])


def lines_f():
    v = BEDS * PER_BED + OTHER
    tank = reserve(3000, 7.0, 4.7, v)
    cyl = reserve(12 * 47.2, 150, 7, v)
    pipe = reserve(60, 4.2, 3.7, v)
    tau = 60 * (4.2 + ATM) / (ATM * v)
    out = [f"network 60 L, 4.2 to 3.7 bar: {60 * .5 / ATM:.1f} L, {60 * pipe:.1f} s; to 3.2 bar {60 * reserve(60, 4.2, 3.2, v):.1f} s",
           f"tank 3000 L, 7.0 to 4.7 bar: {3000 * 2.3 / ATM:.0f} L, {tank:.1f} min",
           f"12 cylinders of 47.2 L, 150 to 7 bar: {12 * 47.2 * 143 / ATM:.0f} L, {cyl:.0f} min = {cyl / 60:.1f} h",
           f"one cylinder: {47.2 * 143 / ATM:.0f} L",
           f"network time constant {60 * tau:.0f} s; pressure falls to 3.7 bar in "
           f"{60 * tau * math.log((4.2 + ATM) / (3.7 + ATM)):.1f} s"]
    keep("f_time", out)


def lines_m():
    k = .12 / 60 ** 2
    out = [f"example 1: K = {k:.3e}, limit {math.sqrt(.4 / k):.1f} L/min, 90 L/min: {4.1 - k * 8100:.2f} bar"]
    kab, sea = air_pressure(constant("elevation_kabul")), air_pressure(0)
    fs = inspired(6, .93, 30)
    fk = fs * (sea - P_WATER) / (kab - P_WATER)
    out.append(f"example 2: F sea {fs:.3f}, P {fs * (sea - P_WATER):.2f} kPa, F Kabul {fk:.4f}, "
               f"same volume: inhaled {30 * kab / sea:.2f} reference L/min, flow {30 * kab / sea * (fk - Y_AIR) / (.93 - Y_AIR):.2f} L/min; "
               f"if 30 reference L/min are inhaled: {30 * (fk - Y_AIR) / (.93 - Y_AIR):.2f} L/min")
    one = 47.2 * (150 - 7) / ATM
    out.append(f"example 3: need {150 * 6 * 60:.0f} L, one cylinder {one:.0f} L, "
               f"{150 * 360 / one:.2f} cylinders; both banks {2 * math.ceil(150 * 360 / one)}")
    n = PLANT * (.93 / Y_AIR - 1)
    out += [f"exercise 2: F {inspired(4, .93, 25):.3f}, at 40 L/min inhaled {inspired(4, .93, 40):.3f}",
            f"exercise 3: Kabul alveolar, F 0.30: {alveolar(kab, .30):.1f} kPa, S {saturation(alveolar(kab, .30)):.3f}",
            f"exercise 5: other 60: {ward_limit(60):.1f} L/min; pressure at 114: {ward_pressure(ward_limit(60), 60):.2f}",
            f"exercise 6: 430 L/min purity {Y_AIR * (1 + n / 430):.3f}",
            f"exercise 7: tank for 10 min at 270: {10 * 270 * ATM / 2.3:.0f} L",
            f"self-test: tank 5 to 4.7 bar {reserve(3000, 5.0, 4.7, 270):.1f} min; "
            f"no ward 1, half flow {math.sqrt(.5 / K1):.0f}; Herat dry air O2 {Y_AIR * air_pressure(constant('elevation_herat')):.1f} kPa",
            f"exercise 6: capacity at 90 %: {flow_at_purity(.90, n):.0f}; exercise 3 inspired {.30 * (kab - P_WATER):.2f}",
            f"densities O2: {0.032 * ATM * 1e5 / (constant('gas_constant') * 293.15):.3f}, "
            f"{0.032 * (4.2 + ATM) * 1e5 / (constant('gas_constant') * 293.15):.3f} kg/m3",
            f"exponent of the standard atmosphere {constant('standard_gravity') * constant('molar_mass_dry_air') / (constant('gas_constant') * constant('standard_lapse_rate')):.3f}",
            f"exercise 4: leak 6 L/min per year {6 * 60 * 24 * 365 / 1000:.0f} m3; cylinders {6 * 60 * 24 * 365 / one:.0f}",
            f"pure oxygen, exact {alveolar_exact(sea, 1.0):.1f}, short {alveolar(sea, 1.0):.1f} kPa"]
    keep("m_examples", out)


def _bisect(fun, lo, hi):
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if fun(mid) > 0 else (lo, mid)
    return lo


def main():
    for f in (lines_a, lines_b, lines_d, lines_e, lines_f, lines_m):
        f()


if __name__ == "__main__":
    main()
