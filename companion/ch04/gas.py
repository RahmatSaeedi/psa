"""Chapter 4, all lessons except d (argon.py): moles, pressure, gas law, partial pressure,
reference conditions, dry and wet basis, altitude, real gas, uncertainty.

    python companion/ch04/gas.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, load_constants, publish, write_output  # noqa: E402

C = {k: v["value"] for k, v in load_constants().items()}
R = C["gas_constant"]
ATM = C["standard_sea_level_pressure"]          # Pa
BAR = 1e5
ZERO = 273.15
Y = {"N2": C["air_nitrogen"], "O2": C["air_oxygen"], "Ar": C["air_argon"]}
M = {"N2": C["molar_mass_nitrogen"], "O2": C["molar_mass_oxygen"], "Ar": C["molar_mass_argon"]}


# ---- lesson a: counting and weighing ------------------------------------------------
def mean_molar_mass(y):
    """kg/mol of a mixture; y: mole fractions (they are normalised here)."""
    return sum(y[i] * M[i] for i in y) / sum(y.values())


def mass_fractions(y, mean=None):
    """mean: kg per mol of the whole gas, when y leaves out trace gases (dry air)."""
    total = mean or sum(y[i] * M[i] for i in y)
    return {i: y[i] * M[i] / total for i in y}


# ---- lessons b, c, f: amount from pressure, volume, temperature ------------------------
# [start: flow]
def absolute(gauge, atmosphere=ATM):
    """Absolute pressure (Pa) from a gauge pressure (Pa)."""
    return gauge + atmosphere


def molar_flow(volume_flow, P, T, Z=1.0):
    """mol/s from m3/h at the absolute pressure P (Pa) and the temperature T (K)."""
    return P * (volume_flow / 3600) / (Z * R * T)


def normal_flow(n_dot):
    """Nm3/h (0 C, 101.325 kPa, dry) of a molar flow in mol/s."""
    return n_dot * 3600 * R * ZERO / ATM
# [end: flow]


def normal_flow_dry(volume_flow, P, T, p_w):
    """Nm3/h of DRY gas in m3/h of moist gas at P (Pa), T (K); p_w: partial pressure of water (Pa)."""
    return volume_flow * (P - p_w) / ATM * ZERO / T


def rms_speed(gas, T):
    return math.sqrt(3 * R * T / M[gas])


# ---- lesson g: basis -----------------------------------------------------------------
def wet(y_dry, y_w):
    return y_dry * (1 - y_w)


def oxygen_if_rest_is_air_argon(nitrogen):
    """True O2 fraction of a gas whose only measured component is N2."""
    return (1 - nitrogen) * Y["O2"] / (Y["O2"] + Y["Ar"])


# ---- lesson h: altitude --------------------------------------------------------------
def pressure_at(height):
    """Standard-atmosphere pressure (Pa) at `height` (m), below 11 km."""
    lapse, T0 = C["standard_lapse_rate"], C["standard_sea_level_temperature"]
    exponent = C["standard_gravity"] * C["molar_mass_dry_air"] / (R * lapse)
    return ATM * (1 - lapse * height / T0) ** exponent


def pressure_isothermal(height, T=None):
    T = T or C["standard_sea_level_temperature"]
    return ATM * math.exp(-C["molar_mass_dry_air"] * C["standard_gravity"] * height / (R * T))


# ---- lesson i: real gas ----------------------------------------------------------------
TC, PC = C["oxygen_critical_temperature"], C["oxygen_critical_pressure"] * BAR
VDW_A = 27 * (R * TC) ** 2 / (64 * PC)      # Pa m6/mol2
VDW_B = R * TC / (8 * PC)                   # m3/mol


def vdw_pressure(v, T):
    """van der Waals pressure (Pa) of O2 at the molar volume v (m3/mol)."""
    return R * T / (v - VDW_B) - VDW_A / v ** 2


def vdw_z(P, T):
    lo, hi = VDW_B * 1.0001, 10 * R * T / P
    for _ in range(200):                    # pressure falls with v above Tc
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if vdw_pressure(mid, T) > P else (lo, mid)
    return P * lo / (R * T)


def nist(gas):
    """[(bar, Z)] at 20 C from the table of the NIST WebBook."""
    out = {}
    with open(os.path.join(HERE, "data", f"nist-{gas}-20C.csv"), encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            p, c = float(row["bar"]), float(row["mol_per_L"])
            out[p] = p * BAR / (c * 1000 * R * (ZERO + 20))
    return sorted(out.items())


# ---- lesson k: uncertainty ---------------------------------------------------------------
# [start: offers]
def oxygen_flow(volume_flow, P, T, y):
    """mol/s of oxygen in a stated volume flow (m3/h) at P (Pa) and T (K)."""
    return y * molar_flow(volume_flow, P, T)


def relative_uncertainty(*relative):
    """Product or quotient of independent quantities: relative parts add as squares."""
    return math.sqrt(sum(r * r for r in relative))
# [end: offers]


def offers():
    """{name: (mol/s of O2, standard uncertainty, printed number, Nm3/h of gas)}"""
    top = Y["O2"] / (Y["O2"] + Y["Ar"])
    fl, dy = C["offer_flow_rel_uncertainty"], C["offer_purity_uncertainty"]
    y = C["offer_purity"]
    P_a, T_a = absolute(C["offer_a_gauge_pressure"] * BAR), C["offer_a_temperature"] + ZERO
    T_b = C["offer_b_temperature"] + ZERO
    rows = {
        "A": (C["offer_a_volume_flow"], P_a, T_a, y, relative_uncertainty(
            fl, C["offer_pressure_uncertainty"] * BAR / P_a, C["offer_temperature_uncertainty"] / T_a, dy / y)),
        "A, if 5 bar is absolute": (C["offer_a_volume_flow"], C["offer_a_gauge_pressure"] * BAR, T_a, y, 0),
        "B": (C["offer_b_volume_flow"], ATM, T_b, y, relative_uncertainty(fl, dy / y)),
        "C": (C["offer_c_normal_flow"], ATM, ZERO, top, relative_uncertainty(fl, dy / top)),
    }
    out = {}
    for k, (v, P, T, yy, rel) in rows.items():
        n = oxygen_flow(v, P, T, yy)
        out[k] = (n, rel * n, v, normal_flow(molar_flow(v, P, T)), rel)
    return out


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def table(name, header, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def main() -> None:
    w_air, m_air = mass_fractions(Y, C["molar_mass_dry_air"]), mean_molar_mass(Y)
    prod = {"O2": .93, "N2": 1 - .93 - .93 * Y["Ar"] / Y["O2"], "Ar": .93 * Y["Ar"] / Y["O2"]}
    w_prod = mass_fractions(prod)
    save("a_mole", [
        f"mean molar mass of N2+O2+Ar: {1000 * m_air:.3f} g/mol",
        "air, mole %: " + ", ".join(f"{k} {100 * v:.2f}" for k, v in Y.items()),
        "air, mass %: " + ", ".join(f"{k} {100 * v:.2f}" for k, v in w_air.items()),
        "terms y M (g): " + ", ".join(f"{k} {1000 * Y[k] * M[k]:.3f}" for k in Y),
        f"1 kg of air = {1 / m_air:.2f} mol; O2 in it {Y['O2'] / m_air:.2f} mol = {1000 * w_air['O2']:.0f} g",
        f"molar masses / mean: " + ", ".join(f"{k} {M[k] / m_air:.4f}" for k in Y),
        f"product 93 % O2: N2 {100 * prod['N2']:.2f} %, Ar {100 * prod['Ar']:.2f} %; "
        f"mean M {1000 * mean_molar_mass(prod):.2f} g/mol; O2 {100 * w_prod['O2']:.2f} mass %",
        f"1 mol/s of product = {3600 * mean_molar_mass(prod):.1f} kg/h",
        f"exercise: 50 kg O2 = {50 / M['O2']:.0f} mol",
    ])

    T_a = C["offer_a_temperature"] + ZERO
    P5 = absolute(5 * BAR)
    area = math.pi / 4 * .5 ** 2
    save("b_pressure", [
        f"5 bar gauge = {P5 / BAR:.3f} bar absolute at sea level, "
        f"{absolute(5 * BAR, pressure_at(C['elevation_herat'])) / BAR:.3f} in Herat, "
        f"{absolute(5 * BAR, pressure_at(C['elevation_kabul'])) / BAR:.3f} in Kabul",
        f"gauge 1 -> 2 bar: absolute ratio {absolute(2 * BAR) / absolute(BAR):.3f}; "
        f"5 -> 10 bar: {absolute(10 * BAR) / P5:.3f}",
        f"gauge 5 taken as absolute: ratio {5 * BAR / P5:.3f}, amount {100 * (1 - 5 * BAR / P5):.1f} % too small",
        f"cover of 0.5 m diameter: area {area:.4f} m2; force at 5 bar gauge {5 * BAR * area / 1000:.1f} kN "
        f"= weight of {5 * BAR * area / C['standard_gravity']:.0f} kg",
        f"0.4 bar absolute = {0.4 - ATM / BAR:.3f} bar gauge",
    ])

    c_a = P5 / (R * T_a)
    n_a = molar_flow(C["offer_a_volume_flow"], P5, T_a)
    save("c_ideal_gas", [
        f"molar volume at 0 C, 1 atm: {1000 * R * ZERO / ATM:.3f} L/mol; at 20 C: {1000 * R * (ZERO + 20) / ATM:.3f}",
        f"air at 20 C, 1 atm: c {ATM / (R * (ZERO + 20)):.2f} mol/m3, density {m_air * ATM / (R * (ZERO + 20)):.3f} kg/m3",
        f"rms speed at 20 C: N2 {rms_speed('N2', ZERO + 20):.0f} m/s, O2 {rms_speed('O2', ZERO + 20):.0f} m/s",
        f"molecules in 1 cm3 at 0 C, 1 atm: {ATM / (R * ZERO) * C['avogadro_constant'] * 1e-6:.3e}",
        f"offer A: RT {R * T_a:.1f} J/mol; c {c_a:.1f} mol/m3; gas {n_a:.4f} mol/s; O2 {.93 * n_a:.4f} mol/s",
        f"offer A with 35 instead of 308.15 K: {P5 / (R * 35):.0f} mol/m3, {T_a / 35:.2f} times too much",
        f"offer A, 5 bar read as absolute: c {5 * BAR / (R * T_a):.1f} mol/m3",
        f"mean translational energy 3/2 RT at 20 C: {1.5 * R * (ZERO + 20) / 1000:.2f} kJ/mol",
        f"tank 2 m3 at 35 C, 5 -> 4 bar gauge: {BAR * 2 / (R * T_a):.2f} mol",
    ])

    save("e_partial", [
        f"air at 1 atm: p_O2 {Y['O2']:.4f} atm = {Y['O2'] * ATM / 1000:.2f} kPa; at 2 atm "
        f"{2 * Y['O2']:.4f} atm; meter shows {200 * Y['O2']:.1f} %",
        f"meter calibrated at sea level, air of Kabul: {100 * Y['O2'] * pressure_at(C['elevation_kabul']) / ATM:.1f} %; "
        f"Herat {100 * Y['O2'] * pressure_at(C['elevation_herat']) / ATM:.1f} %",
        f"N2 at 5 atm partial pressure in dry air: total {5 / Y['N2']:.3f} atm, O2 {5 * Y['O2'] / Y['N2']:.3f} atm",
        f"offer A, partial pressures: O2 {.93 * P5 / BAR:.3f} bar, c_O2 {.93 * c_a:.1f} mol/m3; "
        f"N2 {prod['N2'] * P5 / BAR:.3f}, Ar {prod['Ar'] * P5 / BAR:.3f} bar",
    ])

    of = offers()
    n1 = 1.0
    bed = 10 * 60 / 1000                         # 10 L/min in m3/h
    save("f_reference", [
        f"1 mol/s = {normal_flow(n1):.2f} Nm3/h; 1 Nm3/h = {1 / normal_flow(n1):.6f} mol/s",
        f"1 mol/s at 20 C, 1 atm: {3600 * R * (ZERO + 20) / ATM:.2f} m3/h; at 15 C {3600 * R * (ZERO + 15) / ATM:.2f}; "
        f"at 35 C and 5 bar gauge: {3600 * R * T_a / P5:.2f} m3/h",
        f"T ratios: 0/20 C {ZERO / (ZERO + 20):.4f}, 0/35 C {ZERO / T_a:.4f}; P ratio offer A {P5 / ATM:.4f}",
        f"0 C, 1 bar (100 kPa): molar volume {1000 * R * ZERO / BAR:.3f} L/mol, {100 * (ATM / BAR - 1):.2f} % more",
        *[f"offer {k}: printed {v[2]:.0f}; {v[3]:.2f} Nm3/h of gas; O2 {normal_flow(v[0]):.2f} Nm3/h = {v[0]:.4f} mol/s"
          for k, v in of.items()],
        f"offer C with 99.5 % oxygen: {.995 * C['offer_c_normal_flow']:.2f} Nm3/h of O2",
        f"10 L/min at 20 C, 1 atm = {bed:.2f} m3/h = {molar_flow(bed, ATM, ZERO + 20):.5f} mol/s "
        f"= {normal_flow(molar_flow(bed, ATM, ZERO + 20)) * 1000 / 60:.2f} NL/min",
        f"offer B in kg/h: {3600 * molar_flow(60, ATM, ZERO + 20) * mean_molar_mass(prod):.1f}",
    ])

    ps = C["water_saturation_pressure_35c"]
    pw = .5 * ps
    yw = pw * 1000 / ATM
    save("g_basis", [
        f"room at 35 C, 50 % relative humidity: p_w {pw:.3f} kPa, y_w {yw:.5f}",
        f"O2 wet basis {100 * wet(Y['O2'], yw):.2f} %, N2 {100 * wet(Y['N2'], yw):.2f} %, Ar {100 * wet(Y['Ar'], yw):.2f} %",
        f"100 mol of dry air needs {100 / (1 - yw):.2f} mol of this humid air",
        f"meter set to {100 * Y['O2']:.2f} % in this air: factor {1 / (1 - yw):.4f}, dry 93.0 % is shown as {93 / (1 - yw):.1f} %",
        f"100 m3/h of this air: {normal_flow(molar_flow(100, ATM, ZERO + 35)):.1f} with the water, "
        f"{normal_flow_dry(100, ATM, ZERO + 35, pw * 1000):.1f} Nm3/h dry",
        f"product 93 % dry with 100 ppm of water: wet {100 * wet(.93, 1e-4):.3f} %",
        f"N2 0.5 %, rest O2 and Ar in the ratio of air: O2 {100 * oxygen_if_rest_is_air_argon(.005):.2f} %, "
        f"Ar {100 * (.995 - oxygen_if_rest_is_air_argon(.005)):.2f} %",
        f"product 93 %: 100 % - N2 = {100 * (1 - prod['N2']):.2f} %",
        f"offer C at that purity: {C['offer_c_normal_flow'] * oxygen_if_rest_is_air_argon(.005):.2f} Nm3/h of O2, "
        f"{molar_flow(C['offer_c_normal_flow'], ATM, ZERO) * oxygen_if_rest_is_air_argon(.005):.4f} mol/s",
        f"compressed to 7 bar absolute, same y_w: p_w would be {yw * 700:.1f} kPa, above saturation {ps:.3f} kPa at 35 C",
        f"after water removal at 7 bar absolute, 35 C: y_w at most {ps / 700:.5f}",
    ])

    hh, hk = C["elevation_herat"], C["elevation_kabul"]
    expo = C["standard_gravity"] * C["molar_mass_dry_air"] / (R * C["standard_lapse_rate"])
    H = R * C["standard_sea_level_temperature"] / (C["molar_mass_dry_air"] * C["standard_gravity"])
    save("h_altitude", [
        f"scale height at 15 C: {H:.0f} m; exponent {expo:.4f}",
        f"air density at 15 C, sea level {ATM * C['molar_mass_dry_air'] / (R * C['standard_sea_level_temperature']):.4f} kg/m3; "
        f"1 m of air = {ATM * C['molar_mass_dry_air'] / (R * C['standard_sea_level_temperature']) * C['standard_gravity']:.2f} Pa",
        *[f"{n} {h:.0f} m: isothermal {pressure_isothermal(h) / 1000:.2f} kPa; standard atmosphere "
          f"{pressure_at(h) / 1000:.2f} kPa = {pressure_at(h) / ATM:.4f} atm; T {C['standard_sea_level_temperature'] - .0065 * h - ZERO:.1f} C"
          for n, h in (("Herat", hh), ("Kabul", hk))],
        f"offer A measured in Herat: {normal_flow(molar_flow(12, absolute(5 * BAR, pressure_at(hh)), T_a)):.2f} Nm3/h of gas, "
        f"{100 * (absolute(5 * BAR, pressure_at(hh)) / P5 - 1):.2f} %",
        f"height for half the pressure, isothermal: {H * math.log(2):.0f} m",
        "Kabul, isothermal, other air temperatures: " + ", ".join(
            f"{t} C {pressure_isothermal(hk, ZERO + t) / 1000:.1f} kPa" for t in (-10, 15, 35)),
    ])
    table("ch04-altitude.csv", ["h", "iso", "std"],
          [(h / 1000, pressure_isothermal(h) / 1000, pressure_at(h) / 1000) for h in range(0, 6001, 100)])

    o2, n2 = nist("o2"), nist("n2")
    z150, z6 = dict(o2)[150], dict(o2)[6]
    T20 = ZERO + 20
    n_ideal = 150 * BAR * .040 / (R * T20)
    slope = (VDW_B - VDW_A / (R * T20)) / (R * T20)
    save("i_real", [
        f"van der Waals O2: a {VDW_A:.4f} Pa m6/mol2, b {VDW_B * 1e6:.2f} cm3/mol; RT at 20 C {R * T20:.1f} J/mol; "
        f"a/RT {VDW_A / (R * T20) * 1e6:.2f} cm3/mol; b - a/RT {1e6 * (VDW_B - VDW_A / (R * T20)):.2f}",
        f"first-order Z at 6 bar {1 + slope * 6 * BAR:.4f}; at 150 bar {1 + slope * 150 * BAR:.3f}",
        f"van der Waals Z: 6 bar {vdw_z(6 * BAR, T20):.4f}, 150 bar {vdw_z(150 * BAR, T20):.3f}",
        f"NIST Z of O2: 6 bar {z6:.4f}, 150 bar {z150:.4f}, 200 bar {dict(o2)[200]:.4f}; N2 150 bar {dict(n2)[150]:.4f}, "
        f"200 bar {dict(n2)[200]:.4f}",
        f"smallest Z of O2: {min(z for _, z in o2):.4f} at {min(o2, key=lambda r: r[1])[0]:.0f} bar; "
        f"of N2: {min(z for _, z in n2):.4f} at {min(n2, key=lambda r: r[1])[0]:.0f} bar",
        f"40 L at 150 bar absolute, 20 C: ideal {n_ideal:.1f} mol = {n_ideal * R * ZERO / ATM:.2f} Nm3; real {n_ideal / z150:.1f} mol "
        f"= {n_ideal / z150 * R * ZERO / ATM:.2f} Nm3; {100 * (1 / z150 - 1):.1f} % more; mass {n_ideal / z150 * M['O2']:.2f} kg",
        f"molar volume at 150 bar, ideal: {1e6 * R * T20 / (150 * BAR):.0f} cm3/mol",
    ])
    vd = [(p, vdw_z(p * BAR, T20)) for p in range(2, 201, 2)]
    table("ch04-z.csv", ["p", "o2", "n2", "vdw"], [(a[0], a[1], b[1], v[1]) for a, b, v in zip(o2, n2, vd)])

    A, B, Cc = of["A"], of["B"], of["C"]
    diff = lambda x, y: (x[0] - y[0], math.hypot(x[1], y[1]))          # noqa: E731
    dAB, dBC = diff(A, B), diff(B, Cc)
    fl, dy = C["offer_flow_rel_uncertainty"], C["offer_purity_uncertainty"]
    n93 = oxygen_flow(C["offer_c_normal_flow"], ATM, ZERO, .93)
    d93 = diff(B, (n93, n93 * relative_uncertainty(fl, dy / .93)))
    nabs = of["A, if 5 bar is absolute"][0]
    dabs = diff(B, (nabs, nabs * relative_uncertainty(fl, .1 / 5, 2 / T_a, dy / .93)))
    PA = P5 / BAR
    save("k_uncertainty", [
        f"relative parts of offer A (%): flow 2.00, pressure {10 / PA:.2f}, temperature {200 / T_a:.2f}, "
        f"purity {.5 / .93:.2f}; together {100 * A[4]:.2f}",
        *[f"offer {k}: {of[k][0]:.4f} mol/s, u {of[k][1]:.4f} ({100 * of[k][4]:.2f} %)" for k in "ABC"],
        f"A - B = {dAB[0]:.4f}, u {dAB[1]:.4f}, ratio {dAB[0] / dAB[1]:.1f}; {100 * dAB[0] / B[0]:.0f} % of B",
        f"B - C = {dBC[0]:.4f}, u {dBC[1]:.4f}, ratio {dBC[0] / dBC[1]:.1f}",
        f"offer C at 93 %: {n93:.4f} mol/s; B - C {d93[0]:.4f}, u {d93[1]:.4f}, ratio {d93[0] / d93[1]:.1f}",
        f"offer A if 5 bar is absolute: {nabs:.4f}; B - A {dabs[0]:.4f}, u {dabs[1]:.4f}, ratio {dabs[0] / dabs[1]:.1f}",
        f"share of the flow term in the sum of squares of A: {100 * fl ** 2 / A[4] ** 2:.0f} %",
        f"half the flow uncertainty of A: {100 * relative_uncertainty(.01, .1 / PA, 2 / T_a, .005 / .93):.2f} %; "
        f"half the temperature one: {100 * relative_uncertainty(.02, .1 / PA, 1 / T_a, .005 / .93):.2f} %",
    ])
    table("ch04-offers.csv", ["k", "n", "u2"], [(3 - i, of[k][0], 2 * of[k][1]) for i, k in enumerate("ABC")])

    p_w25 = .5 * C["water_saturation_pressure_25c"] * 1000
    T25 = ZERO + 25
    lines = []
    for n, P in (("sea level", ATM), ("Herat", pressure_at(hh)), ("Kabul", pressure_at(hk))):
        q = molar_flow(600, P, T25)
        lines.append(f"compressor 10 m3/min at 25 C, {n}: {q:.3f} mol/s of humid air; y_w {p_w25 / P:.5f}; "
                     f"O2 {Y['O2'] * (1 - p_w25 / P) * q:.3f} mol/s; ratio to sea level {P / ATM:.3f}")
    dn = BAR * 2 / (R * T_a)
    q10 = molar_flow(.6, ATM, T20)
    q9 = 45 / 3600 / mean_molar_mass(prod)
    PD = absolute(.5 * BAR)
    nD, rD = oxygen_flow(45, PD, T25, .92), relative_uncertainty(.03, .05 * BAR / PD, 2 / T25, .005 / .92)
    uD = math.hypot(rD * nD, A[1])
    d_text = (f"{normal_flow(molar_flow(45, PD, T25)):.1f} Nm3/h, O2 {nD:.4f} mol/s, rel u {100 * rD:.2f} %, u {rD * nD:.4f}; "
              f"A - D {A[0] - nD:.4f}, u {uD:.4f}, ratio {(A[0] - nD) / uD:.1f}; "
              f"without the pressure part u {math.hypot(nD * relative_uncertainty(.03, 2 / T25, .005 / .92), A[1]):.4f}")
    n5 = molar_flow(100, ATM, ZERO + 15)
    save("m_examples", [
        f"tank 2 m3, 35 C, 5 -> 4 bar gauge: {dn:.2f} mol; at 10 L/min (20 C): {dn / q10:.0f} s = {dn / q10 / 60:.0f} min; "
        f"20 patients {20 * q10:.4f} mol/s, {dn / q10 / 60 / 20:.1f} min",
        *lines,
        f"sample cylinder 1 L from 5 bar gauge to zero at 0.5 L/min: {5 * BAR / ATM / .5:.2f} min",
        "exercise, offer D (45 m3/h, 0.5 bar gauge, 25 C, 92 %): " + d_text,
        f"exercise: 50 kg O2 = {50 / M['O2'] * R * ZERO / ATM:.1f} Nm3; height of half pressure at 15 C: "
        f"{R * 288.15 / (C['molar_mass_dry_air'] * 9.80665) * math.log(2):.0f} m",
        f"exercise: 100 scm/h at 15 C = {n5:.3f} mol/s = {normal_flow(n5):.1f} Nm3/h",
        f"exercise: 45 kg/h of 93 % product = {q9:.4f} mol/s = {normal_flow(q9):.1f} Nm3/h",
        f"exercise: density of O2 at 150 bar, 20 C: {M['O2'] * 150 * BAR / (z150 * R * T20):.0f} kg/m3",
        f"exercise: gauge 0.35 bar above in Kabul: {(35000 + pressure_at(hk)) / 1000:.1f} kPa",
        f"exercise: O2 45 % in O2/N2 by mass: mole fraction {(.45 / 32) / (.45 / 32 + .55 / 28):.4f}",
        f"exercise: tank 3 m3 heated 20 -> 45 C from 6 bar gauge: {(absolute(6 * BAR) * (ZERO + 45) / T20 - ATM) / BAR:.2f} bar gauge",
        f"exercise: wet reading 91.0 % with y_w 0.02: dry {91 / .98:.2f} %",
    ])

    rec = lambda v, u, n: dict(value=v, unit=u, tag="computed", retrieved="2026-12-24", note=n,   # noqa: E731
                               source="companion/ch04/gas.py")
    publish("ch04", {
        "oxygen_purity_ceiling_argon_kept": dict(rec(round(Y["O2"] / (Y["O2"] + Y["Ar"]), 5), "",
            "dry air; all N2 removed, O2 and Ar kept in the ratio of air"), source="companion/ch04/argon.py"),
        "normal_molar_volume": rec(round(R * ZERO / ATM, 9), "m3/mol", "ideal gas at 0 C and 101.325 kPa"),
        "normal_flow_per_molar_flow": rec(round(normal_flow(1), 4), "Nm3/h per mol/s", "ideal gas, 0 C, 101.325 kPa"),
        "atmospheric_pressure_herat": rec(round(pressure_at(hh), 0), "Pa", "standard atmosphere at the height of Herat"),
        "atmospheric_pressure_kabul": rec(round(pressure_at(hk), 0), "Pa", "standard atmosphere at the height of Kabul"),
    })


if __name__ == "__main__":
    main()
