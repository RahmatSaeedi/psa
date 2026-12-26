"""Chapter 27: three analysers, one gas. Every number of the chapter.

    python companion/ch27/oxygen_instruments.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402

R = constant("gas_constant")
K_B, N_A, Q_E = 1.380649e-23, 6.02214076e23, 1.602176634e-19      # exact in the SI
FARADAY = N_A * Q_E
MU0, MU_B = constant("vacuum_permeability"), constant("bohr_magneton")
YN, YO, YA = constant("air_nitrogen"), constant("air_oxygen"), constant("air_argon")
AR_PER_O2 = YA / YO                       # argon follows oxygen through the zeolite
M = {"N2": 28.0134, "O2": 31.9988, "Ar": 39.948}                  # g/mol
P0, T0 = 101.325, 273.15                  # reference state: kPa, K
A_PT, B_PT = constant("pt100_a"), constant("pt100_b")

# ---- the opening scene (assumed) ----
TRUE_O2, P_SITE, T_ROOM, RH = 92.0, 91.0, 26.0, 0.50
RAW_LOW, RAW_HIGH, RAW_GAS, X_HIGH = 0.3, 93.5, 90.6, 95.0


# ---- lesson a: signal -------------------------------------------------------
def from_current(i, low, high):
    """Measured quantity from the loop current (mA)."""
    return low + (i - 4) / 16 * (high - low)


def to_current(x, low, high):
    return 4 + 16 * (x - low) / (high - low)


# ---- lesson b: temperature and pressure ---------------------------------------
def pt100(t):
    return 100 * (1 + A_PT * t + B_PT * t * t)


def pt100_inverse(r):
    return (-A_PT + math.sqrt(A_PT**2 - 4 * B_PT * (1 - r / 100))) / (2 * B_PT)


# ---- lesson c: flow -------------------------------------------------------------
def orifice_mass(dp, rho, d, D, c=0.61):
    """Mass flow (kg/s) from the pressure difference (Pa); incompressible."""
    return c * math.pi / 4 * d * d * math.sqrt(2 * rho * dp / (1 - (d / D)**4))


def normal_flow_factor(P, T, molar, P_d, T_d, molar_d):
    """True / indicated reference flow of a differential-pressure meter."""
    return math.sqrt(P / P_d * T_d / T * molar_d / molar)


# ---- lesson d: paramagnetism -------------------------------------------------------
def chi_molar(T):
    """Curie's law for O2: two unpaired electrons, S = 1 (m3/mol)."""
    return MU0 * N_A * 8 * MU_B**2 / (3 * K_B * T)


# ---- lesson e: electrochemical cells -------------------------------------------------
def nernst(y, T=923.0, y_ref=YO):
    """Voltage (mV) of the zirconia cell; positive when the sample is poorer than air."""
    return 1000 * R * T / (4 * FARADAY) * math.log(y_ref / y)


# ---- lesson f: speed of sound -----------------------------------------------------------
def shomate(c, T):
    t = T / 1000
    a, b, cc, d, e = c
    return a + b * t + cc * t * t + d * t**3 + e / t**2


SHOMATE = {"N2": (28.98641, 1.853978, -9.647459, 16.63537, 0.000117),      # 100 to 500 K
           "O2": (31.32234, -20.23531, 57.86644, -36.50624, -0.007374),    # 100 to 700 K
           "Ar": (20.786, 0, 0, 0, 0)}


def sound(y, T):
    """Speed of sound (m/s) of an ideal mixture y = {gas: mole fraction}."""
    cp = sum(v * shomate(SHOMATE[g], T) for g, v in y.items())
    molar = sum(v * M[g] for g, v in y.items()) / 1000
    return math.sqrt(cp / (cp - R) * R * T / molar)


def two_gas_reading(c, T):
    """Oxygen fraction that an instrument reports if it knows only N2 and O2 (may exceed 1)."""
    lo, hi = 0.0, 1.5
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if sound({"O2": mid, "N2": 1 - mid}, T) > c else (lo, mid)
    return lo


def product(o2, ratio=AR_PER_O2):
    """Dry product; argon / oxygen = ratio (that of air unless stated); the rest nitrogen."""
    ar = o2 * ratio
    return {"O2": o2, "Ar": ar, "N2": 1 - o2 - ar}


def oxygen_from_two_gas(shown, ratio, T):
    """True oxygen fraction whose two-gas reading is `shown`, for a known argon / oxygen ratio."""
    lo, hi = 0.3, 1 / (1 + ratio)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if two_gas_reading(sound(product(mid, ratio), T), T) < shown else (lo, mid)
    return lo


# ---- lesson g: water ----------------------------------------------------------------------
def e_water(t):
    return 0.6112 * math.exp(17.62 * t / (243.12 + t))        # kPa


def e_ice(t):
    return 0.6112 * math.exp(22.46 * t / (272.62 + t))        # kPa


def point(e, a, b):
    """Dew (17.62, 243.12) or frost (22.46, 272.62) point (C) of a vapour pressure in kPa."""
    x = math.log(e / 0.6112)
    return b * x / (a - x)


def dew(e):
    return point(e, 17.62, 243.12) if e >= 0.6112 else point(e, 22.46, 272.62)


# ---- lesson h: sampling ---------------------------------------------------------------------
def transport_delay(L, d, P, T, flow, P_flow, T_flow):
    """Seconds. flow in L/min at P_flow, T_flow; the line is at P, T."""
    vol = math.pi / 4 * d * d * L * 1000                      # litres
    return vol * (P / P_flow) * (T_flow / T) / flow * 60


def tank_time_constant(volume, P, T, flow):
    """Minutes. volume in m3 at P (kPa) and T (K); flow in Nm3/h; mixed tank."""
    return volume * P / P0 * T0 / T / flow * 60


def time_to_limit(tau, y0, y1, limit):
    """Time (unit of tau) at which a mixed volume passes the limit after a step y0 -> y1."""
    return tau * math.log((y0 - y1) / (limit - y1))


def two_tanks(t, first, second, y0, y1):
    """Outlet of two mixed tanks in series after a step y0 -> y1 at the inlet of the first."""
    rest = (second * math.exp(-t / second) - first * math.exp(-t / first)) / (second - first)
    return y1 + (y0 - y1) * rest


def two_tanks_to_limit(first, second, y0, y1, limit):
    lo, hi = 0.0, 20 * (first + second)
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if two_tanks(mid, first, second, y0, y1) > limit else (lo, mid)
    return lo


def project_tanks():
    """Time constants (min) of the project: product tank of one train, shared delivery tank; hot day, one train."""
    T, flow = T0 + read("design", "site_herat_temperature_hot"), read("design", "train_capacity")
    return (tank_time_constant(read("design", "oxygen_buffer_volume"),
                               100 * read("design", "product_pressure_min_herat"), T, flow),
            tank_time_constant(read("design", "oxygen_tank_volume"),
                               100 * read("design", "oxygen_tank_start"), T, flow))


# ---- lesson i, j: calibration and uncertainty -----------------------------------------------------
# [start: calibrate]
def calibrated(r, r_low, r_high, x_low, x_high):
    """Quantity x from a raw reading r; line through two gases."""
    return x_low + (x_high - x_low) * (r - r_low) / (r_high - r_low)


def combined(f, values, uncertainties):
    """Value of f, its standard uncertainty, share of every input.
    Slopes by a small step, then the root of the sum of squares."""
    centre, shares = f(*values), []
    for k, u in enumerate(uncertainties):
        up, down = list(values), list(values)
        up[k] += u / 100
        down[k] -= u / 100
        shares.append((f(*up) - f(*down)) / (u / 50) * u)
    return centre, math.sqrt(sum(s * s for s in shares)), shares
# [end: calibrate]


def panel_model(x_high, r, r_high, r_low, drift, dp):
    x0 = calibrated(RAW_GAS, RAW_LOW, RAW_HIGH, 0.0, X_HIGH)          # slope -x/P of the barometric relation
    return calibrated(r, r_low, r_high, 0.0, x_high) + drift - x0 / P_SITE * dp


PANEL = (("span gas", X_HIGH, 0.25), ("reading of the gas", RAW_GAS, 0.10), ("reading of the span gas", RAW_HIGH, 0.10),
         ("reading of nitrogen", RAW_LOW, 0.10), ("drift since calibration", 0.0, 0.3 / math.sqrt(3)),
         ("change of air pressure", 0.0, 0.2 / math.sqrt(3)))


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def table(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([f"{v:.6g}" for v in r] for r in rows)


def main():
    TK = T0 + T_ROOM
    # a
    save("a_signal", [
        f"0 to 100 %: 92 % is {to_current(92, 0, 100):.3f} mA; 80 to 100 %: {to_current(92, 80, 100):.3f} mA",
        f"14.40 mA on 0 to 10 bar: {from_current(14.4, 0, 10):.3f} bar",
        f"broken wire, 0 to 20 mA on 0 to 10 bar reads 0.0; on 4 to 20 mA reads {from_current(0, 0, 10):.2f} bar",
        f"error 0.016 mA (0.1 % of span): {0.016 / 16 * 100:.3f} on 0 to 100, {0.016 / 16 * 20:.3f} on 80 to 100",
        f"21 % on the range 80 to 100: {to_current(21, 80, 100):.1f} mA",
        f"3.8 mA and 20.5 mA on 0 to 10 bar: {from_current(3.8, 0, 10):.3f}, {from_current(20.5, 0, 10):.3f}"])
    # b
    r40 = pt100(40)
    lead = 1.72e-8 * 20 / 1.5e-6
    slope = 100 * (A_PT + 2 * B_PT * 40)
    save("b_pt_pressure", [
        f"Pt100: R(40) = {r40:.3f}; back {pt100_inverse(r40):.4f}; slope at 40 C {slope:.4f} ohm/C; R(100) {pt100(100):.3f}",
        f"straight line R = 100(1 + A t) at 40 C: t = {(r40 / 100 - 1) / A_PT:.2f}; at 200 C: {(pt100(200) / 100 - 1) / A_PT:.1f}",
        f"lead of 20 m, 1.5 mm2: {lead:.4f} ohm; two leads {2 * lead:.4f} ohm = {2 * lead / slope:.2f} C;"
        f" shown at 40 C: {pt100_inverse(r40 + 2 * lead):.2f}",
        f"class A at 40 C: {.15 + .002 * 40:.2f}, class B: {.3 + .005 * 40:.2f} C",
        f"bridge: factor 2, strain 500e-6: {2 * 500e-6 * 1000:.2f} mV/V; supply 5 V: {2 * 500e-6 * 5000:.1f} mV",
        f"quarter bridge exact: {1000 * 2 * 500e-6 / (4 + 2 * 2 * 500e-6):.4f} mV/V",
        f"gauge 4.00 bar: absolute {4 + P_SITE / 100:.3f} at 91.0 kPa, {4 + 1.01325:.3f} at sea level;"
        f" ratio {(4 + P_SITE / 100) / (4 + 1.01325):.4f}"])
    # c
    mix = product(TRUE_O2 / 100)
    m_p = sum(v * M[g] for g, v in mix.items())
    m_air = YN * M["N2"] + YO * M["O2"] + YA * M["Ar"]
    rho = 500e3 * m_p / 1000 / R / 298.15
    qm = orifice_mass(10e3, rho, .0125, .025)
    qn = qm / (P0 * 1000 * m_p / 1000 / R / T0) * 3600
    f1 = normal_flow_factor(4.5, 313.15, m_p, 5.0, 298.15, m_p)
    cpn = lambda g: shomate(SHOMATE[g], 298.15)                                     # noqa: E731
    cp_p = sum(v * cpn(g) for g, v in mix.items())
    cp_air = YN * cpn("N2") + YO * cpn("O2") + YA * cpn("Ar")
    save("c_flow", [
        f"product M = {m_p:.3f}, air M = {m_air:.3f} g/mol; Ar {100 * mix['Ar']:.3f}, N2 {100 * mix['N2']:.3f} %",
        f"density at 5 bar abs, 25 C: {rho:.3f} kg/m3; area {math.pi / 4 * .0125**2:.4e} m2; 1/sqrt(1-b4) {1 / math.sqrt(1 - .5**4):.4f}",
        f"dp 10 kPa: {qm:.5f} kg/s = {qn:.2f} Nm3/h; velocity in bore without C {math.sqrt(2e4 / rho):.1f} m/s",
        f"dp 2.5 kPa: {orifice_mass(2.5e3, rho, .0125, .025) / qm:.3f} of it",
        f"4.5 bar, 40 C instead of 5 bar, 25 C: factor {f1:.4f}; shown 20.0, true {20 * f1:.2f} Nm3/h",
        f"scaled for air, carries product: {normal_flow_factor(1, 1, m_p, 1, 1, m_air):.4f}",
        f"for pure O2: {normal_flow_factor(1, 1, M['O2'], 1, 1, m_air):.4f}",
        f"volume meter 4.5 bar, 40 C: factor {4.5 / 5 * 298.15 / 313.15:.4f}",
        f"orifice meter error eps/2 (qmax/q)^2, eps = 0.001, q = 0.1 qmax: {100 * .001 / 2 / .1**2:.1f} %",
        f"thermal meter: cp product {cp_p:.2f}, air {cp_air:.2f} J/(mol K), factor air/product {cp_air / cp_p:.4f}",
        f"dp error 0.1 % of span: at full flow {.05:.2f} %, at 1/3 flow {.05 * 9:.2f} %, at 1/10 flow {.05 * 100:.1f} % of the flow"])
    table("ch27-flow.csv", ["q", "err"], [(q, .05 / (q / 100)**2) for q in [7 + 1.0 * k for k in range(94)]])
    # d
    chi = constant("oxygen_molar_susceptibility")
    vol_chi = chi * P0 * 1000 / R / 293.15
    so, sn, sa = (constant(f"susceptibility_{g}_cgs") for g in ("o2", "n2", "ar"))
    cross = 100 * (sa - sn) / (so - sn)
    V, grad = 3.35e-8, 50.0
    save("d_paramagnetic", [
        f"Curie, S = 1, 293.15 K: {chi_molar(293.15):.4e} m3/mol; measured {chi:.4e}; ratio {chi_molar(293.15) / chi:.4f}",
        f"cgs {so:g}e-6 in SI: {so * 1e-6 * 4 * math.pi * 1e-6:.4e}",
        f"volume susceptibility of O2 at 1 atm, 20 C: {vol_chi:.3e}",
        f"Curie: energy ratio mu_B B/(k T), B = 1 T, 293 K: {MU_B / K_B / 293.15:.5f}",
        f"force on {V:.2e} m3, B dB/dx = {grad} T2/m: {vol_chi * V * grad / MU0 * 1e6:.2f} micronewton",
        f"argon: calculated {cross:.3f} %, manual {constant('paramagnetic_cross_argon')} %; product with"
        f" {100 * mix['Ar']:.2f} % Ar: {cross * mix['Ar']:.4f} points",
        f"span at 91.0 kPa, used at 90.0 kPa: 92.0 reads {92 * 90 / 91:.2f}; at 81.5 kPa {92 * 81.5 / 91:.2f}",
        f"cell 1 K warmer, 1/T2: {100 * ((293.15 / 294.15)**2 - 1):.2f} %"])
    # e
    rt4f = 1000 * R * 923 / 4 / FARADAY
    y0 = TRUE_O2 / 100
    life = constant("galvanic_life")
    save("e_cells", [
        f"F = {FARADAY:.2f} C/mol; RT/4F at 923 K = {rt4f:.3f} mV",
        *[f"y = {y:7.4g}: {nernst(y):9.3f} mV" for y in (1e-6, .01, YO, .5, .9, y0, .95, 1.0)],
        f"0.1 mV at 92 %: {92 * .1 / rt4f:.3f} points; at 1 %: {1 * .1 / rt4f:.4f} points; relative {10 / rt4f:.3f} %",
        f"1 K at 92 %: {92 * math.log(y0 / YO) / 923:.3f} points; at 21 %: 0",
        f"reference air 26 C 50 % RH: y_ref dry {YO:.4f}, wet {YO * (1 - RH * e_water(T_ROOM) / P_SITE):.4f};"
        f" E/k = {math.log(y0 / YO):.4f}",
        f"zirconia with that wet reference, 92.0 dry reads {100 * YO * y0 / (YO * (1 - RH * e_water(T_ROOM) / P_SITE)):.2f}",
        f"1 mV at 92 %: {92 / rt4f:.2f} points, at 1 %: {1 / rt4f:.3f}; 92 against 91.5: {rt4f * math.log(92 / 91.5):.3f} mV",
        f"galvanic life {life:.0f} %h: in 92 % {life / 92:.0f} h = {life / 92 / 8766:.2f} a;"
        f" in air {life / 20.95:.0f} h = {life / 20.95 / 8766:.2f} a"])
    table("ch27-nernst.csv", ["y", "E"], [(100 * y, nernst(y)) for y in
          [10**(-1 + 3 * k / 200) / 100 for k in range(201)]])
    # f
    c_true = sound(mix, TK)
    y_app = two_gas_reading(c_true, TK)
    g = {k: (lambda c: c / (c - R))(shomate(SHOMATE[k], TK)) for k in M}
    G = {k: M[k] / g[k] for k in M}
    cpt = {k: shomate(SHOMATE[k], TK) for k in M}
    cpd = 0.5 * (cpt["N2"] + cpt["O2"])                 # one value for both diatomic gases
    heavy = (M["Ar"] - M["N2"]) / (M["O2"] - M["N2"])
    light = m_p * R / cpd**2 * (cpd - cpt["Ar"]) / (1 - R / cpd) / (M["O2"] - M["N2"])
    lin = y_app / (TRUE_O2 / 100)                       # exact, at this composition
    ceiling = YO / (YO + YA)
    warm = two_gas_reading(c_true, TK + 1) - y_app
    w_exact = (100 * y_app - 92) / 100 / mix["Ar"]
    patent = [constant(f"patent_ar_{k}") / constant(f"patent_o2_{j}") for k, j in ((1, 1), (2, 2), (3, 1))]
    save("f_sound", [
        *[f"{k}: gamma {g[k]:.4f}, M/gamma {G[k]:.3f}, c at 26 C {sound({k: 1.0}, TK):.2f} m/s" for k in M],
        f"cp (J/(mol K)) at 26 C: {', '.join(f'{k} {v:.3f}' for k, v in cpt.items())}",
        f"argon weight by hand: mass {heavy:.3f} - heat {light:.3f} = {heavy - light:.3f}; exact {(100 * y_app - 92) / 100 / mix['Ar']:.3f};"
        f" Ar/O2 = {AR_PER_O2:.5f}; factor {lin:.4f}",
        f"gas 92.0/{100 * mix['Ar']:.2f}/{100 * mix['N2']:.2f}: c = {c_true:.3f} m/s; two-gas reading {100 * y_app:.3f} %;"
        f" by hand {92 + (heavy - light) * 100 * mix['Ar']:.2f}",
        f"100.3 / factor = {100.3 / lin:.3f}; factor at 80 % O2 {two_gas_reading(sound(product(.8), TK), TK) / .8:.4f}, at ceiling"
        f" {two_gas_reading(sound(product(ceiling - 1e-12), TK), TK) / ceiling:.4f}",
        f"error of thermometer +1 K: {100 * warm:.3f} points; formula M/(dM T): {100 * m_p / (M['O2'] - M['N2']) / TK:.2f}",
        f"ceiling {100 * ceiling:.2f} %: reads {100 * two_gas_reading(sound(product(ceiling - 1e-12), TK), TK):.2f}",
        *[f"patent ratio Ar/O2 {q:.4f}: 100.3 -> {100.3 / (1 + w_exact * q):.2f} (exact {100 * oxygen_from_two_gas(1.003, q, TK):.2f});"
          f" 104 -> {104 / (1 + w_exact * q):.2f}, Ar {q * 104 / (1 + w_exact * q):.2f}, N2 {100 - (1 + q) * 104 / (1 + w_exact * q):.2f}"
          for q in [AR_PER_O2] + patent],
        f"product 92 against 93 % O2: speed differs by {sound(product(.92), TK) - sound(product(.93), TK):.3f} m/s",
        f"path 44 mm: {44e-3 / c_true * 1e6:.3f} us; dt for 1 point {44e-3 / c_true * 1e9 * .5 * .01 * (G['O2'] - G['N2']) / sum(mix[k] * G[k] for k in M):.1f} ns",
        f"air read: {100 * two_gas_reading(sound({'N2': YN, 'O2': YO, 'Ar': YA}, TK), TK):.2f} %"])
    table("ch27-sound.csv", ["true", "two"], [(100 * y, 100 * two_gas_reading(sound(product(y), TK), TK))
          for y in [.80 + .005 * k for k in range(32)] + [ceiling - 1e-9]])
    # g
    pw = RH * e_water(T_ROOM)
    e3 = e_water(3.0)
    save("g_water", [
        f"saturation 26 C {e_water(26):.4f} kPa; room pw {pw:.4f} kPa; y_w {pw / P_SITE:.5f}",
        f"humid air O2: {100 * YO * (1 - pw / P_SITE):.3f} % of the moles",
        f"handheld set to 20.95 in humid air, dry gas 92.0 reads {TRUE_O2 / (1 - pw / P_SITE):.3f}; "
        f"93.7 corrected {93.7 * (1 - pw / P_SITE):.3f}; dew point of room {dew(pw):.2f} C",
        f"3 C: e = {e3:.4f} kPa; at 800 kPa {1e6 * e3 / 800:.0f} ppm; at 500 kPa partial {e3 * 500 / 800:.4f}, dew {dew(e3 * 500 / 800):.1f} C",
        f"  at 91 kPa partial {e3 * 91 / 800:.5f} kPa, frost {dew(e3 * 91 / 800):.1f} C; dry-basis change at 92 %: {92 * e3 / 800:.3f} points",
        f"fit of chapter 5 at 26 C: {0.61094 * math.exp(17.625 * 26 / (243.04 + 26)):.4f} kPa",
        f"room at 5 C, saturated, Kabul: ps {e_water(5):.4f} kPa, ps/P {e_water(5) / 81.5:.4f}",
        f"frost -40 C: {1000 * e_ice(-40):.3f} Pa; at 500 kPa {1e6 * e_ice(-40) / 500:.1f} ppm",
        f"wet sample saturated at 26 C, 91 kPa: 92.0 dry reads {92 * (1 - e_water(26) / 91):.2f}"])
    table("ch27-dew.csv", ["P", "t"], [(p, dew(e3 * p / 8)) for p in [.8 + .1 * k for k in range(73)]])
    # h
    vol = math.pi / 4 * 16 * 10 / 1000
    hot = dict(L=10, d=.004, T=TK, flow=.5, P_flow=91, T_flow=TK)
    slow, fast = transport_delay(P=500, **hot), transport_delay(P=91, **hot)
    tau_n = 2.0 * 500 / P0 * T0 / 298.15
    tau = tau_n / 20 * 60
    save("h_sampling", [
        f"line volume {vol:.4f} L; delay at 5 bar {slow:.1f} s, at 91 kPa {fast:.1f} s",
        f"ln 10 = {math.log(10):.4f}; t90 of 5 s: {5 * math.log(10):.1f} s; totals {slow + 11.5:.0f} and {fast + 11.5:.0f} s",
        f"leak 1 % of ambient air: {92 - 0.01 * (92 - 100 * YO):.2f} %; 2 %: {92 - .02 * (92 - 100 * YO):.2f}",
        f"leak of 5 mL/min at 495 mL/min: {92 - .01 * (92 - 20.95):.2f}; at 995 mL/min: {92 - .005 * (92 - 20.95):.2f}",
        f"tank 2 m3 at 5 bar, 25 C: {tau_n:.3f} Nm3; 20 Nm3/h: tau = {tau:.2f} min",
        f"feed falls 92 to 80: tank at 90 after {tau * math.log(12 / 10):.2f} min; at 85 after {tau * math.log(12 / 5):.1f} min",
        *[f"cycle {c} s: amplitude ratio {1 / math.sqrt(1 + (2 * math.pi * tau * 60 / c)**2):.5f} tank;"
          f" analyser 5 s {1 / math.sqrt(1 + (2 * math.pi * 5 / c)**2):.3f}" for c in (60, 30)]])
    t90, own = tau * math.log(12 / 10) * 60, 5 * math.log(12 / 10)
    save("h_warning", [
        f"tank outlet passes 90 after {t90:.0f} s; analyser before the tank passes 90 after the line delay + {own:.2f} s:",
        *[f"  delay {d:.1f} s: {d + own:.1f} s; left {t90 - d - own:.0f} s = {(t90 - d - own) / 60:.2f} min" for d in (fast, slow)]])
    first, second = project_tanks()
    y0, limit, uk = (100 * read("design", k) for k in
                     ("product_purity", "rule_product_purity_min", "rule_product_purity_alarm_uk"))
    cyc = read("design", "cycle_time")
    save("h_project", [
        f"product tank {read('design', 'oxygen_buffer_volume'):g} m3 at {read('design', 'product_pressure_min_herat'):.2f} bar,"
        f" delivery tank {read('design', 'oxygen_tank_volume'):g} m3 at {read('design', 'oxygen_tank_start'):g} bar,"
        f" {read('design', 'site_herat_temperature_hot'):g} C, {read('design', 'train_capacity'):g} Nm3/h",
        f"time constants {first:.2f} and {second:.1f} min",
        f"feed falls {y0:g} to 80: passes {limit:g} after {time_to_limit(first, y0, 80, limit):.2f} min (product tank alone),"
        f" {time_to_limit(second, y0, 80, limit):.1f} min (delivery tank alone),"
        f" {two_tanks_to_limit(first, second, y0, 80, limit):.1f} min (both in series)",
        f"cycle {cyc:g} s: amplitude ratio {1 / math.sqrt(1 + (2 * math.pi * first * 60 / cyc)**2):.4f} product tank;"
        f" analyser 5 s {1 / math.sqrt(1 + (2 * math.pi * 5 / cyc)**2):.3f}",
        f"limits: WHO {limit:g}, design {y0:g}, United Kingdom {uk:g} %",
        f"air pressure of the scene {P_SITE} kPa; monthly mean of Herat {read('design', 'site_herat_pressure_measured'):.1f};"
        f" Kabul: exercise 81.5, monthly mean {read('design', 'site_kabul_pressure_measured'):.1f}"])
    table("ch27-tank.csv", ["t", "inlet", "tank"],
          [(t, 92 if t < 0 else 80, 92 if t < 0 else 80 + 12 * math.exp(-t / tau)) for t in
           [-3, -1e-6, 0] + [.5 * k for k in range(1, 61)]])
    table("ch27-line.csv", ["t", "slow", "fast"],
          [(t, *[92 if t < d else 80 + 12 * math.exp(-(t - d) / 5) for d in (slow, fast)]) for t in
           [k * 1.0 for k in range(0, 121)]])
    # i, j
    x = calibrated(RAW_GAS, RAW_LOW, RAW_HIGH, 0, X_HIGH)
    centre, u, shares = combined(panel_model, [v for _, v, _ in PANEL], [s for *_, s in PANEL])
    den = RAW_HIGH - RAW_LOW
    save("i_calibration", [
        f"slope {den / X_HIGH:.5f}; x = {x:.4f} %",
        f"only nitrogen (shift): {RAW_GAS - RAW_LOW:.2f}; only span gas (ratio): {RAW_GAS * X_HIGH / RAW_HIGH:.3f}",
        f"only span gas (shift): {RAW_GAS + X_HIGH - RAW_HIGH:.2f}",
        f"calibration in air alone as span (20.95 reads {RAW_LOW + den / X_HIGH * 20.95:.2f}), ratio: {RAW_GAS * 20.95 / (RAW_LOW + den / X_HIGH * 20.95):.2f}",
        f"with +/-0.1 on the air reading: {20.95 / 20.75 * 90.6 - 90.6:+.2f} points per 0.2; 0.1 -> {90.6 * .1 / 20.85:.2f}",
        f"drift in six months {x - RAW_GAS:.2f}, per month {(x - RAW_GAS) / 6:.2f}; 0.3 allowed: {0.3 / ((x - RAW_GAS) / 6) * 30.44 / 7:.1f} weeks",
        f"raw 90.0 means {calibrated(90, RAW_LOW, RAW_HIGH, 0, X_HIGH):.2f} %"])
    save("j_uncertainty", [
        *[f"{n:26s} u = {s:.4f}  share {h:+.4f}  part of u2 {100 * h * h / u / u:5.1f} %"
          for (n, _, s), h in zip(PANEL, shares)],
        f"slopes: {(RAW_GAS - RAW_LOW) / den:.4f}, {X_HIGH / den:.4f}, {-x / den:.4f}, {-(X_HIGH - x) / den:.4f}, pressure {-x / P_SITE:.4f}",
        f"x = {centre:.3f}, u = {u:.4f}, U(k=2) = {2 * u:.3f}: {centre - 2 * u:.2f} to {centre + 2 * u:.2f}; (x-90)/u = {(centre - 90) / u:.1f}",
        f"sum of squares {sum(h * h for h in shares):.5f}; linear sum {sum(abs(h) for h in shares):.3f}",
        f"with span gas U = 1.0: u = {math.sqrt(u * u + (shares[0] * 2)**2 - shares[0]**2):.3f}",
        f"without the drift: {math.sqrt(u * u - shares[4]**2):.4f}; readings halved: {math.sqrt(u * u - .75 * (shares[1]**2 + shares[2]**2 + shares[3]**2)):.4f}",
        f"handheld: 93.7 -> {93.7 * (1 - pw / P_SITE):.2f}, 3 % of reading as limit: {.03 * 92:.2f}: {92 - .03 * 92:.1f} to {92 + .03 * 92:.1f}",
        f"ultrasonic: {100 * y_app:.1f} -> {100 * round(y_app, 3) / lin:.2f}, thermometer 0.5 K limit: {100 * abs(warm) * .5 / lin:.2f}"
        f" (hand formula {2.70 * .5 / lin:.2f}); u = {100 * abs(warm) * .5 / math.sqrt(3) / lin:.2f}",
        f"normal distribution within 2 standard deviations: {math.erf(2 / math.sqrt(2)):.4f}"])
    # examples and exercises
    e10 = e_water(10)
    save("m_examples", [
        f"1: Kabul, meter for 5.0 bar gauge at 91 kPa (5.91 abs), 25 C, now 5.0 gauge at 81.5 kPa (5.815), 10 C:"
        f" {normal_flow_factor(5.815, 283.15, 1, 5.91, 298.15, 1):.4f}, 30.0 -> {30 * normal_flow_factor(5.815, 283.15, 1, 5.91, 298.15, 1):.2f}",
        f"2: nitrogen reads 0.8, gas of 99.5 reads 98.2: slope {(98.2 - .8) / 99.5:.5f}; raw 93.0 -> {calibrated(93, .8, 98.2, 0, 99.5):.3f}",
        f"   u: gas 0.10, readings 0.15: {combined(lambda a, b, c, d: calibrated(a, b, c, 0, d), [93, .8, 98.2, 99.5], [.15, .15, .15, .1])[1]:.4f}",
        f"3: ultrasonic 95.0 -> {95 / lin:.2f}; handheld in gas saturated 10 C at 91 kPa: y_w {e10 / 91:.5f}",
        f"   89.6 wet -> dry {89.6 / (1 - e10 / 91):.2f}"])
    dly = transport_delay(L=25, d=.006, P=600, T=298.15, flow=1.0, P_flow=91, T_flow=298.15)
    save("x_exercises", [
        f"1: 11.2 mA on 0 to 16 bar: {from_current(11.2, 0, 16):.2f} bar; 3.2 mA fault",
        f"2: 110.51 ohm: {pt100_inverse(110.51):.2f} C",
        f"3: one gamma for all gases: {92 + heavy * 100 * mix['Ar']:.1f}",
        f"4: E = -28.0 mV: y = {100 * YO * math.exp(28.0 / rt4f):.2f} %; at 933 K: {100 * YO * math.exp(28.0 / (rt4f * 933 / 923)):.2f} %",
        f"5: ultrasonic at the ceiling reads {100 * ceiling * lin:.1f}",
        f"6: 25 m, 6 mm, 6 bar, 1 L/min: volume {math.pi / 4 * 36 * 25 / 1000:.3f} L, {dly:.0f} s; at 91 kPa {dly * 91 / 600:.1f} s",
        f"7: -20 C at 7 bar: frost at 91 kPa {dew(e_ice(-20) * 91 / 700):.1f} C; {1e6 * e_ice(-20) / 700:.0f} ppm",
        f"8: raw 88.9 -> {calibrated(88.9, RAW_LOW, RAW_HIGH, 0, X_HIGH):.2f}; lower edge {calibrated(88.9, RAW_LOW, RAW_HIGH, 0, X_HIGH) - 2 * u:.2f}",
        f"9: Kabul 81.5 with span at 91.0: 92 -> {92 * 81.5 / 91:.1f}, shown 82.4 -> {82.4 * 91 / 81.5:.1f}"])
    rec = lambda v, unit, note, tag="computed": dict(                                # noqa: E731
        value=v, unit=unit, tag=tag, retrieved="2026-12-24", note=note, source="companion/ch27/oxygen_instruments.py")
    publish("ch27", {
        "panel_reading_calibrated": rec(round(centre, 2), "%", "teaching scene: O2 of the product, dry, after two-gas calibration"),
        "panel_expanded_uncertainty": rec(round(2 * u, 2), "%", "teaching scene: expanded uncertainty, k = 2"),
        "ultrasonic_argon_factor": rec(round(lin, 4), "", "two-gas ultrasonic reading / true O2, for argon in the ratio of air"),
        "tank_time_constant": rec(round(tau, 2), "min", "teaching case: 2 m3, 5 bar abs, 20 Nm3/h"),
    })


if __name__ == "__main__":
    main()
