"""Appendix H: conversion and testing of published numbers, quotation chains,
combination of sources, share of an assumption in the uncertainty, lost links.

    python companion/app_h/sources_h.py
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")

GAMMA = constant("air_heat_capacity_ratio")
Y_O = constant("air_oxygen")
P0 = constant("unit_atm") / 1e3                                    # kPa
R = constant("gas_constant")
V_M = R * 273.15 / (P0 * 1e3)                                      # m3/mol, reference state
RHO_O2 = constant("molar_mass_oxygen") / V_M                       # kg/Nm3
PSI_KPA = constant("unit_psi") / 1e3
KJ_PER_KWH = 3600.0

# Sulc and Kos 2023, Table 5: purity %, air factor, recovery, kJ/kg O2, kWh/Nm3 O2 as printed
TABLE5 = [(94.65, 14.2, .32, 3675, .767), (94.5, 13.4, .34, 3478, .726), (94.55, 13.0, .35, 3384, .707),
          (94.38, 12.6, .36, 3287, .686), (94.46, 12.7, .35, 3306, .690), (94.31, 12.3, .36, 3214, .671),
          (94.05, 12.0, .37, 3147, .657), (93.29, 11.3, .39, 2972, .621), (93.56, 11.3, .39, 2971, .620),
          (91.97, 10.6, .41, 2828, .591), (91.99, 10.6, .41, 2825, .590), (90.98, 10.2, .42, 2759, .576),
          (89.44, 9.7, .44, 2663, .556)]
PRINTED_FACTOR = 2.088e-4                                          # kWh/Nm3 per kJ/kg, note *3 of that table


# ---- lesson a: bases
# [start: basis]
def per_volume(e_mass):
    """kJ per kg of O2 -> kWh per Nm3 of O2: multiply by the density at the reference state."""
    return e_mass * RHO_O2 / KJ_PER_KWH


def per_oxygen(e_product, purity):
    """kWh per Nm3 of product -> kWh per Nm3 of the oxygen in it."""
    return e_product / purity
# [end: basis]


# ---- lesson b: the source's own equation (8), per Nm3 of oxygen
def isentropic(ratio):
    k = (GAMMA - 1) / GAMMA
    return (ratio ** k - 1) / k


def air_work(t1, p1, p2, eta):
    """kJ per Nm3 of air. One stage, ideal gas."""
    return P0 * t1 / 273.15 * isentropic(p2 / p1) / eta


def compression_energy(t1, p1, p2, eta, recovery, y_o=Y_O):
    return air_work(t1, p1, p2, eta) / (y_o * recovery) / KJ_PER_KWH


BASE = dict(t1=293.15, p1=P0, p2=650.0, eta=.76, recovery=.39)


# ---- lesson d: chain of quotations
def right_after(a, k):
    return a ** k


# ---- lesson e: two or more sources
def gap(x1, u1, x2, u2):
    return abs(x1 - x2) / math.hypot(u1, u2)


# [start: mean]
def weighted_mean(values):
    """[(x, u), ...] -> mean, its standard uncertainty, chi-squared, degrees of freedom."""
    w = [1 / u ** 2 for _, u in values]
    mean = sum(wi * x for wi, (x, _) in zip(w, values)) / sum(w)
    chi2 = sum(((x - mean) / u) ** 2 for x, u in values)
    return mean, 1 / math.sqrt(sum(w)), chi2, len(values) - 1
# [end: mean]


ARGON = [(9332.0, 3.0), (9333.2, 2.1), (9334.4, .7)]               # umol/mol: Park 2001-02, Tohjima 2003-04, Aoki 2015
OXYGEN = [(2000, 209392.0, 3.0), (2015, 209339.1, 1.1)]            # Tohjima, Aoki, Hateruma
LOSS = 19e-6                                                       # part of the O2 lost in a year (Scripps)


def ceiling(o, ar):
    return o / (o + ar)


# ---- lesson f: which input matters
def exponents(p):
    """Relative sensitivity m_i = d ln e / d ln x_i."""
    k = (GAMMA - 1) / GAMMA
    r = (p["p2"] / p["p1"]) ** k
    return {"t1": 1.0, "p2": k * r / (r - 1), "eta": -1.0, "recovery": -1.0}


HALF = {"t1": 10.0, "p2": 50.0, "eta": .05, "recovery": .05}       # half width of each interval, chosen


def budget(p=BASE, half=HALF):
    m = exponents(p)
    rel = {i: half[i] / math.sqrt(3) / p[i] for i in half}
    part = {i: (m[i] * rel[i]) ** 2 for i in half}
    total = sum(part.values())
    return {i: (m[i], rel[i], abs(m[i]) * rel[i], part[i] / total) for i in half}, math.sqrt(total)


# ---- lesson g: links
PEW = [(2, .20), (10, .38)]                                        # age in years, share lost


def link_rate(age, lost):
    return -math.log(1 - lost) / age


# ---- printing
def save(name, header, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.6g}" if isinstance(v, float) else v for v in r] for r in rows])


def four():
    """The published energies on their own basis and per Nm3 of pure oxygen."""
    rows = []
    vsa = per_oxygen(.39, .93)
    p_low, p_high = P0 + 2.7 * PSI_KPA, P0 + 65 * PSI_KPA
    boost = air_work(293.15, p_low, p_high, .76) / KJ_PER_KWH / .93
    rows.append(("vsa", .39, vsa, vsa + boost))
    rows.append(("pilot", .621, per_volume(2972), per_volume(2972)))
    rows.append(("path", 1.2, per_oxygen(1.2, .93), per_oxygen(1.2, .93)))
    rows.append(("small", *[1450 * RHO_O2 / 1e3] * 3))
    return rows, boost


def main():
    f, boost = four()
    lines = ["Reference state: 0 C, 101.325 kPa", f"V_m = {V_M * 1e3:.4f} L/mol, density of O2 = {RHO_O2:.4f} kg/Nm3",
             "", "a. Published energies (kWh/Nm3)", "name     printed   per Nm3 O2   with booster"]
    lines += [f"{n:8}{a:8.3f}{b:12.3f}{c:14.3f}" for n, a, b, c in f]
    lines += [f"booster 2.7 -> 65 psig: {boost:.4f} kWh per Nm3 O2", "",
              "b. Test of Table 5 (Sulc and Kos 2023)",
              f"true factor = {RHO_O2 / KJ_PER_KWH:.4e}, printed {PRINTED_FACTOR:.3e}, "
              f"ratio {RHO_O2 / KJ_PER_KWH / PRINTED_FACTOR:.3f}",
              " purity kJ/kg printed  implied density  corrected  from eq. 8"]
    for pur, af, rec, em, ev in TABLE5:
        own = air_work(293.15, P0, 650, .76) * af / (pur / 100) / KJ_PER_KWH
        lines.append(f"{pur:7.2f}{em:6d}{ev:8.3f}{ev * KJ_PER_KWH / em:15.3f}{per_volume(em):13.3f}{own:12.3f}")
    w = air_work(293.15, P0, 650, .76)
    lines += [f"work per Nm3 air = {w:.1f} kJ; isentropic term (1.7009...) = {(650 / P0) ** (2 / 7):.4f}",
              f"by hand with recovery 0.39: {compression_energy(**BASE):.3f} kWh/Nm3",
              f"with air factor 11.3, purity 93.29 %: {w * 11.3 / .9329 / 3600:.3f}",
              "cause of the difference with 1.179: measured y_O = 0.2109 and",
              f"recovery {.9329 / 11.3 / .2109:.4f} from the air factor (set 8)",
              f"  y_O alone {compression_energy(**BASE, y_o=.2109):.3f}, recovery alone "
              f"{compression_energy(**{**BASE, 'recovery': .3915}):.3f}, both "
              f"{compression_energy(**{**BASE, 'recovery': .3915}, y_o=.2109):.3f}",
              f"recovery 0.45 at the same pressure: {compression_energy(**{**BASE, 'recovery': .45}):.3f}",
              f"set 7 in kWh/t: {3147 / 3.6:.0f} and {.657 / RHO_O2 * 1e3:.0f}; the paper compares with 892",
              f"project at full load: {read('design', 'energy_specific_full')} per Nm3 of product",
              f"  = "
              f"{per_oxygen(read('design', 'energy_specific_full'), .93):.3f} per Nm3 O2; 30 Nm3/h: "
              f"{30 * per_oxygen(read('design', 'energy_specific_full'), .93):.1f} kW",
              f"set 1 in kWh/t: {3675 / 3.6:.0f}; middle of 1450-1530 = 1490; ratio {3675 / 3.6 / 1490:.3f}",
              f"printed column in kWh/t: {.767 / RHO_O2 * 1e3:.0f}; ratio {.767 / RHO_O2 * 1e3 / 1490:.3f}",
              f"30 Nm3/h: {30 * .621:.1f} kW against {30 * per_volume(2972):.1f} kW", "",
              "d. Quotation chain", "steps  any error 16.9 %  major error 8.0 %"]
    lines += [f"{k:5d}{right_after(.831, k):15.3f}{right_after(.92, k):18.3f}" for k in range(1, 6)]
    lines.append(f"half right after {math.log(.5) / math.log(.831):.2f} steps")
    m, u, c, nu = weighted_mean(ARGON)
    lines += ["", "e. Argon in dry air (umol/mol)", f"weighted mean {m:.2f}, u = {u:.2f}, chi2 = {c:.3f}, "
              f"nu = {nu}, Birge ratio = {math.sqrt(c / nu):.2f}",
              "weights: " + ", ".join(f"{1 / s ** 2:.4f}" for _, s in ARGON),
              f"gap of the first and the last: {gap(*ARGON[0], *ARGON[2]):.2f}"]
    (_, x1, u1), (_, x2, u2) = OXYGEN
    m, u, c, nu = weighted_mean([(x1, u1), (x2, u2)])
    lines += ["oxygen 2000 and 2015", f"difference {x1 - x2:.1f}, u = {math.hypot(u1, u2):.2f}, gap {gap(x1, u1, x2, u2):.1f}",
              f"mean {m:.1f}, u = {u:.2f}, chi2 = {c:.0f}, Birge ratio {math.sqrt(c / nu):.1f}",
              f"expected fall in 15 years: {15 * LOSS * x1 * (1 - x1 / 1e6):.1f} to {15 * LOSS * x1:.1f}",
              f"41 per meg in O2/N2 between the two scales: {41 * x2 / 1e6 * (1 - x2 / 1e6):.1f} umol/mol",
              f"ceiling 1976 values: {100 * ceiling(Y_O, constant('air_argon')):.4f} %",
              f"ceiling with 2015 values: {100 * ceiling(x2 / 1e6, 9334.4e-6):.4f} %",
              f"0.1 % more argon alone: {100 * ceiling(Y_O, 1.001 * constant('air_argon')):.4f} %"]
    b, tot = budget()
    e = compression_energy(**BASE)
    lines += ["", "f. Which input matters", "input       value  half-width      m   u_rel %   part %  share of variance %"]
    lines += [f"{i:9}{BASE[i]:8.4g}{HALF[i]:10.3g}{v[0]:9.3f}{100 * v[1]:9.2f}{100 * v[2]:9.2f}{100 * v[3]:12.1f}" for i, v in b.items()]
    lines.append(f"e = {e:.3f}, u_rel = {100 * tot:.1f} %, u = {e * tot:.3f}")
    for name in ("recovery", "eta"):
        b2, t2 = budget(half={**HALF, name: HALF[name] / 5})
        lines.append(f"interval of {name} five times narrower: u_rel = {100 * t2:.1f} %")
    lines.append(f"m_P is above 1 when the pressure ratio is below gamma^(1/kappa) = {GAMMA ** (GAMMA / (GAMMA - 1)):.2f}")
    e_path = per_oxygen(1.2, .93)
    lines += [f"1.2 per Nm3 of product = {e_path:.3f} per Nm3 O2: {(e_path - e) / (e * tot):.1f} u above", "",
              "g. Links (Pew 2024)"]
    lines += [f"age {a:2d} y, lost {s:.2f}: constant rate {link_rate(a, s):.4f} 1/y" for a, s in PEW]
    h = link_rate(*PEW[1])
    lines += [f"rate of 10 years predicts for 2 years {1 - math.exp(-2 * h):.3f}, seen 0.20",
              f"rate of 2 years predicts for 10 years {1 - math.exp(-10 * link_rate(*PEW[0])):.3f}, seen 0.38",
              f"mean rate between age 2 and 10: {math.log(.80 / .62) / 8:.4f} 1/y"]
    write_output(__file__, "sources_h", lines)

    save("app-h-four", ["row", "printed", "common", "end"], [(i + 1, a, b, c) for i, (_, a, b, c) in enumerate(f)])
    save("app-h-table5", ["mass", "printed", "correct", "eq"],
         [(em, ev, per_volume(em), w * af / (pur / 100) / 3600) for pur, af, _, em, ev in TABLE5])
    save("app-h-chain", ["k", "all", "major"], [(k, .831 ** k, .92 ** k) for k in range(0, 7)])
    save("app-h-argon", ["row", "x", "u"], [(i + 1, *ARGON[j]) for i, j in enumerate((0, 1, 2))])
    save("app-h-budget", ["row", "share"], [(i + 1, 100 * v[3]) for i, v in enumerate(b.values())])
    save("app-h-links", ["age", "constant"], [(a / 4, 100 * math.exp(-h * a / 4)) for a in range(0, 49)])


if __name__ == "__main__":
    main()
