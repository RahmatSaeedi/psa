"""Chapter 22: balances and bed sizing of one train, step by step.

    python companion/ch22/sizing22.py          seconds

The values of the project are read by name from "design" and rebuilt here
from the relations of the chapter; test_sizing22.py compares both. The
slow simulator runs come from variants22.py (expected/variants22.json).
Volumes are dry gas at 0 C and 101.325 kPa (Nm3), pressures absolute.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
import sys
from statistics import NormalDist

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output  # noqa: E402
from design.process import (BASE, EQUALISE, FEED_FULL_AT,  # noqa: E402
                            FEED_START)
from psa.parameters import AIR, LILSX, MOL_PER_NM3, R  # noqa: E402
from psa.physics import equilibrium  # noqa: E402

YN, YO, YAR = AIR
EPS_B, EPS_P = constant("psa_bed_porosity"), constant("psa_pellet_porosity")
RHO_P = constant("psa_pellet_density")
RHO_B = (1 - EPS_B) * RHO_P                               # kg/m3
EPS_T = EPS_B + (1 - EPS_B) * EPS_P
MW = {"n2": 28.0134, "o2": 31.9988, "ar": 39.948}         # g/mol


def d(name):
    return read("design", name)


# the project, by name
CAP, PURITY, PSI = (d(k) for k in ("train_capacity", "product_purity",
                                   "recovery_design"))
DIA, HEIGHT = d("vessel_inner_diameter"), d("bed_height")
AIR_FLOW, PEAK = d("feed_flow"), d("demand_design_peak")
BUSY = d("demand_design_busiest_hour")
MAKER = d("rule_feed_air_air_factor")          # Nm3 of air per Nm3, a maker
LOW = d("rule_adsorbent_recovery")             # recovery of a pilot plant
P_FEED, VALVE = d("feed_pressure") * 1e5, BASE.C_feed     # Pa; fully open


def psa_table(name):
    path = os.path.join(ROOT, "companion", "psa", "expected", name)
    with open(path, encoding="utf-8") as fh:
        return fh.read().splitlines()


# ---- lesson a, b: balances -------------------------------------------------
# [start: balance]
def feed(product, y_p, psi):
    """Dry air: the oxygen that arrives is psi times the oxygen fed."""
    return y_p * product / (YO * psi)


def streams(product, y_p, y_ar, psi):
    """N2, O2, Ar (Nm3/h) of feed, product and waste."""
    f = feed(product, y_p, psi) * AIR
    p = product * np.array([1 - y_p - y_ar, y_p, y_ar])
    return f, p, f - p
# [end: balance]


def recovery_from_analyses(y_f, y_p, y_w):
    return y_p * (y_f - y_w) / (y_f * (y_p - y_w))


def slope(y_f, y_p, y_w):
    """Fall of the recovery for a unit rise of the waste analysis."""
    return y_p * (y_p - y_f) / (y_f * (y_p - y_w)**2)


def pilot():
    """Set 8 of Sulc and Kos 2023: does the measured plant close?"""
    y_f, y_p, y_w, y_ar = 0.2109, 0.9329, 0.1353, 0.0411
    air, prod = 17.2, 1.70                                # kg/h
    m_p = (y_p * MW["o2"] + y_ar * MW["ar"]
           + (1 - y_p - y_ar) * MW["n2"])
    n_f, n_p = air / 28.964, prod / m_p                   # kmol/h
    y_calc = (y_f * n_f - y_p * n_p) / (n_f - n_p)
    by_flow = y_p * n_p / (y_f * n_f)
    lost = y_f * n_f - y_p * n_p - y_w * (n_f - n_p)
    return dict(n_f=n_f, n_p=n_p, m_p=m_p, ratio=n_f / n_p, y_calc=y_calc,
                y_w=y_w, by_flow=by_flow, slope=slope(y_f, y_p, y_w),
                by_gas=recovery_from_analyses(y_f, y_p, y_w),
                missing=lost / (y_f * n_f))


# ---- lesson c: recovery ----------------------------------------------------
def fig2b():
    """(product, feed, measured %, computed %) of validate_sun.txt."""
    rows = []
    for line in psa_table("validate_sun.txt"):
        if re.match(r"\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+\s+[+-][\d.]+\s", line):
            rows.append([float(x) for x in line.split()[:4]])
    return np.array(rows)


def factor_equal_purity(y=92.6):
    """Measured / simulated recovery where BOTH have the purity y (%)."""
    t = fig2b()
    q, f, meas, comp = t.T
    psi_m, psi_s = (x * q / (21 * f) for x in (meas, comp))
    down = slice(int(comp.argmax()), None)     # purity falls with product
    m = np.interp(-y, -meas, psi_m)
    s = np.interp(-y, -comp[down], psi_s[down])
    return m, s, m / s


# [start: dead]
def dead_factor(n_low, n_top, n_f, n_p, x=0.5):
    """n_low, n_top: gas (mol) that leaves the lower and the upper space
    when the bed is blown down; n_f, n_p: feed and product (mol) of the
    same half cycle; x: part of the upper gas that purges nothing."""
    return (1 - x * n_top / n_p) / (1 + n_low / n_f)
# [end: dead]


def dead(D=None):
    D = D or DIA
    area, head = math.pi * D**2 / 4, math.pi * D**3 / 24
    low = 0.4 * head + 0.7 * area * d("bed_guard_height")
    top = 0.4 * (head + area * d("bed_balls_height"))
    rows = [s.split() for s in psa_table("base_pressures.txt")[1:]]
    p_eq, p_min = float(rows[0][2]), min(float(r[2]) for r in rows)
    n = [(p_eq - p_min) * 1e5 * v / (R * 298.15) for v in (low, top)]
    half = d("cycle_half_time")
    c = MOL_PER_NM3 * half / 3600
    n_p = CAP * c
    n_f = feed(CAP, PURITY, read("psa", "recovery")) * c
    return dict(area=area, head=head, low=low, top=top, p_eq=p_eq,
                p_min=p_min, n_low=n[0], n_top=n[1], n_p=n_p, n_f=n_f,
                x_low=n[0] / n_f, x_top=n[1] / n_p,
                factor=dead_factor(*n, n_f, n_p))


def upper_free():
    """m3 of the upper head above the end of the strainer: no balls there.
    Slices pi a^2 (1 - z^2/b^2) from h to b, with a = D/2, b = D/4."""
    a, b = DIA / 2, DIA / 4
    x = 1 - d("vessel_strainer_length_top") / 1000 / b
    return math.pi * a**2 * b * (2 / 3 - x + x**3 / 3)


def dead_of_the_bed(free=0.0):
    """The same relation with the flows of the 0.60 m bed itself. Its
    product (35) and its air (345) contain the loss already; so the loss
    is added to the first and taken from the second. `free`: volume (m3)
    of the upper space without balls, with gas in all of it, not in 0.4."""
    x = dead()
    c = MOL_PER_NM3 * d("cycle_half_time") / 3600
    n_top = x["n_top"] * (1 + 0.6 * free / x["top"])
    n_p = CAP * c + 0.5 * n_top
    n_f = AIR_FLOW * c - x["n_low"]
    return n_f, n_p, dead_factor(x["n_low"], n_top, n_f, n_p), n_top


def estimates():
    sim, age = read("psa", "recovery"), d("recovery_factor_ageing")
    f_dead, f_flow = dead()["factor"], 31.4 / 34.1
    f_pure = factor_equal_purity()[2]
    return dict(sim=sim, f_flow=f_flow, f_pure=f_pure, f_dead=f_dead,
                age=age, high=sim * f_flow * f_dead * age,
                low=sim * f_pure * f_dead * age)


# ---- lesson d: mass --------------------------------------------------------
def swing():
    """Nitrogen per kg between feed air at P_H and waste at P_L, 25 C."""
    f, p, w = streams(CAP, PURITY,
                      read("psa", "argon_in_product"), d("recovery_design"))
    high = AIR * d("cycle_pressure_high") * 1e5
    low = w / w.sum() * d("cycle_pressure_low") * 1e5
    q = [equilibrium(LILSX, x[:, None], 298.15)[0, 0] for x in (high, low)]
    gas = EPS_T * (high[0] - low[0]) / (RHO_B * R * 298.15)
    held = (f[0] - p[0]) * MOL_PER_NM3 / 3600              # mol/s
    return dict(high=high, low=low, q=q, dq=q[0] - q[1], gas=gas,
                total=q[0] - q[1] + gas, held=held,
                per_half=held * d("cycle_half_time"))


def one_bed():
    """Nitrogen (mol per kg of one bed) of the simulated project cycle from
    the end of the purge to the end of adsorption: feed - product, plus
    what the equalisation brings, minus what the purge takes."""
    c = cases()["design"]
    kg = RHO_B * c["length"]
    half = d("cycle_half_time")
    y_p = 1 - c["purity"] - c["Ar"]
    net = (YN * c["feed"] - y_p * c["product"]) * half / kg
    eq = c["loads"]["equalise"]["link"] / kg
    purge = c["loads"]["adsorb"]["link"] / kg
    return net, eq, purge


def compression_work(P2=6.5, P1=1.01325, T=298.15, eta=0.65):
    """kWh per Nm3 of air: one isentropic stage divided by eta."""
    k = 0.4 / 1.4
    return (R * T / k * ((P2 / P1)**k - 1) / eta * MOL_PER_NM3 / 3.6e6)


def bed_profile():
    """Zeolite of the simulated design cycle along the bed: loading of N2
    after adsorption and after the purge; the same in equilibrium at the
    temperature found there."""
    c = cases()["design"]
    z, qa, Ta = map(np.array, c["profiles"]["adsorb A"])
    _, qb, Tb = map(np.array, c["profiles"]["adsorb B"])
    s = swing()
    eq = [np.array([equilibrium(LILSX, p[:, None], t)[0, 0] for t in T])
          for p, T in ((s["high"], Ta), (s["low"], Tb))]
    return z, qa, qb, Ta - 273.15, Tb - 273.15, eq[0], eq[1]


# ---- lesson e: cycle time --------------------------------------------------
def cycle_table():
    rows = []
    for line in psa_table("table_cycle_time.txt"):
        m = re.match(r"t_ad = (\d+) s\s+(.*)", line)
        if m:
            x = [float(v) for v in m[2].replace("*", "").split()]
            t, psi, g, bsf, e = int(m[1]), x[1], x[2], x[3], x[4]
            cyc = 2 * (t + 10)
            rows.append([t, cyc, psi, g, bsf, e, 8760 * 3600 / cyc])
    return rows


# ---- lesson f, g: area, height, lift ---------------------------------------
# [start: bed]
def diameter(n_feed, flux):
    """n_feed mol/s of air, flux mol/(s m2) that 1 m2 of bed takes."""
    return math.sqrt(4 * n_feed / (math.pi * flux))


def zeolite(D, L):
    return RHO_B * math.pi * D**2 / 4 * L
# [end: bed]


def product_of(D, flux, psi, y_p=PURITY):
    """Product (Nm3/h) of a train with beds of diameter D."""
    return (flux * math.pi * D**2 / 4 * psi * YO / y_p
            * 3600 / MOL_PER_NM3)


def ergun_terms(P, T=298.15):
    """a (Pa s/m2) and b (Pa s2/m3) of dP/dz = a u + b u2, air."""
    rho = P * constant("molar_mass_dry_air") / (R * T)
    mu = (constant("sutherland_beta") * T**1.5
          / (T + constant("sutherland_temperature")))
    dp = constant("psa_pellet_diameter")
    return (150 * mu * (1 - EPS_B)**2 / (EPS_B**3 * dp**2),
            1.75 * rho * (1 - EPS_B) / (EPS_B**3 * dp), rho, mu)


# [start: lift]
def lift_velocity(P, T=298.15):
    """Superficial velocity at which the gradient carries the bed."""
    a, b, rho, _ = ergun_terms(P, T)
    w = (1 - EPS_B) * (RHO_P - rho) * constant("standard_gravity")
    return (math.sqrt(a * a + 4 * b * w) - a) / (2 * b)


def opening_velocity(C, P, P_F=P_FEED, T=298.15):
    """Choked valve of size C (mol/(s Pa m2)) into a bed at pressure P."""
    return C * P_F * R * T / P
# [end: lift]


def smallest_safe_pressure(C, share=0.7):
    """Bed pressure at which the valve may be opened with size C."""
    lo, hi = 0.8e5, P_FEED
    for _ in range(60):
        mid = (lo + hi) / 2
        ok = opening_velocity(C, mid) <= share * lift_velocity(mid)
        lo, hi = (lo, mid) if ok else (mid, hi)
    return hi


def lift_at_start(C):
    P = float(psa_table("base_pressures.txt")[1].split()[1]) * 1e5
    return opening_velocity(C, P) / lift_velocity(P)


# ---- lesson h: sensitivity -------------------------------------------------
def cases():
    path = os.path.join(HERE, "expected", "variants22.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def chance_enough(capacity, need, s):
    return NormalDist().cdf(math.log(capacity / need) / s)


# ---- output ----------------------------------------------------------------
def save(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch22-{name}.csv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def lesson_a():
    f, p, w = streams(CAP, PURITY, read("psa", "argon_in_product"), PSI)
    out = ["One train, 35 Nm3/h, psi = 0.45 (Nm3/h)",
           "          N2      O2      Ar     sum"]
    for name, x in (("feed", f), ("product", p), ("waste", w)):
        out.append(f"{name:8}" + "".join(f"{v:7.2f} " for v in x)
                   + f"{x.sum():7.2f}")
    out += [f"argon in product {read('psa', 'argon_in_product'):.4f}",
            "waste: " + " ".join(f"{x:.4f}" for x in w / w.sum()),
            f"feed {f.sum() * MOL_PER_NM3 / 3600:.3f} mol/s, F/P "
            f"{f.sum() / CAP:.3f}"]
    p_a = d("site_herat_pressure_standard")
    for case in ("hot", "wet"):
        pw = d("site_herat_water_pressure_" + case)
        dry = f.sum() * MOL_PER_NM3 * 0.018015
        out.append(f"water {case}: ratio {pw / (p_a - pw):.5f}, in "
                   f"{dry * pw / (p_a - pw):.2f} kg/h")
    line = (BASE.P_feed + BASE.P_extra) / 1000             # kPa
    dew = d("feed_pressure_dew_point")
    ps = 0.61094 * math.exp(17.625 * dew / (243.04 + dew))
    out.append(f"to the beds: p_s {ps:.4f} kPa, ratio {ps / (line - ps):.6f},"
               f" {dry * ps / (line - ps):.3f} kg/h")
    t = pilot()
    out += ["", "Pilot plant, set 8 (Sulc and Kos 2023)",
            f"product {t['m_p']:.2f} g/mol; feed {t['n_f']:.4f}, product "
            f"{t['n_p']:.5f} kmol/h; ratio {t['ratio']:.2f}",
            f"O2 in waste: balance {t['y_calc']:.4f}, measured "
            f"{t['y_w']:.4f}, missing {100 * t['missing']:.1f} % of the "
            "O2 fed",
            f"recovery: flows {t['by_flow']:.3f}, analyses {t['by_gas']:.3f}"
            f"; slope {t['slope']:.2f}"]
    return out


def lesson_b():
    out = ["The same product with any recovery (Nm3/h, 35 of product)",
           "psi     F      W    y_W O2   sum of errors"]
    rows = []
    for psi in (0.2, 0.3, PSI, read("psa", "recovery"), 0.8, 0.95, 1.0):
        f, p, w = streams(CAP, PURITY, read("psa", "argon_in_product"), psi)
        out.append(f"{psi:.3f} {f.sum():6.1f} {w.sum():6.1f} "
                   f"{w[1] / w.sum():8.4f} {abs((f - p - w)).sum():8.1e}"
                   f"  Ar waste {w[2]:.2f} N2 waste {w[0]:.1f}")
    for psi in np.linspace(0.2, 1, 81):
        f, p, w = streams(CAP, PURITY, read("psa", "argon_in_product"), psi)
        rows.append([psi, f.sum(), 100 * w[1] / w.sum()])
    save("freedom", ["psi", "feed", "yw"], rows)
    return out


def lesson_c():
    x, e = dead(), estimates()
    m, s, f = factor_equal_purity()
    out = [f"head {x['head']:.5f} m3, area {x['area']:.4f} m2",
           f"lower gas {x['low']:.4f} m3, upper gas {x['top']:.4f} m3",
           f"pressure {x['p_eq']:.3f} -> {x['p_min']:.3f} bar",
           f"n_low {x['n_low']:.2f}, n_top {x['n_top']:.2f}, n_F "
           f"{x['n_f']:.1f}, n_P {x['n_p']:.2f} mol",
           f"x_low {x['x_low']:.4f}, x_top {x['x_top']:.4f}, f_dead "
           f"{x['factor']:.4f}",
           f"f_model: equal flows {e['f_flow']:.3f}; equal purity 92.6 %: "
           f"{m:.3f}/{s:.3f} = {f:.3f}",
           "flows of the 0.60 m bed itself: n_F {:.1f}, n_P {:.2f}, f_dead "
           "{:.3f}".format(*dead_of_the_bed()),
           f"upper head without balls {1000 * upper_free():.2f} L; then n_top "
           "{3:.2f}, n_P {1:.2f}, f_dead {2:.3f}".format(
               *dead_of_the_bed(upper_free())),
           f"with it psi {e['high'] * dead_of_the_bed()[2] / e['f_dead']:.3f}"
           f" and {e['low'] * dead_of_the_bed()[2] / e['f_dead']:.3f}",
           f"psi: sim {e['sim']:.4f} age {e['age']} -> {e['high']:.3f} "
           f"(equal flows), {e['low']:.3f} (equal purity)",
           f"data: air factor 11 -> {PURITY / (MAKER * YO):.3f}; pilot 0.39"]
    flux = d("feed_flow_molar") / d("bed_area")
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    for psi in (PSI, e["low"], PURITY / (MAKER * YO), LOW):
        out.append(f"psi {psi:.3f}: air {feed(CAP, PURITY, psi):.1f} Nm3/h for "
                   f"35; 345.2 of air gives {AIR_FLOW * psi * YO / PURITY:.1f}; "
                   f"0.60 m bed gives {product_of(DIA, g, psi):.1f}; D for "
                   f"35: {diameter(feed(CAP, PURITY, psi) * MOL_PER_NM3 / 3600, g):.3f}"
                   f", for 33.5: {diameter(feed(PEAK, PURITY, psi) * MOL_PER_NM3 / 3600, g):.3f}")
    out.append(f"flux chosen bed {flux:.2f}, simulator {g:.2f} mol/(s m2)")
    p = e["sim"]
    rows = []
    for i, k in enumerate(("sim", "f_pure", "f_dead", "age")):
        p = e["sim"] if i == 0 else p * e[k]
        rows.append([i, p])
    save("steps", ["i", "psi"], rows)
    return out


def lesson_d():
    s = swing()
    m = d("bed_zeolite_mass")
    z, qa, qb, Ta, Tb, ea, eb = bed_profile()
    save("profile", ["z", "after", "before", "Ta", "Tb", "eqa", "eqb"],
         zip(z, qa, qb, Ta, Tb, ea, eb))
    real, warm = (qa - qb).mean(), (ea - eb).mean()
    net, eq, purge = one_bed()
    return [f"one simulated bed, N2 mol/kg: feed - product {net:.3f}, "
            f"+ equalisation {eq:.3f}, - purge {purge:.3f}, sum "
            f"{net + eq - purge:.3f}; used {net / s['total']:.3f}",
            f"p_N {s['high'][0] / 1e5:.3f} and {s['low'][0] / 1e5:.3f} bar; "
            f"p_O {s['high'][1] / 1e5:.3f}, {s['low'][1] / 1e5:.3f}; p_Ar "
            f"{s['high'][2] / 1e5:.3f}, {s['low'][2] / 1e5:.3f}",
            f"b (1/bar) {[round(float(x) * 1e5, 4) for x in affinity()]}",
            f"q {s['q'][0]:.4f}, {s['q'][1]:.4f}, dq {s['dq']:.4f}, gas "
            f"{s['gas']:.4f}, total {s['total']:.4f} mol/kg",
            f"N2 held {s['held']:.4f} mol/s, {s['per_half']:.1f} mol per "
            "half cycle",
            f"mass if all is used {s['per_half'] / s['total']:.1f} kg; "
            f"chosen {m:.1f}; used {s['per_half'] / s['total'] / m:.3f}",
            f"simulated zeolite swing {real:.3f}; equilibrium at the "
            f"simulated temperatures {warm:.3f}; at 25 C {s['dq']:.3f}",
            f"T after adsorption {Ta.min():.0f}..{Ta.max():.0f}, after "
            f"purge {Tb.min():.0f}..{Tb.max():.0f} C"]


def affinity():
    from psa.physics import affinity as b
    return b(LILSX, 298.15)[:, 0]


def lesson_e():
    rows = cycle_table()
    save("time", ["t", "cycle", "psi", "g", "bsf", "e", "strokes"], rows)
    out = ["t_ad cycle psi  g_P  bed size  kWh/Nm3 cycles/year  1.5e6 lasts"]
    for r in rows:
        out.append(f"{r[0]:3d} {r[1]:4d} {r[2]:5.1f} {r[3]:.2f} {r[4]:6.1f}"
                   f" {r[5]:7.2f} {r[6]:10.0f} {1.5e6 / r[6]:6.2f} y")
    out.append("by hand BSF = 2 rho_b L / (g_P 3600/44.615): " + " ".join(
        f"{2 * RHO_B * HEIGHT / (r[3] * 3600 / MOL_PER_NM3):.2f}" for r in rows))
    a, b, c = rows[1], rows[3], rows[4]
    mean = d("demand_design_average")
    w = compression_work()
    real = b[2] / 100 / d("recovery_design")   # same flux, less product
    save_e = (a[5] - b[5]) * real
    out += [f"air work {w:.4f} kWh/Nm3; e at psi {b[2]}: "
            f"{PURITY * w / (b[2] / 100 * YO):.3f}, at 45: "
            f"{PURITY * w / (PSI * YO):.3f}",
            f"real / simulated {real:.2f}: bed size {real * b[4]:.1f}; "
            f"chosen bed {2 * d('bed_zeolite_mass') / CAP:.2f}",
            f"18 -> 33 s: zeolite +{CAP * (b[4] - a[4]) * real:.0f} kg per "
            f"train; {save_e:.3f} kWh/Nm3 = {save_e * mean * 8.76:.1f} MWh/y "
            f"less at {mean:.1f} Nm3/h",
            f"33 -> 45 s: zeolite +{CAP * (c[4] - b[4]) * real:.0f} kg"]
    return out


def less_air():
    """Air of the project cycle divided by that of the base cycle (coarse
    grid both; the base cycle with a feed valve that opens at once)."""
    base = cases()["design"]
    old = [x for x in cycle_table() if x[0] == 33][0]
    return base["product"] / base["recovery"] / (old[3] / (old[2] / 100))


def lesson_f():
    c = cases()
    base = c["design"]
    n = d("feed_flow_molar")
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    out = [f"g_F {g:.3f} mol/(s m2); n_F {n:.3f}; A {n / g:.4f} m2; D "
           f"{diameter(n, g):.4f} m",
           f"D 0.60: area {math.pi * DIA**2 / 4:.4f}, mass {zeolite(DIA, HEIGHT):.1f} "
           f"kg, both beds per Nm3/h {2 * zeolite(DIA, HEIGHT) / CAP:.2f}",
           "same product, f_dead of each bed in its recovery; lift by hand",
           "at the opening | largest in the simulator (press, eq)",
           "height  psi  flux  D      kg/bed  L/D  f_dead hand  press  eq"]
    rows = []
    for name in ("height 0.9 m", "design", "height 1.6 m", "height 2.0 m"):
        r = c[name]
        scale = r["feed"] / base["feed"]
        D = DIA
        for _ in range(30):                # f_dead depends on D
            psi = (PSI * r["recovery"] / base["recovery"]
                   * dead(D)["factor"] / dead(DIA)["factor"])
            need = feed(CAP, PURITY, psi) * MOL_PER_NM3 / 3600
            D = diameter(need, g * scale)
        # the valve grows with the height; opened small at 1.96 bar
        lift = lift_at_start(FEED_START * r["length"] / HEIGHT)
        out.append(f"{r['length']:.1f}   {100 * r['recovery']:.1f} "
                   f"{g * scale:6.2f} {D:.3f} {zeolite(D, r['length']):7.1f}"
                   f" {r['length'] / D:5.2f}  {dead(D)['factor']:.3f} "
                   f"{lift:.2f}  {r['loads']['pressurise']['ratio']:.2f}  "
                   f"{r['loads']['equalise']['ratio']:.2f}"
                   f"{'' if r['steady'] else ' *'}")
        rows.append([r["length"], D, lift])
    less = less_air()
    out.append(f"project cycle takes {less:.3f} of the air of the base "
               f"cycle: D {diameter(n, g * less):.3f} m")
    save("height", ["L", "D", "lift"], rows)
    return out


def lesson_g():
    rows = [s.split() for s in psa_table("base_pressures.txt")[1:]]
    p0 = float(rows[0][1]) * 1e5
    out = []
    for C, P in ((VALVE, p0), (FEED_START, p0), (VALVE, FEED_FULL_AT)):
        a, b, rho, mu = ergun_terms(P)
        w = (1 - EPS_B) * (RHO_P - rho) * 9.80665
        u, m = opening_velocity(C, P), lift_velocity(P)
        out.append(f"C {C:.1e} P {P / 1e5:.3f}: a {a:.0f} b {b:.0f} w "
                   f"{w:.0f} rho {rho:.2f}; u {u:.3f} u_mf {m:.3f} ratio "
                   f"{u / m:.3f}")
    out.append(f"mu {mu:.3e}; full size allowed above "
               f"{smallest_safe_pressure(VALVE) / 1e5:.2f} bar")
    for site in ("Herat", "Kabul"):        # the bed starts at less pressure
        P = cases()[site]["start"]
        out.append(f"{site}: start {P / 1e5:.2f} bar, first step by hand, "
                   "ratio "
                   f"{opening_velocity(FEED_START, P) / lift_velocity(P):.2f}")
    curve = []
    for P in np.linspace(1.1e5, P_FEED, 60):
        m = lift_velocity(P)
        curve.append([P / 1e5, m, .7 * m, opening_velocity(VALVE, P),
                      opening_velocity(FEED_START, P)])
    save("lift", ["P", "umf", "limit", "full", "small"], curve)
    feeding = d("cycle_half_time") / (d("cycle_half_time")
                                      - d("cycle_equalise_time"))
    n = d("feed_flow_molar") / d("bed_area") * feeding
    P = d("cycle_pressure_high") * 1e5
    a, b, rho, _ = ergun_terms(P)
    u = n * R * 298.15 / P
    out += [f"adsorption: flux {n:.2f}, u {u:.4f}, a {a:.0f}, b {b:.0f}, "
            f"dP {(a * u + b * u * u) * HEIGHT:.0f} Pa, u/u_mf "
            f"{u / lift_velocity(P):.2f}",
            f"steady flow 0.7 u_mf at P_H would allow D "
            f"{math.sqrt(4 * d('feed_flow_molar') * feeding * R * 298.15 / (math.pi * P * .7 * lift_velocity(P))):.3f} m"]
    share = math.sqrt(1 - ((FEED_FULL_AT / P_FEED - .5) / .5)**2)
    out.append(f"valve at {FEED_FULL_AT / 1e5:.1f} bar passes {share:.3f} of "
               "the choked flow; ratio then "
               f"{share * opening_velocity(VALVE, FEED_FULL_AT) / lift_velocity(FEED_FULL_AT):.3f}")
    # flow downwards: blowdown (choked) and the receiving bed
    P_L, P_eq = d("cycle_pressure_low") * 1e5, dead()["p_eq"] * 1e5
    for name, u, P1 in (("blowdown C_W R T", BASE.C_waste * R * 298.15, P_eq),
                        ("blowdown, chosen waste path",
                         BASE.C_waste * d("valve_waste_path_kv")
                         / d("valve_waste_kv_simulated") * R * 298.15, P_eq),
                        ("receiving bed C_eq P_H R T / P_L",
                         EQUALISE * P * R * 298.15 / P_L, P_L)):
        a, b, rho, _ = ergun_terms(P1)
        out.append(f"{name}: u {u:.3f}, rho {rho:.2f}, a {a:.0f}, b {b:.0f},"
                   f" dP over 1.2 m {(a * u + b * u * u) * HEIGHT:.0f} Pa; "
                   f"flow from 0 at the closed end {(a * u / 2 + b * u * u / 3) * HEIGHT:.0f} Pa")
    # equalisation: choked outflow C P gives u = C R T at every pressure
    for C in (6e-5, EQUALISE, 2e-5):
        u = C * R * 298.15
        out.append(f"equalisation C {C:.0e}: u {u:.3f}, u_mf at P_H "
                   f"{lift_velocity(P):.3f}, ratio "
                   f"{u / lift_velocity(P):.2f}")
    c = cases()
    for name in ("design", "one stage", "base equalising", "eq valve small",
                 "Herat", "Kabul"):
        r = c[name]
        s = r["loads"]
        out.append(f"{name:18} psi {100 * r['recovery']:.1f} product "
                   f"{r['product']:.3f} lift {s['pressurise']['ratio']:.2f} "
                   f"{s['adsorb']['ratio']:.2f} {s['equalise']['ratio']:.2f}"
                   f" down {s['equalise']['down']:.0f} Pa, blowdown "
                   f"{s['pressurise']['down']:.0f}"
                   f"{'' if r['steady'] else ' *'}")
    save("steps-lift", ["i", "one", "two", "base"], [
        [i] + [c[k]["loads"][s]["ratio"] for k in ("one stage", "design",
                                                   "base equalising")]
        for i, s in enumerate(("pressurise", "adsorb", "equalise"))])
    save("trace", ["t", "PA", "PB", "tank"],
         [[x[0]] + [v / 1e5 for v in x[1:]] for x in c["design"]["trace"]])
    return out


def lesson_h():
    c = cases()
    base = c["design"]
    out = ["change              product  air    (% against the design cycle, "
           "same beds)"]
    rows = []
    for name in ("feed 10 C", "feed 40 C", "Herat", "Kabul", "capacity 0.9",
                 "purity 0.90", "purity 0.945"):
        r = c[name]
        dp, df = (100 * (r[k] / base[k] - 1) for k in ("product", "feed"))
        dx = 100 * (r["recovery"] / base["recovery"] - 1)
        out.append(f"{name:18}{dp:+7.1f}{df:+7.1f}  psi {dx:+6.1f}"
                   f"  e {r['energy'] / base['energy'] - 1:+.3f}"
                   f"{'' if r['steady'] else ' *'}")
        rows.append([len(rows), dp])
    e = estimates()
    low = 100 * (e["low"] / PSI - 1)
    out.append(f"recovery {e['low']:.3f} instead of 0.45: {low:+.1f}")
    rows.append([len(rows), low])
    save("sensitivity", ["i", "change"], rows)
    need, u = PEAK, 6.5 / PEAK         # 6.5 Nm3/h: chapter 20, lesson i
    s_d = math.sqrt(math.log(1 + u * u))
    s_p = math.sqrt(math.log(1 + 0.1**2))
    s = math.hypot(s_d, s_p)
    out += [f"need {need}; s demand {s_d:.4f}, s recovery {s_p:.4f}, "
            f"together {s:.4f}"]
    for cap in (CAP, CAP * e["low"] / PSI, d("plant_capacity")):
        out.append(f"capacity {cap:.1f}: ln ratio {math.log(cap / need):.4f},"
                   f" chance {chance_enough(cap, need, s):.3f}")
    F = math.exp(1.645 * s)
    out.append(f"95 %: F {F:.3f}, capacity {F * need:.1f}, D "
               f"{DIA * math.sqrt(F * need / CAP):.3f}")
    return out


def lesson_i():
    L = d("vessel_shell_length")
    V = d("bed_area") * L + 2 * dead()["head"]
    bed = d("bed_area") * HEIGHT
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    cold = (cases()["feed 10 C"]["product"] / cases()["design"]["product"])
    own = g * d("bed_area") * 3600 / MOL_PER_NM3
    high, low = (product_of(DIA, g, x) for x in (PSI, LOW))
    return [f"0.60 m bed takes {own:.1f} Nm3/h of air; product "
            f"{high:.1f} (0.45), {low:.1f} (0.39)",
            f"flux of the project cycle, factor {less_air():.3f}: air "
            f"{own * less_air():.1f}, product {high * less_air():.1f} and "
            f"{low * less_air():.1f}",
            "recovery needed for 35 and 30: " + ", ".join(
                f"{PURITY * CAP / (YO * f):.3f} and {PURITY * BUSY / (YO * f):.3f} "
                f"with {f:.0f} of air" for f in (own, AIR_FLOW, own * less_air())),
            f"feed at 10 C, factor {cold:.3f}: {high * cold:.1f} and "
            f"{low * cold:.1f}",
            f"345.2 of air: psi 0.44 gives {AIR_FLOW * .44 * YO / PURITY:.1f}, psi "
            f"0.40 {AIR_FLOW / MAKER:.1f}",
            f"vessel {V:.4f} m3, zeolite {bed:.4f} m3 = {bed / V:.3f}",
            f"zeolite {d('bed_zeolite_mass'):.1f} kg, alumina "
            f"{d('bed_guard_mass'):.1f} kg",
            f"weight on the support {(d('bed_zeolite_mass') + d('bed_guard_mass')) * 9.80665 / d('bed_area') / 1000:.1f} kPa",
            f"ratio 14.7 of the pilot plant would ask "
            f"{d('rule_adsorbent_per_flow') * CAP / 2:.0f} kg per bed"]


def examples():
    out = ["Example 1: clinic, 12 Nm3/h, 93 %, psi 0.42, L 1.2, cycle 86"]
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    F = feed(12, .93, .42)
    n = F * MOL_PER_NM3 / 3600
    D = diameter(n, g)
    out.append(f"F {F:.2f} Nm3/h = {n:.4f} mol/s; A {n / g:.5f}; D {D:.4f};"
               f" chosen 0.36: mass {zeolite(.36, HEIGHT):.1f}, gives "
               f"{product_of(.36, g, .42):.2f}")
    out.append("Example 2: 0.80 m vessels at hand, psi 0.42")
    out.append(f"product {product_of(.8, g, .42):.1f}, air "
               f"{feed(product_of(.8, g, .42), .93, .42):.0f}, mass "
               f"{zeolite(.8, HEIGHT):.0f}; with 0.45 {product_of(.8, g, PSI):.1f}")
    out.append("Example 3: offer 50 Nm3/h with 300 Nm3/h of air, 2 x 120 kg")
    psi = .93 * 50 / (300 * YO)
    out.append(f"psi {psi:.3f}; bed size factor {240 / 50:.2f}; N2 "
               f"{(300 * YN - 50 * .0285) * MOL_PER_NM3 / 3600:.3f} mol/s; "
               f"longest half cycle at swing .923: "
               f"{120 * .923 / ((300 * YN - 50 * .0285) * MOL_PER_NM3 / 3600):.1f} s,"
               f" at 72 %: {.724 * 120 * .923 / ((300 * YN - 50 * .0285) * MOL_PER_NM3 / 3600):.1f} s")
    # exercises
    f, p, w = streams(20, .93, .0415, .40)
    out += ["Exercises",
            f"1 F {f.sum():.1f} W {w.sum():.1f} yW {w[1] / w.sum():.4f} "
            f"W_N {w[0]:.1f} W_Ar {w[2]:.2f}",
            f"2 psi of 8 Nm3/h from 30 of air: {.93 * 8 / (30 * YO):.2f}; "
            f"smallest air {.93 * 8 / YO:.1f}",
            f"3 product with psi .40, D .60: {product_of(DIA, g, .40):.1f}; "
            f"D for 35: {DIA * math.sqrt(CAP / product_of(DIA, g, .40)):.3f}",
            f"4 slope at the design {slope(YO, PURITY, d('balance_waste_o2_fraction')):.2f}",
            f"5 u at 1.2 bar, 3.4e-5: {opening_velocity(FEED_START, 1.2e5):.3f}"
            f", u_mf {lift_velocity(1.2e5):.3f}, ratio "
            f"{opening_velocity(FEED_START, 1.2e5) / lift_velocity(1.2e5):.2f}; "
            f"C {.7 * lift_velocity(1.2e5) * 1.2e5 / (P_FEED * R * 298.15):.2e}",
            f"6 x_top all lost {dead_factor(dead()['n_low'], dead()['n_top'], dead()['n_f'], dead()['n_p'], 1):.3f}, "
            f"empty upper space: n {dead()['n_top'] / .4:.2f} f "
            f"{dead_factor(dead()['n_low'], dead()['n_top'] / .4, dead()['n_f'], dead()['n_p']):.3f}",
            f"7 L 1.6, full valve {VALVE * 1.6 / HEIGHT:.2e}: allowed above "
            f"{smallest_safe_pressure(VALVE * 1.6 / HEIGHT) / 1e5:.2f} bar; "
            f"first step {FEED_START * 1.6 / HEIGHT:.2e}: above "
            f"{smallest_safe_pressure(FEED_START * 1.6 / HEIGHT) / 1e5:.2f}",
            f"8 t_half for 214.2 kg at 60 %: "
            f"{.6 * d('bed_zeolite_mass') * swing()['total'] / swing()['held']:.1f} s",
            f"9 psi of 29 from 350: {.93 * 29 / (350 * YO):.3f}; 32 from "
            f"345 {.93 * 32 / (345 * YO):.3f}; 32 from 310 "
            f"{.93 * 32 / (310 * YO):.3f}",
            f"10 psi needed for 35 and 30: "
            f"{PSI * CAP / product_of(DIA, g, PSI):.3f}, "
            f"{PSI * BUSY / product_of(DIA, g, PSI):.3f}; bed 0.65: "
            f"{product_of(.65, g, LOW):.1f}..{product_of(.65, g, PSI):.1f}, "
            f"mass {zeolite(.65, HEIGHT):.0f}; bed 0.50: "
            f"{product_of(.5, g, PSI):.1f} and "
            f"{product_of(.5, g, read('psa', 'recovery')):.1f}"]
    return out


def main():
    for f in (lesson_a, lesson_b, lesson_c, lesson_d, lesson_e, lesson_f,
              lesson_g, lesson_h, lesson_i, examples):
        print("==", f.__name__)
        lines = f()
        # long lines are wrapped so that they fit the printed page
        out = []
        for s in lines:
            while len(s) > 78:
                cut = s.rfind(" ", 0, 78)
                out.append(s[:cut])
                s = "    " + s[cut + 1:]
            out.append(s)
        write_output(__file__, f.__name__, out)
    e = estimates()
    rec = dict(tag="computed", source="companion/ch22/sizing22.py",
               retrieved="2026-12-25")
    publish("ch22", {
        "recovery_estimate_equal_purity": dict(
            value=round(e["low"], 3), unit="", note="psi_sim f_model f_dead "
            "f_age with f_model taken at EQUAL purity 92.6 % (Sun et al. "
            "2023, Fig. 2b); the design value 0.45 uses equal flows", **rec),
        "recovery_factor_equal_purity": dict(
            value=round(e["f_pure"], 3), unit="", note="measured / simulated "
            "recovery at equal purity, small plant of Sun et al. 2023",
            **rec),
        "train_capacity_low_recovery": dict(
            value=round(product_of(DIA, read("psa", "product_flow")
                                   * read("psa", "specific_feed"), e["low"]),
                        1), unit="Nm3/h", note="product of one train with "
            "0.60 m beds if the recovery is recovery_estimate_equal_purity",
            **rec)})


if __name__ == "__main__":
    main()
