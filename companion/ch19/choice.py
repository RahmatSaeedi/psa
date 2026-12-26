"""Chapter 19: which zeolite, which bead, how long it lasts, what to check.

    python companion/ch19/choice.py            # seconds; reads expected/runs.json

The runs of the simulator are made by runs.py. Everything here is arithmetic on
their results: tables, the break-even price ratio, the life of the bed, the
numbers of the incoming inspection.
"""
from __future__ import annotations

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from dataclasses import replace  # noqa: E402

from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

from ch19.bead import D_P, EPS, MU_AIR, RHO_P, ergun, fold  # noqa: E402
from psa import physics as ph  # noqa: E402
from psa.parameters import LILSX  # noqa: E402

RATE, YEARS = 0.08, 10
PRICE_KWH = 0.10                                  # USD, as in chapter 35
PRICE_HERAT = (constant("electricity_price_afn")
               * constant("diesel_price_usd") / constant("diesel_price_afn"))
PRICE_NA = 5.0                                    # USD/kg, assumed
OFFER = 3.70                                      # LiX over NaX, US 6,468,328
VOLUME = read("design", "demand_base_average") * 8760  # Nm3, first year
GROWTH = read("design", "demand_growth_rate")          # of the volume, 1/yr
PLAN_KWH = read("design", "cost_electricity_grid")     # chapter 43
PLAN_LIFE = read("design", "cost_zeolite_life")
PLAN_PRICE = read("design", "cost_zeolite_price")
MASS_LI = read("design", "plant_zeolite_mass")    # kg


def runs():
    with open(os.path.join(HERE, "expected", "runs.json")) as fh:
        return json.load(fh)


# [start: price]
def annuity(Y=YEARS, i=RATE, g=0.0):
    """Present value of payments at the end of years 1 to Y; the first is
    1 and each next one is (1 + g) times larger."""
    return (1 - ((1 + g) / (1 + i))**Y) / (i - g)


def charges(n):
    """Present value of the fillings in YEARS years over the price of one,
    if every filling serves n years."""
    return annuity() / annuity(n)


def break_even(mass_ratio, saving, kwh=PRICE_KWH, c_na=PRICE_NA,
               volume=VOLUME, mass=MASS_LI, n_li=YEARS, n_na=YEARS,
               g=GROWTH):
    """Highest price ratio, lithium over sodium, at equal life cost."""
    power = annuity(g=g) * volume * saving * kwh
    return (mass_ratio * charges(n_na) + power / (c_na * mass)
            ) / charges(n_li)
# [end: price]


def best(R, name):
    """Of the runs of one zeolite with t_ad = 33 s, the one with the least
    energy."""
    return min((v["energy"], k) for k, v in R.items()
               if k.startswith(name + " ") and k.endswith(" t 33"))[1]


def air_energy():
    """kWh per Nm3 of air, 1.013 to 6.5 bar, one isentropic stage."""
    k, r = 0.4 / 1.4, constant("gas_constant")
    work = (r * 298.15 / k * ((6.5e5 / 101325)**k - 1)
            / constant("psa_compressor_efficiency"))       # J/mol
    return work * 101325 / (r * 273.15) / 3.6e6


def table(R, keys, first):
    rows = [f"{first:18s} O2 %  recov %  product  kg/(Nm3/h)  kWh/Nm3"]
    for k, label in keys:
        v = R[k]
        rows.append(f"{label:18s}{100 * v['purity']:5.1f}"
                    f"{100 * v['recovery']:8.1f}{v['product']:10.3f}"
                    f"{v['bed']:11.2f}{v['energy']:10.3f}"
                    + ("" if v["steady"] else f"  * {v['drift']:.3f} K"))
    return rows


def lesson_price(R):
    li, na = best(R, "li"), best(R, "na")
    keys = [(k, k) for k in R if k.split()[0] in ("li", "na", "li5", "na2")]
    rows = table(R, sorted(keys), "run")
    rows.append("* not yet steady: change of temperature in one half cycle")
    a, b = R[li], R[na]
    mr, de = b["bed"] / a["bed"], b["energy"] - a["energy"]
    rows += [f"best: {li} / {na}",
             f"  mass ratio {mr:.3f}, energy + {de:.3f}"
             f" kWh/Nm3 ({100 * de / a['energy']:.0f} %)",
             f"volume {VOLUME:.0f} Nm3/yr; mass Li {MASS_LI:.0f} kg, Na"
             f" {mr * MASS_LI:.0f} kg; annuity {annuity():.3f}, with growth"
             f" {annuity(g=GROWTH):.3f}",
             f"air {air_energy():.4f} kWh/Nm3; energy by hand: "
             + ", ".join(f"{0.93 * air_energy() / v['recovery'] / constant('air_oxygen'):.3f}"
                         for v in (a, b)),
             f"electricity saved {VOLUME * de:.0f} kWh in year 1 ="
             f" {VOLUME * de * PRICE_KWH:.0f} USD, present value"
             f" {annuity(g=GROWTH) * VOLUME * de * PRICE_KWH:.0f} USD",
             f"filling Na {PRICE_NA * mr * MASS_LI:.0f} USD, Li at 3.70:"
             f" {OFFER * PRICE_NA * MASS_LI:.0f} USD",
             f"break-even ratio {break_even(mr, de):.2f}; without the"
             f" electricity {mr:.2f}",
             f"demand of the first year, no growth:"
             f" {break_even(mr, de, g=0.0):.2f}",
             f"Herat price {PRICE_HERAT:.3f} USD/kWh:"
             f" {break_even(mr, de, PRICE_HERAT):.1f}"]
    for c in (2.5, 5.0, 10.0):
        for f in (0.5, 1.0):
            rows.append(f"  sodium {c:4.1f} USD/kg, energy gap x {f}: "
                        f"{break_even(mr, f * de, c_na=c):.2f}")
    rows.append("electricity price at which 3.70 breaks even: "
                f"{(OFFER - mr) / (break_even(mr, de) - mr) * PRICE_KWH:.4f}"
                " USD/kWh; part of the volume at which it does:"
                f" {(OFFER - mr) / (break_even(mr, de) - mr):.2f}")
    for p in (PRICE_KWH, PRICE_HERAT):
        n = brentq(lambda n: break_even(mr, de, p, n_li=n) - OFFER, 0.5, 10)
        rows.append(f"life at which 3.70 breaks even at {p:.3f} USD/kWh:"
                    f" {n:.2f} yr")
    rows += [f"Herat price, 3 yr: {break_even(mr, de, PRICE_HERAT, n_li=3):.2f}",
             f"plan of chapter 43, {PLAN_KWH:.4f} USD/kWh, {PLAN_LIFE} yr:"
             f" {break_even(mr, de, PLAN_KWH, n_li=PLAN_LIFE):.2f}; its price"
             f" over sodium {PLAN_PRICE / PRICE_NA:.1f}"]
    c = R["na purge 1.0 t 45"]
    rows.append(f"sodium with t 45: mass {c['bed'] / a['bed']:.3f}, energy +"
                f" {c['energy'] - a['energy']:.3f}, break-even"
                f" {break_even(c['bed'] / a['bed'], c['energy'] - a['energy']):.2f}")
    for n in (1, 2, 3, 4, 5, 10):
        rows.append(f"lithium replaced every {n} yr: S {charges(n):.3f},"
                    f" break-even {break_even(mr, de, n_li=n):.2f}")
    m5, m2 = best(R, "li5"), best(R, "na2")
    a5, b2 = R[m5], R[m2]
    r5, d5 = b2["bed"] / a5["bed"], b2["energy"] - a5["energy"]
    rows += [f"selectivities of mixtures, {m5} / {m2}:",
             f"  mass {r5:.3f}, energy + {d5:.3f},"
             f"  break-even {break_even(r5, d5):.2f}"]
    write_output(__file__, "b_price", fold(rows))
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, "ch19-price.csv"), "w",
              newline="\n") as fh:
        fh.write("p,five,three\n")
        for k in range(0, 41):
            p = k / 200
            fh.write(f"{p},{break_even(mr, de, p):.4f},"
                     f"{break_even(mr, de, p, n_li=3):.4f}\n")
    return mr, de


def rate(d, p_N, p_O, T, u):
    """k (1/s) of nitrogen in the rate law of the simulator, whose storage
    ratio here is that of the isotherm at this state."""
    s = LILSX
    P = (p_N + p_O) * 101325
    rho = P * 0.029 / (constant("gas_constant") * T)
    q = ph.equilibrium(s, np.array([[p_N], [p_O], [0.0]]) * 101325,
                       np.array([T]))[0, 0]
    c = p_N * 101325 / (constant("gas_constant") * T)
    return float(ph.transfer(replace(s, d_p=d), EPS, u, P, T, rho)
                 / (s.pellet_density * q / c))


def lift(d, u, P=6e5):
    """Ergun gradient of the upward gas over the weight of the grains."""
    rho = P * 0.02896 / (constant("gas_constant") * 298.15)
    weight = (1 - EPS) * RHO_P * constant("standard_gravity")
    return ergun(u, d, EPS, rho, MU_AIR) / weight


def lift_speed(d):
    """Superficial velocity at which the gas carries the grains."""
    return brentq(lambda u: lift(d, u) - 1, 1e-4, 10)


def viscous_speed(d):
    """The same without the inertia term: good for very small beads only."""
    weight = (1 - EPS) * RHO_P * constant("standard_gravity")
    return weight * EPS**3 * d * d / (150 * MU_AIR * (1 - EPS)**2)


def lesson_size(R):
    pts = sorted([(float(k.split()[1]), R[k]) for k in R
                  if k.startswith("size") and k.endswith(" t 33")]
                 + [(1.6, R["li purge 1.0 t 33"])], key=lambda x: x[0])
    rows = table({str(d): v for d, v in pts},
                 [(str(d), f"{d} mm") for d, v in pts], "bead")
    # loss of product = c d2, fitted to the three large beads
    big = [(d * d, v["product"]) for d, v in pts if d > 1.2]
    n = len(big)
    mx, my = sum(x for x, _ in big) / n, sum(y for _, y in big) / n
    c = (sum((x - mx) * (y - my) for x, y in big)
         / sum((x - mx)**2 for x, _ in big))
    P0 = my - c * mx
    rows.append(f"line through the beads over 1.2 mm: product ="
                f" {P0:.3f} (1 - {-c / P0:.4f} d2)")
    for d, v in pts:
        rows.append(f"{d} mm: line {P0 + c * d * d:.3f}, run"
                    f" {v['product']:.3f}; bed lifts at"
                    f" {lift_speed(d / 1000):.3f} m/s, 6 bar")
    for h in (0.0002, 0.0006, 0.001, 0.0016, 0.003):
        rows.append(f"{1000 * h:.1f} mm: first term of Ergun alone"
                    f" {viscous_speed(h):.3f} m/s ="
                    f" {viscous_speed(h) / lift_speed(h):.2f} x the full one;"
                    f" exponent of d"
                    f" {math.log(lift_speed(1.01 * h) / lift_speed(h)) / math.log(1.01):.2f}")
    ks = [rate(0.0016, 5.0, 1.34, 303, 0.2), rate(0.0016, 0.8, 0.2, 289, 0.3)]
    loss = -c / P0 * 2.56
    rows.append("k of N2, 1.6 mm, end of adsorption and of regeneration:"
                + "".join(f" {k:.2f}" for k in ks) + " 1/s; chi ="
                + "".join(f" {loss * k * 33:.1f}" for k in ks))
    for t in (18, 33):
        x, y = (R[f"size {d} t {t}" if (d, t) != (1.6, 33)
                  else "li purge 1.0 t 33"]["product"] for d in (1.6, 2.2))
        rows.append(f"c from 1.6 and 2.2 mm at {t} s:"
                    f" {(1 - y / x) / (4.84 - 2.56 * y / x):.4f}")
    write_output(__file__, "c_size", fold(rows))
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, "ch19-size.csv"), "w", newline="\n") as fh:
        fh.write("d,mass,energy\n")
        ref = R["li purge 1.0 t 33"]
        for d, v in pts:
            fh.write(f"{d},{v['bed'] / ref['bed']:.4f},"
                     f"{v['energy'] / ref['energy']:.4f}\n")
    with open(os.path.join(folder, "ch19-lift.csv"), "w", newline="\n") as fh:
        fh.write("d,speed\n")
        for k in range(10, 61):
            fh.write(f"{k / 20},{lift_speed(k / 20000) / lift_speed(D_P):.4f}\n")


def life(margin, slope, rate):
    """Years until the product flow falls to the flow needed."""
    return (1 - 1 / margin) / (slope * rate)


def lesson_age(R):
    base = R["li purge 1.0 t 33"]
    keys = [("li purge 1.0 t 33", "new")]
    keys += [(f"even {x}", f"even {x}") for x in (0.9, 0.8, 0.7)]
    keys += [(f"layer {x}", f"layer {x}") for x in (0.9, 0.8, 0.7)]
    rows = table(R, keys, "bed")
    folder = os.path.join(ROOT, "diagrams", "data")
    with open(os.path.join(folder, "ch19-age.csv"), "w", newline="\n") as fh:
        fh.write("x,even,layer\n100,100,100\n")
        for x in (0.9, 0.8, 0.7):
            e, la = R[f"even {x}"], R[f"layer {x}"]
            fh.write(f"{100 * x:.0f},{100 * e['product'] / base['product']:.2f},"
                     f"{100 * la['product'] / base['product']:.2f}\n")
            rows.append(f"{x}: even {e['product'] / base['product']:.3f},"
                        f" layer {la['product'] / base['product']:.3f};"
                        f" slopes"
                        f" {(1 - e['product'] / base['product']) / (1 - x):.2f}"
                        f" {(1 - la['product'] / base['product']) / (1 - x):.2f}")
    rows.append("product flow held at 1.75 mol/(s m2):")
    rows += table(R, [(f"fixed {x}", f"capacity {x}")
                      for x in (1.0, 0.9, 0.8, 0.7)], "bed")
    iso = R["iso new"]["product"]
    rows.append("without heat: even 0.8 "
                f"{R['iso even 0.8']['product'] / iso:.3f}, layer 0.8"
                f" {R['iso layer 0.8']['product'] / iso:.3f}")
    s, s2 = ((1 - R[k]["product"] / base["product"]) / 0.1
             for k in ("even 0.9", "layer 0.9"))
    for M in (1 / 0.98, 1 / 0.95 / 0.98, 1 / 0.91, 1.2, 1.25):
        rows.append(f"margin {M:.3f}, years at 1, 2, 5 %: even"
                    + "".join(f" {life(M, s, r):.1f}"
                              for r in (0.01, 0.02, 0.05)) + ", layer"
                    + "".join(f" {life(M, s2, r):.1f}"
                              for r in (0.01, 0.02, 0.05)))
    write_output(__file__, "h_age", fold(rows))
    return s


def useful_mass(gross, water):
    """Dry mass, and the dry mass of equal nitrogen capacity (chapter 13:
    q/q_dry = 0.98 - 0.12 x, x in per cent, up to about 7.5)."""
    dry = gross * (1 - water)
    return dry, dry * (0.98 - 12 * water)


def lesson_check():
    rows = ["water %  dry kg of 1000  capacity as dry kg"]
    for w in (0.005, 0.01, 0.015, 0.02, 0.03):
        d, u = useful_mass(1000, w)
        rows.append(f"{100 * w:5.1f} {d:12.0f} {u:16.0f}")
    drums = math.ceil(MASS_LI / 135)
    rows += [f"plant {MASS_LI:.0f} kg = {drums} drums of 135 kg",
             "one bad drum in 7, chance to see it: " + " ".join(
                 f"{k}:{k / drums:.2f}" for k in (1, 2, 3, 7)),
             f"1 % water in a drum: {1.35:.2f} kg on the scale"]
    for t, n in ((2.064, 25), (1.984, 100)):
        for sc in (0.363, 0.194):
            rows.append(f"mean of {n} beads, scatter {sc}: +-"
                        f" {100 * t * sc / math.sqrt(n):.1f} % (t {t})")
    # two sieves of the capacity test
    rows.append("capacity test: u of one result 2 %, difference of two:"
                f" {2 * math.sqrt(2) * 2:.1f} % at 2u")
    write_output(__file__, "i_check", fold(rows))


def main():
    R = runs()
    mr, de = lesson_price(R)
    lesson_size(R)
    s = lesson_age(R)
    lesson_check()
    rec = dict(tag="computed", source="companion/ch19/choice.py",
               retrieved="2026-12-25")
    publish("ch19", {
        "sodium_mass_ratio": dict(
            value=float(f"{mr:.4g}"), unit="", note="zeolite mass NaX over"
            " LiLSX for the same product, simulator, best purge of each",
            **rec),
        "sodium_energy_penalty": dict(
            value=float(f"{de:.4g}"), unit="kWh/Nm3", note="extra energy of"
            " NaX, simulator, 6 bar, sea level", **rec),
        "break_even_price_ratio": dict(
            value=float(f"{break_even(mr, de):.4g}"), unit="", note="LiLSX"
            " over NaX, price per kg, equal life cost in ten years, teaching"
            " prices", **rec),
        "ageing_slope": dict(
            value=float(f"{s:.4g}"), unit="", note="loss of product flow at"
            " 93 % per loss of capacity over the whole bed, first 10 %",
            **rec)})


if __name__ == "__main__":
    main()
