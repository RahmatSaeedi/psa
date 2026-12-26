"""Chapter 35: bids on equal terms, sampling, reviews, change and monitoring.

    python companion/ch35/buying.py

The compressors, prices and test data are an example invented for this chapter, not
values of the running project.
"""
from __future__ import annotations

import csv
import math
import os
import random
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, write_output  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
P_REF, T_REF = 1.01325, 273.15                      # bar, K (0 C, dry)
GAMMA = 1.4                                         # air
SITE_P, SITE_T, SITE_RH, PSAT40 = 0.90, 313.15, 0.20, 0.0738    # bar, K, -, bar
NEED = 480.0                                        # dry feed air, Nm3/h
P_OUT = 7.0                                         # discharge, bar gauge
HOURS, YEARS, RATE, PRICE = 8000.0, 10, 0.08, 0.10  # h/yr, yr, 1/yr, dollar/kWh
SEED = 1                                            # invented monthly readings, lesson i
IDLE = 0.28                                         # unloaded power / loaded power


# [start: flow]
def reference_factor(p, t, vapour=0.0):
    """Nm3 of dry gas carried by one m3 of moist gas at p (bar), t (K)."""
    return (p - vapour) / P_REF * T_REF / t
# [end: flow]


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in
                                  (textwrap.wrap(s, 76, subsequent_indent="   ") if len(s) > 76 else [s])])


def isentropic(ratio):
    """The bracket r^((g-1)/g) - 1 of the ideal compression work."""
    return ratio ** ((GAMMA - 1) / GAMMA) - 1


def input_power(shaft, motor_efficiency, fan):
    return shaft / motor_efficiency + fan


def correct(power, p1, p2, p1_new, p2_new):
    """Power of the same machine (same inlet volume flow, same efficiency) at other
    absolute pressures."""
    return power * p1_new * isentropic(p2_new / p1_new) / (p1 * isentropic(p2 / p1))


# [start: cost]
def mean_power(loaded, delivered, need, idle=IDLE):
    """Mean power of a load/unload compressor that must deliver `need`."""
    on = need / delivered
    return loaded * (on + (1 - on) * idle)


def annuity(rate, years):
    """Present value of 1 paid at the end of each year."""
    return years if rate == 0 else (1 - (1 + rate) ** -years) / rate


def present_cost(price, upkeep, power, kwh_price, rate=RATE, years=YEARS):
    return price + annuity(rate, years) * (upkeep + power * HOURS * kwh_price)
# [end: cost]


def accept_binomial(n, share, c=0):
    return sum(math.comb(n, k) * share ** k * (1 - share) ** (n - k) for k in range(c + 1))


# [start: sampling]
def accept_lot(lot, bad, n, c=0):
    """Probability that a random sample of n from the lot holds at most c bad items."""
    return sum(math.comb(bad, k) * math.comb(lot - bad, n - k)
               for k in range(c + 1)) / math.comb(lot, n)
# [end: sampling]


def smallest_sample(lot, bad, beta):
    return next(n for n in range(1, lot + 1) if accept_lot(lot, bad, n) <= beta)


def escape(detect):
    out = 1.0
    for d in detect:
        out *= 1 - d
    return out


# [start: reach]
def reach(edges, start):
    """Everything a change of `start` can affect: follow the arrows until nothing new."""
    seen, new = set(), {start}
    while new:
        new = {b for a, b in edges if a in new} - seen
        seen |= new
    return seen
# [end: reach]


def phi(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))


def signal_probability(shift, limit=3.0):
    """Probability that one point falls outside +-limit standard deviations."""
    return phi(-limit - shift) + 1 - phi(limit - shift)


def student_tail(x, df, steps=20000):
    """P(|T| > x) for Student's t with df degrees of freedom, by the midpoint rule."""
    c = math.gamma((df + 1) / 2) / math.sqrt(df * math.pi) / math.gamma(df / 2)
    h = x / steps
    return 1 - 2 * h * c * sum((1 + ((j + .5) * h) ** 2 / df) ** (-(df + 1) / 2) for j in range(steps))


def false_alarm_estimated(n, limit=3.0):
    """False-alarm probability per reading when mean and s come from n readings."""
    return student_tail(limit / math.sqrt(1 + 1 / n), n - 1)


def draw_baselines(n, months, count=60000, limit=3.0, seed=11):
    """The same by drawing: (mean probability per reading, probability of any false alarm
    in `months` readings), over `count` baselines of n healthy readings."""
    rnd = random.Random(seed)
    one = some = 0.0
    for _ in range(count):
        x = [rnd.gauss(0, 1) for _ in range(n)]
        m = sum(x) / n
        s = math.sqrt(sum((v - m) ** 2 for v in x) / (n - 1))
        p = phi(m - limit * s) + 1 - phi(m + limit * s)
        one += p
        some += 1 - (1 - p) ** months
    return one / count, some / count


def energy_factor(p1, p2, t1, vapour=0.0):
    """Specific energy of a fixed-displacement compressor, up to a constant factor:
    power (p1 V1 chi) over dry reference flow (V1 (p1 - vapour)/T1)."""
    return p1 * isentropic(p2 / p1) / reference_factor(p1, t1, vapour)


def line_swing(omega, product, step, volume, t):
    """Pressure swing (bar) of a product tank (m3) that stores the fraction omega of the
    product flow (Nm3/h) during one step (s)."""
    return omega * P_REF * t / T_REF * product * step / 3600 / volume


def alarm_time(dead, t90, drop, to_alarm):
    """Dead time plus first-order sensor (t90) after a step `drop`; alarm after `to_alarm`."""
    return dead + t90 / math.log(10) * math.log(drop / (drop - to_alarm))


# The network of lesson g: "first affects second".
EDGES = [("adsorption time", "front position"), ("front position", "purity"),
         ("adsorption time", "recovery"), ("recovery", "product flow"),
         ("adsorption time", "cycles per year"), ("cycles per year", "vessel life"),
         ("cycles per year", "valve service"), ("adsorption time", "line pressure swing"),
         ("purity", "purity test"), ("product flow", "capacity test"),
         ("vessel life", "fatigue calculation"), ("valve service", "service plan"),
         ("line pressure swing", "pressure test"), ("analyser", "alarm delay"),
         ("alarm delay", "alarm test")]

# name: price (k$), upkeep (k$/yr), guaranteed inlet flow (m3/min), loaded input power at site (kW)
FIRST = {"A": ("10.4 m3/min of inlet air, ISO 1217 tolerance -5 %", 10.4 * 60, 38.0),
         "B": ("560 Nm3/h with inlet air at 1.01325 bar, 20 C, dry", 560 / reference_factor(P_REF, 293.15), 42.0),
         "C": ("10.8 m3/min of inlet air, guaranteed minimum", 10.8 * 60, 58.0)}


def final_bids():
    """Second round: same guaranteed duty, power brought to one basis (package input, site)."""
    p2 = SITE_P + P_OUT
    a = input_power(correct(74.0, 1.0, 8.0, SITE_P, p2), 0.93, 2.2)     # stated: shaft power
    b = correct(66.0, 1.0, 7.0, SITE_P, p2)                             # stated: package input
    c = correct(68.0, 1.0, 8.0, SITE_P, p2)
    return {"A": (44.0, 2.6, 11.0, a), "B": (49.0, 2.8, 10.9, b), "C": (58.0, 3.0, 10.8, c)}


def main():
    vap = SITE_RH * PSAT40
    k = reference_factor(SITE_P, SITE_T, vap)
    f9 = reference_factor(1.0, 293.15)
    out = [f"site: vapour {vap:.5f} bar; 1 m3 inlet air = {k:.4f} Nm3 dry",
           f"pressure factor {(SITE_P - vap) / P_REF:.4f}, temperature factor {T_REF / SITE_T:.4f}",
           f"need {NEED:.0f} Nm3/h = {NEED / k:.1f} m3/h = {NEED / k / 60:.2f} m3/min at the inlet",
           f"1 m3 at 1 bar, 20 C, dry = {f9:.4f} Nm3; dry site air at 1.0 bar, 20 C would need {NEED / f9 / 60:.2f} m3/min"]
    for n, (text, vol, _) in FIRST.items():
        out.append(f"{n}: {vol:.1f} m3/h, {vol / 60:.2f} m3/min -> {vol * k:.1f} Nm3/h at site ({100 * (vol * k / NEED - 1):+.1f} %)")
    lowest = 0.95 * 10.4 * 60 * k
    out.append(f"A at the -5 % limit: {0.95 * 10.4:.2f} m3/min -> {lowest:.1f} Nm3/h ({100 * (lowest / NEED - 1):+.1f} %)")
    kab = reference_factor(0.80, 313.15, vap)
    out.append(f"inlet at 0.80 bar, same T and vapour: factor {kab:.4f}, need {NEED / kab / 60:.2f} m3/min")
    save("a_flow", out)
    with open(os.path.join(DATA, "ch35-flow.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["bid", "stated", "site", "low"])
        w.writerows([[1, 624.0, round(624 * k, 1), round(lowest, 1)],
                     [2, 560.0, round(FIRST["B"][1] * k, 1), round(FIRST["B"][1] * k, 1)],
                     [3, 648.0, round(648 * k, 1), round(648 * k, 1)]])

    p2 = SITE_P + P_OUT
    r = [("site 0.9 -> 7.9", p2 / SITE_P), ("sheet 1 -> 8", 8.0), ("sheet 1 -> 7", 7.0)]
    out = [f"{t} bar(abs): ratio {x:.4f}, bracket {isentropic(x):.4f}" for t, x in r]
    out += [f"factor 1->8 to site {correct(1, 1, 8, SITE_P, p2):.4f}; 1->7 to site {correct(1, 1, 7, SITE_P, p2):.4f}",
            f"A shaft at site: {correct(74, 1, 8, SITE_P, p2):.2f} kW"]
    bids = final_bids()
    a10 = annuity(RATE, YEARS)
    mean, cost = {}, {}
    for n, (price, upkeep, v, w) in bids.items():
        d = v * 60 * k
        mean[n] = mean_power(w, d, NEED)
        out.append(f"{n}: {v} m3/min = {d:.1f} Nm3/h; loaded {w:.2f} kW; on {NEED / d:.4f}; mean {mean[n]:.2f} kW; "
                   f"e {mean[n] / NEED * 1000:.1f} Wh/Nm3")
    save("b_power", out)

    value = HOURS * PRICE * a10
    out = [f"annuity 8 %, 10 yr {a10:.4f}; 0 % {annuity(0, 10):.1f}; 15 % {annuity(.15, 10):.4f}; 1.08^-10 = {1.08 ** -10:.5f}",
           f"value of one kW: {value:.0f} dollar"]
    for n, (price, upkeep, v, w) in bids.items():
        cost[n] = present_cost(price * 1e3, upkeep * 1e3, mean[n], PRICE)
        out.append(f"{n}: price {price:.0f}, upkeep {upkeep * a10:.1f}, energy {mean[n] * value / 1e3:.1f}, "
                   f"total {cost[n] / 1e3:.1f} thousand dollar; energy share {100 * mean[n] * value / cost[n]:.0f} %")
    out.append(f"A - C {(cost['A'] - cost['C']) / 1e3:.1f}, B - C {(cost['B'] - cost['C']) / 1e3:.1f}")

    def even(x, y):
        """Electricity price at which x and y cost the same."""
        dx = (bids[y][0] - bids[x][0]) * 1e3 + a10 * (bids[y][1] - bids[x][1]) * 1e3
        return dx / (a10 * HOURS * (mean[x] - mean[y]))
    out += [f"even price {x}{y}: {even(x, y):.4f} dollar/kWh" for x, y in ("AC", "BC", "AB")]
    for q in (0.01, 0.02, 0.05, 0.20):
        out.append(f"at {q:.2f}: " + ", ".join(
            f"{n} {present_cost(b[0] * 1e3, b[1] * 1e3, mean[n], q) / 1e3:.1f}" for n, b in bids.items()))
    six = {n: 0.06 * mean[n] * value / 1e3 for n in bids}
    out.append(f"6 % of the energy cost of C: {six['C']:.1f} thousand dollar; "
               f"C at +6 % power: {cost['C'] / 1e3 + six['C']:.1f}")
    out.append(f"gap B - C as share of C's energy cost: {100 * (cost['B'] - cost['C']) / (mean['C'] * value):.1f} %")
    d_eta = mean["C"] * (0.954 / 0.930 - 1)
    out.append(f"motor 95.4 -> 93.0 %: +{d_eta:.2f} kW, worth {d_eta * value:.0f} dollar")
    save("c_cost", out)
    with open(os.path.join(DATA, "ch35-cost.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["c", "A", "B", "C", "AC", "BC"])
        for i in range(0, 13):
            q = i / 100
            row = [present_cost(b[0] * 1e3, b[1] * 1e3, mean[n], q) / 1e3 for n, b in bids.items()]
            w.writerow([q] + [round(x, 2) for x in row + [row[0] - row[2], row[1] - row[2]]])

    links = [0.3, 0.5, 1.5, 0.5]
    u = math.sqrt(sum(x * x for x in links))
    half = lambda i: math.sqrt(sum((x / 2 if j == i else x) ** 2 for j, x in enumerate(links)))    # noqa: E731
    save("d_chain", [
        f"links {links}: squares {[round(x * x, 2) for x in links]}, sum {sum(x * x for x in links):.2f}, u {u:.3f} %, 2u {2 * u:.2f} %",
        f"plain sum {sum(links):.1f} %",
        f"one-sided 5 %: 1.645 u {1.645 * u:.2f} %; left of the margin {100 * (10.8 / (NEED / k / 60) - 1) - 1.645 * u:.2f} %; "
        f"with the 0.7 % meter 1.645 u {1.645 * math.sqrt(1.08):.2f} %, left {100 * (10.8 / (NEED / k / 60) - 1) - 1.645 * math.sqrt(1.08):.2f} %",
        "normal distribution: " + ", ".join(f"Phi({x}) = {phi(x):.5f}" for x in (1, 1.5, 1.645, 2, 3)),
        f"factory meter halved: {half(2):.3f} %; first link halved: {half(0):.3f} %",
        f"margin of C over the need: {100 * (10.8 / (NEED / k / 60) - 1):.2f} %",
        f"share of the factory meter in the sum of squares: {100 * 2.25 / sum(x * x for x in links):.0f} %"])

    out = ["lot 60, sample n, c = 0: probability of acceptance", " n   bad=1   bad=3   bad=6  bad=12"]
    for n in (5, 10, 13, 20, 30, 32):
        out.append(f"{n:2d} " + " ".join(f"{accept_lot(60, b, n):7.3f}" for b in (1, 3, 6, 12)))
    out += [f"smallest n, lot 60, beta 0.10: 3 bad {smallest_sample(60, 3, .1)}, 6 bad {smallest_sample(60, 6, .1)}, 12 bad {smallest_sample(60, 12, .1)}",
            f"binomial n for 10 %, beta 0.10: {math.log(.1) / math.log(.9):.2f}; for 5 %: {math.log(.1) / math.log(.95):.2f}; "
            f"5 %, beta .05: {math.log(.05) / math.log(.95):.2f}",
            f"binomial (0.9)^20 = {accept_binomial(20, .1):.4f}; lot of 60: {accept_lot(60, 6, 20):.4f}; n=10: {accept_binomial(10, .1):.4f}",
            f"lot 600, 60 bad, n = 20: {accept_lot(600, 60, 20):.4f}; a tenth of the lot, n = 60: {accept_lot(600, 60, 60):.5f}; lot 60, n = 6: {accept_lot(60, 6, 6):.3f}",
            f"lot 60, 6 bad, n = 32, c = 1: {accept_lot(60, 6, 32, 1):.4f}; n = 20, c = 1: {accept_lot(60, 6, 20, 1):.4f}",
            f"example, lot 40, 4 bad: n=16 {accept_lot(40, 4, 16):.4f}, n=17 {accept_lot(40, 4, 17):.4f}, n=5 {accept_lot(40, 4, 5):.4f}, smallest n for 0.10: {smallest_sample(40, 4, .1)}",
            f"0.05 bad in 60, n = 32: {accept_lot(60, 3, 32):.4f}",
            f"NIST check n = 52, c = 3, 5 %: {accept_binomial(52, .05, 3):.3f}"]
    save("e_sampling", out)
    with open(os.path.join(DATA, "ch35-oc.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["pct", "n5", "n10", "n20", "n32"])
        for b in range(0, 25):
            w.writerow([round(100 * b / 60, 3)] + [round(accept_lot(60, b, n), 5) for n in (5, 10, 20, 32)])

    gates = [0.6, 0.5, 0.5, 0.7]
    left, out = 100.0, ["gate detection -> left of 100"]
    for d in gates:
        left *= 1 - d
        out.append(f"{d:.1f} -> {left:.1f}")
    half_common = 0.2 + 0.8 * escape([.5, .5])
    out += [f"one gate 0.9 leaves {100 * (1 - .9):.0f}; escape {escape(gates):.3f}",
            f"two reviewers 0.5 each: independent {escape([.5, .5]):.2f}; 20 % seen by neither: {half_common:.2f}",
            f"n reviewers at 0.5 for 95 %: {math.log(.05) / math.log(.5):.2f}"]
    save("f_gates", out)

    out = [f"{s}: {', '.join(sorted(reach(EDGES, s)))}" for s in ("adsorption time", "analyser")]
    save("g_reach", out)

    out = []
    for t in (60.0, 54.0, 48.0):
        cyc = HOURS * 3600 / (2 * t)
        lost = 0.35 + 0.20 * 60 / t
        out.append(f"t = {t:.0f} s: cycle {2 * t:.0f} s, {cyc:.0f} cycles/yr, vessel 2.4 million = {2.4e6 / cyc:.1f} yr, "
                   f"front {0.80 * t / 60:.2f} L")
        rel = (1 - lost) / 0.45
        out.append(f"   O2 lost {lost:.3f}, recovery {1 - lost:.3f}; valve, 0.5 million strokes = {0.5e6 / cyc * 12:.1f} months")
        out.append(f"   product flow {100 * (rel - 1):+.1f} %, line pressure swing {100 * (rel * t / 60 - 1):+.1f} %")
    out += [f"swing at 60 s, 10 % of 40 Nm3/h stored in 1 m3 at 40 C: {line_swing(.1, 40, 60, 1, 313.15):.3f} bar",
            f"other motor and 1500 dollar discount: C {(cost['C'] + d_eta * value - 1500) / 1e3:.1f}, B {cost['B'] / 1e3:.1f} thousand dollar",
            f"8-digit hexadecimal check value: 2^32 = {2 ** 32}, chance {2 ** -32:.2e}"]
    save("h_change", out)

    out = ["shift (s)  p(3s)   mean wait   p(2s)  mean wait"]
    for d in (0, 1, 2, 3):
        p3, p2s = signal_probability(d), signal_probability(d, 2)
        out.append(f"{d:4d}   {p3:.5f} {1 / p3:8.1f}   {p2s:.5f} {1 / p2s:7.1f}")
    each, some = draw_baselines(12, 36)
    out += [f"limits from 12 readings, 3 s: false alarm per reading {false_alarm_estimated(12):.4f} (drawn {each:.4f}); "
            f"at least one in 36 months {some:.2f} (known mean and s: {1 - (1 - signal_probability(0)) ** 36:.2f})",
            f"limits from 24 readings {false_alarm_estimated(24):.4f}, from 60 {false_alarm_estimated(60):.4f}",
            f"specific energy at 10 C against 40 C, same pressures, no vapour: {energy_factor(.9, 7.9, 283.15) / energy_factor(.9, 7.9, 313.15):.3f}"]
    rnd = random.Random(SEED)
    new_level = round(mean["C"] / NEED * 1000, 1)
    base = [round(new_level * (1 + 0.01 * rnd.gauss(0, 1)), 1) for _ in range(12)]    # the meter shows one decimal
    m = sum(base) / 12
    s = math.sqrt(sum((x - m) ** 2 for x in base) / 11)
    later = [round(new_level * (1 + 0.0025 * max(0, i - 6)) * (1 + 0.01 * rnd.gauss(0, 1)), 1) for i in range(1, 37)]
    first = next(i for i, x in enumerate(later, 13) if x > m + 3 * s)
    cross = next(i for i, x in enumerate(later, 13) if x > 140)
    trueover = next(i for i in range(1, 60) if new_level * (1 + .0025 * max(0, i - 6)) > 140) + 12
    out += [f"mean {m:.1f}, s {s:.2f}, limits {m - 3 * s:.1f} and {m + 3 * s:.1f} Wh/Nm3",
            f"first point over the control limit: month {first}; first point over 140: month {cross}; true mean over 140: month {trueover}",
            f"months 13-48: {' '.join(f'{x:.1f}' for x in later)}",
            f"first year: {' '.join(f'{x:.1f}' for x in base)}"]
    save("i_monitor", out)
    with open(os.path.join(DATA, "ch35-chart.csv"), "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["month", "e"])
        w.writerows([[i, round(x, 2)] for i, x in enumerate(base + later, 1)])

    # examples and exercises
    p_in, p_low, p_high = SITE_P, SITE_P + 7.0 + 0.15, SITE_P + 7.0 + 0.35
    w = mean["C"]
    d = w * (isentropic(p_high / p_in) / isentropic(p_low / p_in) - 1)
    a5 = annuity(.08, 5)
    out = [f"filters: brackets {isentropic(p_low / p_in):.5f}, {isentropic(p_high / p_in):.5f}; extra {d:.3f} kW of {w:.1f}",
           f"  per year {d * HOURS * PRICE:.0f} dollar; saving 5 yr {d * HOURS * PRICE * a5:.0f}; annuity 5 yr {a5:.4f}; net of 120/yr {d * 800 - 120:.0f}/yr",
           f"alarm: old {alarm_time(5, 15, 8, 3):.2f} s, new {alarm_time(5, 60, 8, 3):.2f} s, tau {15 / math.log(10):.2f} {60 / math.log(10):.2f}",
           f"  gas at 40 Nm3/h: {40e3 / 3600 * alarm_time(5, 15, 8, 3):.0f} and {40e3 / 3600 * alarm_time(5, 60, 8, 3):.0f} normal litres"]
    out += [f"ex1: 500 m3/h at 0.95 bar, 30 C, vapour 0.02: {500 * reference_factor(.95, 303.15, .02):.1f} Nm3/h",
            f"ex2: annuity 12 %, 8 yr {annuity(.12, 8):.4f}; kW value at 0.06: {8000 * .06 * annuity(.12, 8):.0f}",
            f"ex3: rate 0: A-C {(sum((bids['A'][0] - bids['C'][0], 10 * (bids['A'][1] - bids['C'][1]), 10 * HOURS * PRICE / 1e3 * (mean['A'] - mean['C'])))):.1f}; "
            f"15 %: {(present_cost(44e3, 2600, mean['A'], .1, .15) - present_cost(58e3, 3000, mean['C'], .1, .15)) / 1e3:.1f}",
            f"ex4: links .3 .5 1.5 .5 with 0.7 meter: {math.sqrt(.09 + .25 + .49 + .25):.3f}",
            f"ex5: lot 24, 2 bad, n = 12: {accept_lot(24, 2, 12):.4f}; smallest n for .10: {smallest_sample(24, 2, .1)}",
            f"ex7: 90 s: {HOURS * 3600 / 180:.0f} cycles/yr, {2.4e6 / (HOURS * 3600 / 180):.1f} yr, front {.8 * 1.5:.2f} L, lost {.35 + .2 * 60 / 90:.3f}",
            f"ex8: shift 1.5 s: p {signal_probability(1.5):.4f}, wait {1 / signal_probability(1.5):.1f}"]
    save("m_examples", out)
    publish("ch35", {"value_of_one_kilowatt": {
        "value": round(value), "unit": "dollar/kW", "tag": "computed", "retrieved": "2026-12-24",
        "note": "present value of one kW of mean power in the example of chapter 35: 8000 h/yr, 0.10 dollar/kWh, 8 %, 10 yr",
        "source": "companion/ch35/buying.py"}})


if __name__ == "__main__":
    main()
