"""Chapter 43: every number of the text and the plot data.

    python companion/ch43/run43.py
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import publish  # noqa: E402
import bookdata  # noqa: E402
from ch43 import lcc43 as L  # noqa: E402
from design import cost, equipment  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
B, O1, O2 = L.BASE, L.ONE, L.TWO
R, N = B["rate"], B["years"]
GAS = 8760 * B["flow"]
A = L.annuity(R, N)


def table(name, header, rows):
    """Written only when the content changes, so that figures do not look stale."""
    path = os.path.join(DATA, f"ch43-{name}.csv")
    text = ",".join(header) + "\n" + "".join(",".join(f"{x:.6g}" for x in row) + "\n" for row in rows)
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            if fh.read() == text:
                return
    os.makedirs(DATA, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def write_output(program, name, lines):
    bookdata.write_output(program, name, wrap(lines))


def boundary():
    out, tot = [f"product of a year {GAS:.0f} Nm3; contained oxygen {GAS * B['purity']:.0f}"], []
    for k, o, sets in ((1, O1, 2), (2, O2, 1)):
        e = GAS * o["energy"] * B["p_el"]
        s = o["price"] + N * (o["upkeep"] + e)
        tot.append(s)
        out.append(f"offer {k}: electricity {e:.0f}/yr; plain sum {s:.0f}; with parts {s + sets * o['part']:.0f}")
    out.append(f"plain sums, 1 - 2: {tot[0] - tot[1]:.0f}")
    write_output(__file__, "a_boundary", out)


def present():
    out = [f"1.08^15 = {1.08**15:.4f}; 1.08^-15 = {1.08**-15:.4f}; a = {A:.4f}"]
    for r in (.03, .08, .15):
        out.append(f"r {r:.2f}: half value after {math.log(2) / math.log(1 + r):.2f} yr; a(15) {L.annuity(r, 15):.4f}; "
                   f"a(inf) {1 / r:.2f}")
    e1, e2 = (GAS * o["energy"] * B["p_el"] for o in (O1, O2))
    d = O1["price"] - O2["price"], A * (O1["upkeep"] - O2["upkeep"]), A * (e1 - e2)
    out += [f"purchase {d[0]:.0f}, upkeep {d[1]:.0f}, electricity {d[2]:.0f}; sum {sum(d):.0f}",
            f"payments through the year: factor {R / math.log(1 + R):.4f}",
            f"  sum with that factor {d[0] + (d[1] + d[2]) * R / math.log(1 + R):.0f}",
            f"NIST Handbook 135: a(3 %, 25) 17.413, a(3 %, 15) 11.938; ours {L.annuity(.03, 25):.3f}, {L.annuity(.03, 15):.3f}",
            f"108 next year -> {108 / 1.08:.2f}; 1000 in 15 yr -> {1000 * 1.08**-15:.1f}"]
    write_output(__file__, "b_present", out)
    table("discount", ("t", "r3", "r8", "r15"), [(t / 2, *(100 * (1 + r) ** (-t / 2) for r in (.03, .08, .15))) for t in range(61)])
    return sum(d)


def replacing(before):
    out = []
    val = []
    for k, o in ((1, O1), (2, O2)):
        new, credit = L.parts(o["part"], o["part_life"], R, N)
        val.append(new - credit)
        out.append(f"offer {k}: parts {new:.0f}, residual {credit:.0f}, net {new - credit:.0f}")
    for t in (5, 8, 10, 15):
        out.append(f"1.08^-{t} = {1.08**-t:.4f}")
    out.append(f"parts, 1 - 2: {val[0] - val[1]:.0f}; running difference {before + val[0] - val[1]:.0f}")
    for c, n in ((200e3, 10), (275e3, 15)):
        out.append(f"price {c:.0f}, life {n}: a {L.annuity(R, n):.4f}, equal yearly cost {c / L.annuity(R, n):.0f}")
    chain = 200e3 * (1 + 1.08**-10 + 1.08**-20)
    out.append(f"30 yr chain: 200000 every 10 yr {chain:.0f}, 275000 every 15 yr {275e3 * (1 + 1.08**-15):.0f}; "
               f"a(30) {L.annuity(R, 30):.4f}: {chain / L.annuity(R, 30):.0f}, {275e3 * (1 + 1.08**-15) / L.annuity(R, 30):.0f}")
    write_output(__file__, "c_replace", out)
    return before + val[0] - val[1]


INFL = {2005: 12.686, 2006: 6.785, 2007: 8.681, 2008: 26.419, 2009: -6.811, 2010: 2.179, 2011: 11.804,
        2012: 6.441, 2013: 7.386, 2014: 4.674, 2015: -0.662, 2016: 4.384, 2017: 4.976, 2018: 0.626, 2019: 2.302,
        2020: 5.602, 2021: 5.133, 2022: 13.712, 2023: -4.645, 2024: -6.601}            # World Bank, through FRED


def inflation():
    f = np.array([1 + v / 100 for v in INFL.values()])
    j, i = 0.05, 1.08 * 1.05 - 1
    e2 = GAS * O2["energy"] * B["p_el"]
    nominal = sum(e2 * (1 + j) ** t / (1 + i) ** t for t in range(1, N + 1))
    wrong = e2 * L.annuity(i, N)
    g = 0.03
    out = [f"20 years of prices: factor {f.prod():.3f}, mean {100 * (f.prod() ** (1 / 20) - 1):.2f} %; "
           f"min {min(INFL.values())}, max {max(INFL.values())}",
           f"2023 and 2024 together {f[-2:].prod():.4f}; 1/that {1 / f[-2:].prod():.4f}",
           f"real 8 %, inflation 5 %: nominal {100 * i:.2f} %",
           f"year 10: 1000 of today = {1000 * 1.05**10:.1f} nominal; back {1000 * 1.05**10 / (1 + i)**10:.1f}; real {1000 / 1.08**10:.1f}",
           f"1000 at year 10 with the nominal rate by mistake: {1000 / (1 + i)**10:.1f}; a(real) {A:.4f}; a(nominal) {L.annuity(i, N):.4f}; mixed / right {L.annuity(i, N) / A:.3f}",
           f"electricity of offer 2: right {A * e2:.0f}, nominal route {nominal:.0f}, mixed {wrong:.0f}",
           f"growth 3 %: ratio x {1.03 / 1.08:.5f}, effective rate {100 * (1.08 / 1.03 - 1):.3f} %, a_g {L.annuity(R, N, g):.4f}, "
           f"ratio {L.annuity(R, N, g) / A:.3f}"]
    d1 = (GAS * (O1["energy"] - O2["energy"]) * B["p_el"])
    out.append(f"electricity difference {A * d1:.0f} -> {L.annuity(R, N, g) * d1:.0f}, change {(L.annuity(R, N, g) - A) * d1:.0f}")
    write_output(__file__, "d_inflation", out)
    table("inflation", ("y", "j"), INFL.items())
    # currency
    d, js, jf = 0.10, 0.05, 0.02
    rho = (1 + d) * (1 + jf) / (1 + js) - 1
    ifor = 1.08 * 1.02 - 1
    ihome = (1 + ifor) * (1 + d) - 1
    lines = [f"depreciation 10 %, home inflation 5 %, dollar inflation 2 %: real {100 * rho:.2f} %",
             f"30000 dollars today at 70 per dollar: {30000 * 70}; after 5 yr in constant afghani {30000 * 70 * (1 + rho)**5:.0f} "
             f"factor {(1 + rho)**5:.4f}; after 10 {(1 + rho)**10:.4f}",
             f"nominal rate in dollars {100 * ifor:.2f} %, in afghani {100 * ihome:.2f} %; real in afghani "
             f"{100 * ((1 + ihome) / (1 + js) - 1):.2f} %"]
    p_us = 30000 * 1.02**5 / (1 + ifor)**5
    p_af = 30000 * 1.02**5 * 70 * 1.1**5 / (1 + ihome)**5 / 70
    p_real = 30000 * (1 + rho)**5 / ((1 + ihome) / (1 + js))**5
    lines.append(f"present value of the year-5 part: dollars {p_us:.1f}, afghani {p_af:.1f}, constant afghani {p_real:.1f}")
    lines.append(f"the same with real home rate 8 %: {30000 * (1 + rho)**5 / 1.08**5:.0f}")
    lines.append(f"budget 1 000 000 afghani today buys {1e6 / 70:.0f}; in 10 yr, if indexed to home prices, {1e6 / 70 / (1 + rho)**10:.0f}")
    write_output(__file__, "e_currency", lines)
    table("currency", ("t", "up", "flat", "down"), [(t, *(100 * (1 + x)**t for x in (rho, 0, -0.03))) for t in range(16)])


def downtime(before):
    out, cost = [], []
    for k, o in ((1, O1), (2, O2)):
        u = L.unavailability(o["failures"], o["repair"])
        net = B["p_cyl"] - o["energy"] * B["p_el"]
        c = GAS * u * net
        cost.append(c)
        out.append(f"offer {k}: U {u:.5f} = {365 * u:.1f} days, A_v {1 - u:.4f}; net price {net:.4f}; {c:.0f}/yr; PV {A * c:.0f}")
    out.append(f"downtime, 1 - 2: {cost[0] - cost[1]:.0f}/yr, PV {A * (cost[0] - cost[1]):.0f}; final {before + A * (cost[0] - cost[1]):.0f}")
    out.append(f"by the function: {L.difference():.0f}")
    net = B["p_cyl"] - O1["energy"] * B["p_el"]
    x = O1["failures"] * O1["repair"] / 365
    out.append(f"one day less repair, offer 1: {GAS * net / 365 / (1 + x)**2:.0f} USD/yr; one day of stop {480 * net:.0f}")
    out.append(f"first day, T = 0: {GAS * net / 365:.0f} USD/yr")
    for T in (5, 45, 90, 365):
        u = L.unavailability(1, T)
        out.append(f"T {T:3d} d: U {u:.4f}, {365 * u:.1f} d/yr, difference {L.change('one.repair', T):.0f}")
    t = L.bisect(lambda T: L.change("one.repair", T), 5, 90)
    u = L.unavailability(1, t)
    out.append(f"equal at repair time {t:.2f} d, U {u:.4f}")
    need = -before / A + cost[1]
    out.append(f"  by hand: needed yearly cost {need:.0f}, U {need / (GAS * net):.5f}, T {365 * need / (GAS * net) / (1 - need / (GAS * net)):.2f}")
    out.append(f"cylinders a day at 20 Nm3/h: {20 * 24 * .93 / .995 / 6.904:.1f}")
    out.append(f"both 45 d: {L.change('both.repair', 45):.0f}; both 5 d: {L.change('both.repair', 5):.0f}")
    # chance: number of stops Poisson, length exponential
    sd = math.sqrt(2) * 45
    day = 480 * net
    root = math.sqrt(L.annuity(1.08**2 - 1, N))
    out.append(f"one year: mean {45 / (1 + x):.0f} d, sd without saturation {sd:.1f} d; no stop {math.exp(-1):.3f}; "
               f"PV sd {sd * day * root:.0f} (root {root:.3f})")
    rng = np.random.default_rng(43)
    s = stops(rng, 20000, np.full(20000, 1.0), np.full(20000, 45.0))
    pv = (s * day) @ np.array([1.08 ** -t for t in range(1, N + 1)])
    out.append(f"simulated: mean {s.mean():.1f} d/yr, sd {s.std():.1f} d; no stop at all {np.mean(s < 1e-9):.3f}; over 90 d {np.mean(s > 90):.3f}; "
               f"PV mean {pv.mean():.0f}, sd {pv.std():.0f}")
    write_output(__file__, "f_downtime", out)
    table("repair", ("T", "d"), [(T, L.change("one.repair", T) / 1000) for T in range(0, 121, 2)])
    return t


def stops(rng, n, failures, repair, years=N):
    """Down days in every year of n plants: running times and repairs drawn at random."""
    out = np.zeros((n, years))
    clock = np.zeros(n)
    end = 365.0 * years
    while (clock < end).any():
        start = clock + rng.exponential(365.0 / failures)
        clock = start + rng.exponential(repair)
        for y in range(years):
            out[:, y] += np.clip(np.minimum(clock, 365 * (y + 1)) - np.maximum(start, 365 * y), 0, None)
    return out


def wrap(lines):
    out = []
    for s in lines:
        while len(s) > 78:
            k = s.rfind(" ", 0, 78)
            out.append(s[:k])
            s = "    " + s[k + 1:]
        out.append(s)
    return out


def unit():
    out = []
    for k, o in ((1, O1), (2, O2)):
        c = L.lcc(o, B)
        out.append(f"offer {k}: " + ", ".join(f"{n} {v:.0f}" for n, v in c.items()))
        out.append(f"  total {sum(c.values()):.0f}; unit {L.unit_cost(o, B):.4f} USD/Nm3 O2; purchase share "
                   f"{100 * (c['price'] + B['site']) / sum(c.values()):.1f} %, electricity {100 * c['electricity'] / sum(c.values()):.1f} %")
    ox = GAS * B["purity"]
    out.append(f"oxygen {ox:.0f} Nm3/yr, times a {A * ox:.0f}; undiscounted oxygen would give {L.total(O2, B) / (N * ox):.4f}")
    for q in (10, 20, 40):
        out.append(f"mean flow {q}: " + ", ".join(f"{L.unit_cost(o, dict(B, flow=q)):.4f}" for o in (O1, O2)))
    f = (L.total(O2, dict(B, flow=1e-9)) / A)
    v = (L.total(O2, B) / A - f) / ox
    out.append(f"offer 2: fixed {f:.0f} USD/yr, variable {v:.4f} USD/Nm3 O2")
    out += ["published reference case (PATH 2023), relative unit cost:"]
    for h, d, y in ((24, 350, 15), (16, 350, 15), (8, 350, 15), (16, 150, 6), (24, 365, 15)):
        out.append(f"  {h} h/day, {d} days, {y} yr: {L.relative_cost(h, d, y):.3f}")
    k = L.annuity(R, 15) / L.annuity(R, 6)
    out.append(f"  last-but-one with discounting 8 %: {.3 * 350 / 150 * k + .15 * 350 / 150 + .55:.3f} (a ratio {k:.3f})")
    write_output(__file__, "g_unit", out)
    table("hours", ("h", "c", "buy", "year"), [(h / 2, L.relative_cost(h / 2), .3 * 16 / (h / 2), .15 * 16 / (h / 2)) for h in range(10, 49)])


def breakeven():
    flows = L.cash_difference()
    s = (flows[1])
    irr = L.bisect(lambda r: L.present(flows, r), 0.0, 1.0)
    out = [f"flows: " + " ".join(f"{x:.0f}" for x in flows), f"PV at 8 %: {L.present(flows, R):.0f}",
           f"equal yearly saving {s:.0f}; simple payback {75000 / s:.2f} yr",
           f"rate that makes a(r,15) = {75000 / s:.3f}: {L.bisect(lambda r: L.annuity(r, 15) - 75000 / s, .01, 1):.4f}",
           f"  a(0.20,15) {L.annuity(.20, 15):.4f}, a(0.25,15) {L.annuity(.25, 15):.4f}",
           f"internal rate of return with parts: {irr:.4f}"]
    c, t = flows[0], 0
    while c < 0:
        t += 1
        c += flows[t] * 1.08 ** -t
    out.append(f"discounted payback within year {t}; balance then {c:.0f}, before {c - flows[t] * 1.08 ** -t:.0f}")
    n = -math.log(1 - 75000 * R / s) / math.log(1 + R)
    out.append(f"  by formula without parts {n:.2f} yr")
    day = A * GAS
    u1, u2 = L.unavailability(1, 45), L.unavailability(1, 5)
    out.append(f"slope for the cylinder price {day * (u1 - u2):.0f} USD per USD/Nm3; a x gas {day:.0f}")
    out.append(f"slope for electricity: difference {day * ((1 - u1) * 1.30 - (1 - u2) * 1.15):.0f}, offer 1 {day * (1 - u1) * 1.30:.0f} "
               f"USD per USD/kWh; used per Nm3 {(1 - u1) * 1.30:.4f}, {(1 - u2) * 1.15:.4f}")
    for key, lo, hi in (("one.repair", 5, 90), ("p_cyl", .1, 3), ("p_el", 0, 3), ("rate", 0, 1), ("both.failures", .01, 5),
                        ("two.repair", 1, 60), ("two.price", 1e5, 9e5), ("two.upkeep", 0, 1e5), ("flow", 1, 60), ("two.energy", .5, 9)):
        x = L.bisect(lambda q: L.change(key, q), lo, hi)
        out.append(f"equal at {key} = " + ("none" if x is None else f"{x:.4g}"))
    write_output(__file__, "h_breakeven", out)
    table("npv", ("r", "d"), [(r, L.present(flows, r / 100) / 1000) for r in range(0, 41)])



RANGES = [("one.repair", 10, 120), ("p_cyl", 0.9, 2.5), ("both.failures", 0.5, 2.0), ("rate", 0.03, 0.15), ("two.repair", 3, 20),
          ("flow", 15, 25), ("two.upkeep", 12000, 20000), ("two.energy", 1.08, 1.22), ("p_el", 0.09, 0.36), ("growth", -0.01, 0.03)]


def sensitivity():
    base = L.difference()
    rows = sorted(((k, lo, hi, L.change(k, lo), L.change(k, hi)) for k, lo, hi in RANGES), key=lambda r: -abs(r[4] - r[3]))
    out = [f"base {base:.0f}"]
    linear = 0.0
    val = {"one.repair": 45, "both.failures": 1, "two.repair": 5, "two.upkeep": 15000, "two.energy": 1.15}
    for k, lo, hi, x, y in rows:
        v = val.get(k, B.get(k))
        h = (hi - lo) * 1e-4
        slope = (L.change(k, v + h) - L.change(k, v - h)) / (2 * h)
        out.append(f"{k:14s} {lo:8g} {hi:8g} {x:9.0f} {y:9.0f}  slope*value/D {slope * v / base:6.2f}"
                   + ("  SIGN" if x * y < 0 else ""))
        linear += (slope * (hi - lo) / math.sqrt(12)) ** 2
    out.append(f"linear estimate of the standard deviation {math.sqrt(linear):.0f}")
    table("tornado", ("n", "lo", "hi"), [(i, x / 1000, y / 1000) for i, (_, _, _, x, y) in enumerate(rows)])
    # corners: two inputs together
    both = L.difference(dict(O1, repair=30), O2, dict(B, p_cyl=0.9))
    out.append(f"repair 30 d alone {L.change('one.repair', 30):.0f}, cylinder 0.9 alone {L.change('p_cyl', .9):.0f}, together {both:.0f}")
    rng = np.random.default_rng(4343)
    m = 40000
    d, chance = np.zeros(m), np.zeros(m)
    draw = {k: rng.uniform(lo, hi, m) for k, lo, hi in RANGES}
    s1 = stops(rng, m, draw["both.failures"], draw["one.repair"])
    s2 = stops(rng, m, draw["both.failures"], draw["two.repair"])
    c1, c2, t2 = np.zeros(m), np.zeros(m), np.arange(1, N + 1)
    for q in range(m):
        one = dict(O1, repair=draw["one.repair"][q], failures=draw["both.failures"][q])
        two = dict(O2, repair=draw["two.repair"][q], failures=draw["both.failures"][q], upkeep=draw["two.upkeep"][q],
                   energy=draw["two.energy"][q])
        b = dict(B, **{k: draw[k][q] for k in ("p_cyl", "rate", "flow", "p_el", "growth")})
        l1, l2 = L.lcc(one, b), L.lcc(two, b)
        c1[q], c2[q] = sum(l1.values()), sum(l2.values())
        el = b["p_el"] * (1 + b["growth"]) ** t2
        w = 24 * b["flow"] * (1 + b["rate"]) ** -t2
        chance[q] = (c1[q] - l1["downtime"] + (s1[q] * w * (b["p_cyl"] - one["energy"] * el)).sum()
                     - c2[q] + l2["downtime"] - (s2[q] * w * (b["p_cyl"] - two["energy"] * el)).sum())
    d = c1 - c2
    for name, x in (("inputs only", d), ("inputs and chance", chance)):
        q = np.percentile(x, (5, 50, 95))
        out.append(f"{name}: mean {x.mean():.0f}, sd {x.std():.0f}, 5/50/95 % {q[0]:.0f} {q[1]:.0f} {q[2]:.0f}, "
                   f"P(second cheaper) {np.mean(x > 0):.3f}")
    out.append(f"sd of offer 1 {c1.std():.0f}, offer 2 {c2.std():.0f}, correlation {np.corrcoef(c1, c2)[0, 1]:.3f}, "
               f"if independent {math.hypot(c1.std(), c2.std()):.0f}")
    lo = draw["one.repair"] < 30
    out.append(f"P(second cheaper) if repair of 1 under 30 d {np.mean(d[lo] > 0):.3f}, over 30 d {np.mean(d[~lo] > 0):.3f}")
    write_output(__file__, "i_sensitivity", out)
    edges = np.arange(-200, 1001, 50)
    h, _ = np.histogram(d / 1000, edges)
    h2, _ = np.histogram(chance / 1000, edges)
    table("histogram", ("x", "p", "q"), [(edges[i], 100 * h[i] / m, 100 * h2[i] / m) for i in range(len(h))] + [(edges[-1], 0, 0)])


def examples():
    out = []
    # 1 rent or buy a booster
    a5, a8 = L.annuity(.08, 5), L.annuity(.08, 8)
    out += [f"1 a(8) {a8:.4f}: buy 24000 + 1500 a = {24000 + 1500 * a8:.0f}; rent 6000 a = {6000 * a8:.0f}; "
            f"equal rent {24000 / a8 + 1500:.0f}",
            f"  equal life: a(n) = {24000 / 4500:.4f}, n = {-math.log(1 - .08 * 24000 / 4500) / math.log(1.08):.2f} yr; a(5) {a5:.4f}"]
    c5 = 24000 + 1500 * a5 - 24000 * 3 / 8 * 1.08 ** -5
    out.append(f"  only 5 yr: buy {24000 + 1500 * a5:.0f} - residual {9000 * 1.08**-5:.0f} = {c5:.0f}; rent {6000 * a5:.0f}")
    # 2 dryers of unequal life
    for c, n, m in ((9000, 6, 1900), (14000, 12, 1500)):
        out.append(f"2 dryer {c}, {n} yr, {m}/yr: a {L.annuity(.08, n):.4f}, {c / L.annuity(.08, n):.0f} + {m} = {c / L.annuity(.08, n) + m:.0f}")
    out.append(f"  equal price of the first dryer {(14000 / L.annuity(.08, 12) + 1500 - 1900) * L.annuity(.08, 6):.0f}")
    # 3 leak
    e = 8760 * .6 * .12
    out.append(f"3 leak 0.6 kW: {e:.0f} USD/yr; g 2 %, 10 yr, 8 %: a_g {L.annuity(.08, 10, .02):.4f}, limit {e * L.annuity(.08, 10, .02):.0f}; "
               f"without growth {e * L.annuity(.08, 10):.0f}")
    out.append(f"  equal price of electricity for 2500 dollars: {2500 / (8760 * .6 * L.annuity(.08, 10, .02)):.4f}")
    # exercises
    out.append(f"ex1 5000 in 7 yr at 8 %: {5000 * 1.08**-7:.0f}; at 3 %: {5000 * 1.03**-7:.0f}")
    out.append(f"ex2 a(.06,12) {L.annuity(.06, 12):.4f}; 40000/a {40000 / L.annuity(.06, 12):.0f}")
    out.append(f"ex3 i 20 %, j 12 %: real {100 * (1.2 / 1.12 - 1):.2f} %")
    out.append(f"ex4 zeolite 18000 yr 8, life 10, N 15: {18000 * 1.08**-8:.0f} - {18000 * .3 * 1.08**-15:.0f} = "
               f"{18000 * 1.08**-8 - 18000 * .3 * 1.08**-15:.0f}")
    for f, T in ((2, 10), (.5, 40)):
        u = L.unavailability(f, T)
        out.append(f"ex5 lambda {f}, T {T}: U {u:.5f}, {365 * u:.1f} d")
    out.append(f"ex6 invest 12000 save 2600, 10 yr: ratio {12000 / 2600:.4f}; irr "
               f"{L.bisect(lambda r: L.annuity(r, 10) - 12000 / 2600, .01, 1):.4f}; a(.15) {L.annuity(.15, 10):.4f}, a(.18) {L.annuity(.18, 10):.4f}; "
               f"NPV 8 % {2600 * L.annuity(.08, 10) - 12000:.0f}")
    out.append(f"ex7 12 h/day {L.relative_cost(12):.3f}; 16 h 300 days 10 yr {L.relative_cost(16, 300, 10):.3f}")
    c = L.change("one.repair", 20)
    out.append(f"ex9 repair 20 d and upkeep of 1 +4000: {c:.0f} -> {L.difference(dict(O1, repair=20, upkeep=13000)):.0f}")
    u20, u45 = L.unavailability(1, 20), L.unavailability(1, 45)
    out.append(f"  saving {GAS * 1.103 * (u45 - u20):.0f}/yr for 4000/yr; U {u20:.5f} {u45:.5f}")
    out.append(f"ex10 flow 10: {L.change('flow', 10):.0f}; downtime 1-2 PV "
               f"{A * (GAS / 2 * (L.unavailability(1, 45) * 1.103 - L.unavailability(1, 5) * 1.1315)):.0f}")
    out.append(f"self: a_g with g = r: {L.annuity(.08, 15, .08):.1f}; 2x life test {1 / L.annuity(.08, 5):.4f} {1 / L.annuity(.08, 10):.4f}")
    write_output(__file__, "m_examples", out)


def rulings():
    """Numbers that settle the reviews of 2026-12-25 (outline/plans/ch43-rulings.md)."""
    net = B["p_cyl"] - O1["energy"] * B["p_el"]
    day = 24 * B["flow"] * net
    out = [f"one real day of stop, offer 1: {day:.0f} USD; slope of the yearly cost:"]
    for f in (.5, 1.0, 2.0):
        x = f * O1["repair"] / 365
        h = 1e-4
        num = GAS * net * (L.unavailability(f, 45 + h) - L.unavailability(f, 45 - h)) / (2 * h)
        out.append(f"  {f} failures a year: {day * f / (1 + x)**2:.0f} by formula, {num:.0f} by difference")
    vu, ys = 6.90, .995                                  # one cylinder: chapter 2
    out.append(f"cylinders a day {24 * B['flow'] * B['purity'] / (ys * vu):.1f}; "
               f"gas of a 10 dollar cylinder {10 * B['purity'] / (ys * vu):.3f} USD per Nm3 of product")
    e1, e2 = L.lcc(O1, B), L.lcc(O2, B)
    u1, u2 = L.unavailability(1, 45), L.unavailability(1, 5)
    s1, s2 = sum(e1.values()), sum(e2.values())
    out.append(f"electricity really used: {100 * e1['electricity'] * (1 - u1) / s1:.1f} % and "
               f"{100 * e2['electricity'] * (1 - u2) / s2:.1f} % of the totals")
    out.append(f"electricity twice as dear: {L.change('p_el', .38):.0f}, change {L.change('p_el', .38) - L.difference():.0f}")
    fixed = [sum(e[k] for k in ("price", "upkeep", "parts", "common")) for e in (e1, e2)]
    var = [e["electricity"] + e["downtime"] for e in (e1, e2)]
    out.append(f"fixed {fixed[0]:.0f}, {fixed[1]:.0f}; with output {var[0]:.0f}, {var[1]:.0f}; half: "
               + ", ".join(f"{(f + v / 2) / (A * GAS * B['purity'] / 2):.4f}" for f, v in zip(fixed, var)))
    f0, v0 = fixed[0] - fixed[1], var[0] - var[1]
    out.append(f"difference: fixed {f0:.0f}, with output {v0:.0f}; equal at {-20 * f0 / v0:.2f} Nm3/h")
    n2 = B["p_cyl"] - O2["energy"] * B["p_el"]
    c2 = GAS * u1 * net + (f0 + e1["electricity"] - e2["electricity"]) / A
    uu = c2 / (GAS * n2)
    out.append(f"down time of 2: needed {c2:.0f}/yr, U {uu:.4f}, T {365 * uu / (1 - uu):.1f} d")
    out.append(f"price of electricity: zero at {B['p_el'] - L.difference() * .19 / (L.change('p_el', .38) - L.difference()):.2f}")
    mid = {k: (lo + hi) / 2 for k, lo, hi in RANGES}
    out.append("one input at the middle of its range: " + ", ".join(f"{k} {L.change(k, v):.0f}" for k, v in mid.items()))
    one = dict(O1, repair=mid["one.repair"], failures=mid["both.failures"])
    two = dict(O2, repair=mid["two.repair"], failures=mid["both.failures"], upkeep=mid["two.upkeep"], energy=mid["two.energy"])
    out.append(f"  all at the middle {L.difference(one, two, dict(B, **{k: mid[k] for k in ('p_cyl', 'rate', 'flow', 'p_el', 'growth')})):.0f}")
    out.append(f"no stop in a year: (1 - U) exp(-1) = {(1 - u1) * math.exp(-1):.3f}")
    out.append(f"plain division {s2 / (N * GAS * B['purity']):.4f}; N/a {N / A:.3f}, a/N {A / N:.3f}")
    chi = 1.10 * 1.02 / 1.05 - 1
    out.append(f"real home rate {100 * (1.08 * (1 + chi) - 1):.2f} %; wrong / right in year 5 {(1 + chi)**5:.2f}")
    out.append(f"inflation more than 2 points from 5 %: {sum(abs(v - 5) > 2 for v in INFL.values())} of {len(INFL)} years")
    out.append(f"purchase alone, both 15 yr: {75000 / A:.0f}/yr")
    write_output(__file__, "j_rulings", out)


def switching(save):
    """Plant price, grid price and liquid price at which plant and liquid cost the same,
    when liquid is dearer by `save` USD (eq-ch43-switch; D is linear in each price)."""
    d = lambda k: bookdata.read("design", k)                               # noqa: E731
    out = 1 - d("grid_outage_fraction")
    return (d("cost_plant_price_per_capacity") + save / (d("plant_capacity") * (1 + d("cost_maintenance_share") * d("cost_annuity_factor"))),
            d("cost_electricity_grid") + save / (out * d("cost_plant_present_electricity") / d("cost_electricity_mean")),
            d("cost_liquid_price") - save * bookdata.constant("purity_supplied_oxygen") / d("cost_oxygen_discounted"))


def project():
    """The three sources of the project: values by name, then the relations again."""
    d = lambda k: bookdata.read("design", k)                               # noqa: E731
    r, n, g = d("cost_discount_rate"), d("cost_study_years"), d("demand_growth_rate")
    a, ag = L.annuity(r, n), L.annuity(r, n, g) / (1 + g)
    y, ys = d("product_purity"), bookdata.constant("purity_supplied_oxygen")
    gas = d("cost_oxygen_first_year") / y
    u = 1 - d("availability_generation")
    out = [f"a {a:.4f}; a of payments that grow by {g} from year 1: {ag:.4f}",
           f"product of year 1 {gas:.0f} Nm3; mean {gas / 8760:.2f} Nm3/h; U {u:.5f}; oxygen {ag * d('cost_oxygen_first_year'):.0f}"]
    el = gas * (1 - u) * d("energy_specific_first_year") * d("cost_electricity_mean")
    st = gas * u * d("cost_cylinder_gas") * y / ys
    out.append(f"year 1, plant: electricity {el:.0f}, stops {st:.0f}")
    price = d("cost_plant_price_per_capacity") * d("plant_capacity")
    common = d("cost_common_operators") + d("cost_common_reserve")
    liq = gas * y / ys * (d("cost_liquid_price") + d("cost_liquid_road"))
    cyl = gas * y / ys * d("cost_cylinder_gas")
    zeo = d("cost_zeolite_charge") * L.discount(r, d("cost_zeolite_life"))
    hand = {"plant": price + zeo + common + a * d("cost_maintenance_share") * price + ag * (el + st),
            "cylinder": common + ag * cyl, "liquid": common + a * d("cost_liquid_tank_rent") + ag * liq}
    for k, v in hand.items():
        out.append(f"{k}: by hand {v:.0f}, program {d(f'cost_{k}_lcc'):.0f}, ratio {v / d(f'cost_{k}_lcc'):.4f}; unit {d(f'cost_{k}_unit')}")
    out.append(f"electricity: by hand {ag * el:.0f}, program {d('cost_plant_present_electricity')} (e falls as the load grows)")
    for k in ("cylinder", "liquid"):
        out.append(f"plant against {k}: saving {d(f'cost_saving_{k}')}, payback {d(f'cost_payback_{k}')}, return {d(f'cost_return_{k}')}, "
                   f"equal at price {d(f'cost_even_plant_price_{k}')}, grid {d(f'cost_even_electricity_{k}')}, flow {d(f'cost_even_flow_{k}')}")
    # the source gives the liquid price as delivered: the same comparison without the added road
    road, bought = d("cost_liquid_road"), d("cost_oxygen_discounted") / ys
    out.append(f"liquid without the added road: unit {d('cost_liquid_unit') - road / ys:.4f} by hand, {d('cost_liquid_unit_delivered')} program; "
               f"saving {d('cost_saving_liquid') - bought * road:.0f} by hand, {d('cost_saving_liquid_delivered')} program")
    for name in ("cost_saving_liquid", "cost_saving_liquid_delivered"):
        k, grid, liquid = switching(d(name))
        out.append(f"  equal, D = {d(name)}: plant price {k:.0f}, grid {grid:.4f}, liquid price {liquid:.4f}")
    b = dict(cost.base(), distance=0.0)
    out.append(f"  program without the road: equal at flow {cost.even_flow('liquid', b):.2f}, "
               f"payback {cost.payback(cost.savings('liquid', b), r):.2f} yr")
    for q in (d("cost_oxygen_first_year") / y / 8760, d("plant_capacity") / 2):
        w = equipment.energy(q / (d("plant_capacity") / 2))
        x, x0 = w["loaded"], equipment.IDLE
        out.append(f"energy at {q:.2f} Nm3/h: compressor loaded {x:.3f} of the time, full power {w['screw'] / (x + (1 - x) * x0):.1f} kW, "
                   f"idle share {x0:.3f}, rest {w['power'] - w['screw']:.2f} kW, e {w['specific']:.3f}")
    for row in d("cost_sensitivity"):
        out.append("  " + " ".join(str(v) for v in row))
    write_output(__file__, "k_project", out)
    p = lambda k: d(k) / 1000                                              # noqa: E731
    table("project", ("n", "buy", "fix", "el", "gas", "com"), [
        (0, p("cost_plant_present_price") + p("cost_plant_present_zeolite"), p("cost_plant_present_maintenance"),
         p("cost_plant_present_electricity"), p("cost_plant_present_stops"), common / 1000),
        (1, 0, p("cost_liquid_present_rent"), 0, p("cost_liquid_present_gas") + p("cost_liquid_present_road"), common / 1000),
        (2, 0, 0, 0, p("cost_cylinder_present_gas"), common / 1000)])
    return hand


def main():
    boundary()
    d1 = present()
    d2 = replacing(d1)
    inflation()
    t = downtime(d2)
    unit()
    breakeven()
    sensitivity()
    examples()
    rulings()
    project()
    c1, c2 = L.lcc(O1, B), L.lcc(O2, B)
    table("steps", ("n", "d"), [(i, (c1[k] - c2[k]) / 1000) for i, k in enumerate(("price", "upkeep", "electricity", "parts", "downtime"))])
    rec = dict(tag="computed", source="companion/ch43/run43.py", retrieved="2026-12-25")
    publish("ch43", {
        "example_cost_difference": dict(value=round(L.difference()), unit="USD", note="present value of the cost of offer 1 minus "
                                        "offer 2 in the example of chapter 43 (not the project): 15 yr, 8 % real", **rec),
        "example_equal_repair_time": dict(value=round(t, 1), unit="day", note="mean repair time of offer 1 at which the two "
                                          "offers of the example cost the same", **rec)})


if __name__ == "__main__":
    main()
