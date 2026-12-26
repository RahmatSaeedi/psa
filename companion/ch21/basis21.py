"""Chapter 21: every number of the design basis.

    python companion/ch21/basis21.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
from datetime import date
from statistics import NormalDist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")
T0, P0 = 273.15, constant("standard_sea_level_pressure")
PHI = NormalDist()

# ---- the practice case (A-entries of the ledger): NOT the hospital of the project
DEMAND, DEMAND_T, PURITY = 40.0, 293.15, 0.93     # m3/h of pure oxygen at 20 C and 1 atm
GROWTH, YEARS, END_OF_LIFE = 0.02, 10, 0.90
STACK = (1.25, 1.20, 1.15, 1.15, 1.15, 1.10)      # the six private margins
U = {"demand": 0.15, "growth": 0.05, "ageing": 0.08}
CONFIDENCE = 0.95
RECOVERY, U_RECOVERY, U_TEMPERATURE = 0.40, 0.10, 2.0


def convert(volume, p1, t1, p2, t2):
    """The same moles at another pressure (Pa) and temperature (K)."""
    return volume * p1 / p2 * t2 / t1


def air_pressure(height):
    """Standard atmosphere (derived in chapter 4), Pa."""
    ts, lapse = constant("standard_sea_level_temperature"), constant("standard_lapse_rate")
    n = constant("standard_gravity") * constant("molar_mass_dry_air") / (constant("gas_constant") * lapse)
    return P0 * (1 - lapse * height / ts) ** n


def suction(oxygen, recovery, p, t):
    """Dry air drawn in by the compressor (m3/h at p, t) for `oxygen` Nm3/h of pure oxygen."""
    return oxygen / (recovery * constant("air_oxygen")) * P0 / p * t / T0


# [start: margin]
def spread(u):
    """Standard deviation of ln x when x has the relative standard uncertainty u."""
    return math.sqrt(math.log(1 + u * u))


def combine(values):
    """Independent factors: the variances of their logarithms add."""
    return math.sqrt(sum(spread(u) ** 2 for u in values))


def margin(s, confidence):
    """Factor on the median that covers the need with this probability."""
    return math.exp(NormalDist().inv_cdf(confidence) * s)
# [end: margin]


def shortage(m, s):
    """Probability that the need is larger than m times its median."""
    return 1 - PHI.cdf(math.log(m) / s)


def paths(a, b):
    """Matrix product of 0/1 tables: number of paths requirement -> part -> test."""
    return [[sum(x * b[j][k] for j, x in enumerate(row)) for k in range(len(b[0]))] for row in a]


def allowed(lows, highs):
    """Range that meets every limit at once, or None."""
    lo, hi = max(lows), min(highs)
    return (lo, hi) if lo <= hi else None


# ---- editions of candidate standards: (name, published, withdrawn or None)
EDITIONS = [
    ("ISO 7396-1:2002", date(2002, 8, 29), date(2007, 3, 28)),
    ("ISO 7396-1:2007", date(2007, 3, 28), date(2016, 2, 15)),
    ("ISO 7396-1:2016", date(2016, 2, 15), None),
    ("ISO 10083:1992", date(1992, 10, 15), date(2006, 7, 17)),
    ("ISO 10083:2006", date(2006, 7, 17), date(2016, 2, 15)),
    ("ISO 15001:2003", date(2003, 5, 21), date(2010, 5, 20)),
    ("ISO 15001:2010", date(2010, 5, 20), None),
    ("ISO 8573-1:2001", date(2001, 2, 15), date(2010, 4, 6)),
    ("ISO 8573-1:2010", date(2010, 4, 6), None),
    ("ISO 8359:1996", date(1996, 12, 5), date(2014, 7, 15)),
    ("ISO 80601-2-69:2014", date(2014, 7, 15), date(2020, 11, 6)),
    ("ISO 80601-2-69:2020", date(2020, 11, 6), date(2026, 4, 10)),
    ("ISO 80601-2-69:2026", date(2026, 4, 10), None),
]
TODAY = date(2026, 12, 24)


def ages(today=TODAY):
    return [((w or today) - p).days / 365.25 for _, p, w in EDITIONS]


def revision_rate(today=TODAY):
    ended = sum(w is not None for _, _, w in EDITIONS)
    return ended / sum(ages(today)), ended


def wide_rate(today=date(2026, 12, 9)):
    """The same estimate from 873 editions of four ISO committees (extract made for appendix G)."""
    with open(os.path.join(HERE, "iso_lives.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    day = date.fromisoformat
    years = sum(((day(r["ended"]) if r["ended"] else today) - day(r["published"])).days for r in rows) / 365.25
    ended = sum(bool(r["ended"]) for r in rows)
    return ended / years, ended, years, len(rows)


def changed(n, rate, years):
    return 1 - math.exp(-n * rate * years)


def check_interval(n, rate, p):
    """Time after which a register of n entries is out of date with probability p."""
    return -math.log(1 - p) / (n * rate)


# ---- weather
def by_day(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return {r["date"]: float(r["max_c"]) for r in csv.DictReader(fh)}


def daily_max(first=2008, last=2018):
    return [v for d, v in by_day("herat_daily_max.csv").items() if first <= int(d[:4]) <= last]


def station_minus_grid():
    """Mean difference of the daily maxima on the days that both sources have (2015-2018)."""
    a, b = by_day("herat_daily_max.csv"), by_day("herat_grid_max.csv")
    diff = [a[k] - b[k] for k in b if k in a]
    return sum(diff) / len(diff), len(diff)


def days_above(values, limit):
    """Days per year with a recorded maximum above the limit; a day recorded exactly at the limit is not counted."""
    return 365.25 * sum(v > limit for v in values) / len(values)


def days_from(values, limit):
    """Days per year with a recorded maximum at or above the limit.

    The station writes whole degrees, so a recorded 42 stands for about 41.5 to 42.5: the true number of days
    above the limit lies between days_above and days_from.
    """
    return 365.25 * sum(v >= limit for v in values) / len(values)


# ---- traceability example
REQ = ["R1 flow", "R2 purity", "R3 pressure", "R4 alarm", "R5 noise", "R6 heat"]
PART = ["beds", "compressor", "valve", "analyser", "buffer gauge", "window"]
TEST = ["T1 flow and purity run", "T2 leak test", "T3 alarm test"]
A = [[1, 1, 0, 0, 0, 0], [1, 0, 1, 0, 0, 0], [0, 1, 1, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0],
     [1, 1, 0, 0, 0, 0]]
B = [[1, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0], [0, 0, 0]]


def table(name, head, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join([head] + [",".join(f"{v:.6g}" for v in r) for r in rows]) + "\n")


def main():
    # a: one demand, three numbers
    oxy = convert(DEMAND, P0, DEMAND_T, P0, T0)
    prod = oxy / PURITY
    write_output(__file__, "a_requirement", [
        f"{DEMAND} m3/h oxygen at 20 C, 1 atm = {oxy:.2f} Nm3/h oxygen (factor {T0 / DEMAND_T:.4f})",
        f"product of {PURITY:.2f}: {prod:.2f} Nm3/h; same product at 20 C: {prod * DEMAND_T / T0:.2f} m3/h",
        f"100 'm3/h' read at 20 C = {100 * T0 / DEMAND_T:.1f} Nm3/h",
        f"reading at 40 C, 0.9 bar: 100 m3/h = {convert(100, .9e5, 313.15, P0, T0):.1f} Nm3/h"])

    # c: site
    d, e = daily_max(), daily_max(2008, 2020)
    ph, pk = air_pressure(constant("elevation_herat")), air_pressure(constant("elevation_kabul"))
    rows = [f"  {t} C: above {days_above(d, t):6.2f}, at or above {days_from(d, t):6.2f} days a year"
            for t in range(34, 45)]
    td = 42
    f = lambda p, t: P0 / p * (t + T0) / T0                                             # noqa: E731
    write_output(__file__, "c_site", [
        f"daily maxima 2008-2018: {len(d)} days, highest {max(d)} C; whole degrees: "
        f"{100 * sum(v == int(v) for v in d) / len(d):.0f} %", *rows,
        f"42 C: {sum(v > 42 for v in d)} days above, {sum(v == 42 for v in d)} days exactly 42",
        f"intake volume, 42 against 40 C: {(42 + T0) / (40 + T0):.4f}; 44 against 42 C: {(44 + T0) / (42 + T0):.4f}",
        f"2020 days above 40 C: {sum(v > 40 for v in daily_max(2020, 2020))}, 2008-2018 per year "
        f"{days_above(d, 40):.1f}",
        f"pressure: Herat {ph / 1000:.2f} kPa, Kabul {pk / 1000:.2f} kPa",
        f"m3 of air per Nm3: sea 20 C {f(P0, 20):.3f}; Herat {td} C {f(ph, td):.3f}; Kabul 35 C {f(pk, 35):.3f}",
        f"Herat {td} C against sea level 20 C: {f(ph, td) / f(P0, 20):.3f}"
        f" = pressure {P0 / ph:.3f} x temperature {(td + T0) / (20 + T0):.3f}",
        f"Kabul 35 C against sea level 20 C: {f(pk, 35) / f(P0, 20):.3f}",
        f"2008-2020 instead: > 40 C {days_above(e, 40):.1f}, > 42 C {days_above(e, 42):.1f}, "
        f"> 44 C {days_above(e, 44):.1f} days a year",
        f"lapse between 1384.5 m and 977.2 m: {0.0065 * (1384.51 - 977.2):.2f} K",
        f"station minus grid {station_minus_grid()[0]:.2f} K ({station_minus_grid()[1]} days)"])
    table("ch21-days", "t,days,from", [(t, days_above(d, t), days_from(d, t)) for t in range(30, 45)])

    # d: which input first
    t, p = td + T0, ph
    base = suction(oxy, RECOVERY, p, t)
    u = {"oxygen": U["demand"], "recovery": U_RECOVERY, "temperature": U_TEMPERATURE / t, "pressure": 0.392 / 86.18}
    tot = sum(v * v for v in u.values())
    half = lambda k: math.sqrt(tot - u[k] ** 2 + (u[k] / 2) ** 2)                       # noqa: E731
    e_t = (suction(oxy, RECOVERY, p, t * 1.01) / base - 1) / 0.01
    e_r = (suction(oxy, RECOVERY * 1.01, p, t) / base - 1) / 0.01
    order = prod * (1 + GROWTH) ** YEARS / END_OF_LIFE * margin(combine(U.values()), CONFIDENCE)
    order = round(order, 1)
    write_output(__file__, "d_ranking", [
        f"air drawn in: {base:.1f} m3/h at {td} C, {p / 1000:.1f} kPa ({oxy / RECOVERY / constant('air_oxygen'):.1f} Nm3/h)",
        f"relative sensitivity by 1 % steps: temperature {e_t:+.3f}, recovery {e_r:+.3f}",
        *[f"{k:12s} u = {100 * v:5.2f} %  share {100 * v * v / tot:5.1f} %  if halved: {100 * half(k):.2f} %"
          for k, v in u.items()],
        f"for the ordered flow {order:.1f} Nm3/h of product: {order * PURITY / RECOVERY / constant('air_oxygen'):.0f} Nm3/h, "
        f"{suction(order * PURITY, RECOVERY, p, t):.0f} m3/h at site",
        f"combined {100 * math.sqrt(tot):.2f} %; plain sum {100 * sum(u.values()):.1f} %",
        f"forgetting site conditions (sea level, 20 C): {base / suction(oxy, RECOVERY, P0, 293.15):.3f} times too little"])

    # e: margin
    grow = (1 + GROWTH) ** YEARS
    med = prod * grow / END_OF_LIFE
    ss = {k: spread(v) for k, v in U.items()}
    s = combine(U.values())
    m = margin(s, CONFIDENCE)
    z = PHI.inv_cdf(CONFIDENCE)
    each = math.exp(z * sum(ss.values()))
    stack = math.prod(STACK)
    write_output(__file__, "e_margin", [
        f"growth {grow:.4f}; ageing {1 / END_OF_LIFE:.4f}; known need {med:.2f} Nm3/h ({med / prod:.3f} x)",
        *[f"s({k}) = {v:.4f}" for k, v in ss.items()],
        f"s = {s:.4f} (plain root sum of squares {math.sqrt(sum(v * v for v in U.values())):.4f})",
        f"z = {z:.4f}; margin {m:.4f}; specified {med * m:.1f} Nm3/h",
        f"margins one by one: {', '.join(f'{math.exp(z * v):.3f}' for v in ss.values())}; product {each:.3f}",
        f"  specified {med * each:.1f}; shortage {shortage(each, s):.5f} = 1 in {1 / shortage(each, s):.0f}"
        f" (z {math.log(each) / s:.2f})",
        f"  all three beyond their own limit: 1 in {1 / .05 ** 3:.0f}",
        f"growth: {U['growth']:.2f} in the factor = {U['growth'] * (1 + GROWTH) / YEARS:.4f} in the yearly rate",
        f"order 73 at 93 %: {73 * PURITY:.1f} Nm3/h oxygen; 73 at 90 %: {73 * .9:.1f}",
        f"six private margins: {stack:.3f}; {prod * stack:.1f} Nm3/h",
        f"  as a margin on the known need {prod * stack / med:.3f}",
        f"  shortage {shortage(prod * stack / med, s):.2e}; ratio of the two orders {med * m / (prod * stack):.3f}",
        "confidence margin flow",
        *[f"  {c:5.3f}  {margin(s, c):.3f}  {med * margin(s, c):.1f}" for c in (.5, .8, .9, .95, .99, .999)],
        f"fully linked factors: s = {sum(ss.values()):.4f}, margin {margin(sum(ss.values()), CONFIDENCE):.3f}"])
    table("ch21-need", "q,prob", [(q, 100 * (1 - shortage(q / med, s))) for q in range(25, 111)])

    # f: limits
    top = 100 * read("ch04", "oxygen_purity_ceiling_argon_kept")
    write_output(__file__, "f_limits", [
        f"oxygen 93: {allowed([90, 0], [96, top])}", f"above 99 %: {allowed([99, 0], [100, top])}"])

    # h: editions
    lam, ended = revision_rate()
    write_output(__file__, "h_editions", [
        *[f"{n:20s} {a:6.2f} years {'ended' if w else 'open'}" for (n, _, w), a in zip(EDITIONS, ages())],
        f"ended {ended}, total {sum(ages()):.1f} years, rate {lam:.4f} a year, mean life {1 / lam:.1f} years",
        "wide set: rate {:.4f}, ended {}, {:.0f} years, {} editions".format(*wide_rate()),
        f"standard uncertainty of the rate {lam / math.sqrt(ended):.4f} a year ({100 / math.sqrt(ended):.0f} %)",
        f"interval for 12 entries and 20 %: {check_interval(12, lam, .2):.2f} years;"
        f" with the wide rate {check_interval(12, wide_rate()[0], .2):.2f} years",
        f"  12 entries, 1 year: {100 * changed(12, wide_rate()[0], 1):.0f} %; 50 % after "
        f"{math.log(2) / 12 / wide_rate()[0] * 12:.1f} months",
        f"mean of ended lives only: {sum(a for a, e in zip(ages(), EDITIONS) if e[2]) / ended:.1f} years",
        *[f"register of 12 entries, {y} years: {100 * changed(12, lam, y):.0f} %" for y in (.25, .5, 1, 2, 3)],
        f"one entry, 1 year: {100 * changed(1, lam, 1):.1f} %; 3 years {100 * changed(1, lam, 3):.0f} %",
        f"12 entries: 10 % after {-math.log(.9) / 12 / lam * 12:.1f} months, 50 % after {math.log(2) / 12 / lam * 12:.1f} months"])
    table("ch21-editions", "t,n1,n5,n12", [(x / 20, *(100 * changed(n, lam, x / 20) for n in (1, 5, 12)))
                                          for x in range(0, 61)])

    # j: traceability
    c = paths(A, B)
    write_output(__file__, "j_trace", [
        f"{'':14s}" + " ".join(f"{x[:2]:>3s}" for x in TEST),
        *[f"{r:14s}" + " ".join(f"{x:3d}" for x in row) for r, row in zip(REQ, c)],
        "no part: " + ", ".join(r for r, row in zip(REQ, A) if not sum(row)),
        "part without a requirement: " + ", ".join(x for j, x in enumerate(PART) if not sum(r[j] for r in A))])

    # m, x: examples and exercises
    v = convert(500 / 60 / 1000 * 3600, P0, 293.15, P0, T0)
    s2 = combine((.10, .10))
    s1, s3 = combine((.12, .06)), combine((.25, .08))
    lines = [f"ex1: 500 L/min at 20 C = {v:.2f} Nm3/h oxygen; product 0.93: {v / .93:.2f}",
             f"  known x 1.03^8 = {1.03 ** 8:.4f} / 0.92 -> {v / .93 * 1.03 ** 8 / .92:.2f}",
             f"  s {spread(.12):.4f} {spread(.06):.4f} -> {s1:.4f}; margin 90 % {margin(s1, .9):.4f};"
             f" {v / .93 * 1.03 ** 8 / .92 * margin(s1, .9):.2f}",
             f"ex2 Kabul: {f(pk, 35):.4f} m3/Nm3 at 35 C; 300 Nm3/h -> {300 * f(pk, 35):.0f} m3/h",
             f"  20 C sea level compressor rating 450 m3/h -> {450 / f(pk, 35):.0f} Nm3/h",
             f"ex3: s = {s3:.4f}; 60 -> {60 * margin(s3, .95):.1f}; measured 0.10: "
             f"{60 * margin(combine((.10, .08)), .95):.1f}; {combine((.10, .08)):.4f}",
             f"exr: margin 95 % for two 10 %: s {s2:.4f} -> {margin(s2, .95):.3f}; both 95 % one by one"
             f" {margin(spread(.1), .95) ** 2:.3f}",
             f"exr: margin 1.5 with s 0.1764: shortage {100 * shortage(1.5, s):.2f} %; margin 1.2: {100 * shortage(1.2, s):.1f} %",
             f"exr: 8 entries, 2 years {100 * changed(8, lam, 2):.0f} %; check interval for 20 %, 8 entries"
             f" {-12 * math.log(.8) / 8 / lam:.1f} months",
             f"exr: gauge 5 bar at Kabul = {5 + pk / 1e5:.2f} bar abs; at sea {5 + 1.01325:.2f}",
             f"ex2: same compressor in a room of 45 C -> {450 / f(pk, 45):.0f} Nm3/h",
             f"self d: demand 5 %: u = {100 * math.hypot(.05, .10):.1f} %, recovery share {.01 / (.0025 + .01):.2f}",
             f"self e: s = {combine((.05, .05, .08)):.4f}, margin {margin(combine((.05, .05, .08)), .95):.3f}",
             f"self h: 3 entries 1 year {100 * changed(3, lam, 1):.0f} %",
             f"exr: factory 520 Nm3/h -> Herat {520 * f(P0, 20) / f(ph, 42):.0f} Nm3/h",
             f"exr: linked two 10 %: s {2 * spread(.1):.4f} -> {margin(2 * spread(.1), .95):.3f}",
             f"exr: 70 m3/h at 35 C and 1 atm = {convert(70, P0, 308.15, P0, T0):.1f} Nm3/h",
             f"exr: days > 40 C {days_above(d, 40):.1f}; > 39 {days_above(d, 39):.1f}"]
    write_output(__file__, "m_examples", [x for line in lines for x in (line[i:i + 78] for i in range(0, len(line), 78))])

    rec = lambda value, unit, note: {"value": value, "unit": unit, "tag": "computed", "note": note,  # noqa: E731
                                     "source": "companion/ch21/basis21.py", "retrieved": "2026-12-24"}
    publish("ch21", {
        "days_above_42c_per_year_herat": rec(round(days_above(d, td), 2), "1/year", "days with a recorded maximum above 42 C (rule: v > 42); "
                                             f"with the days recorded as exactly 42: {days_from(d, td):.2f}; NOAA GSOD "
                                             "station 409380, 2008-2018; supports the hot design value"),
        "practice_specified_flow": rec(round(med * m, 1), "Nm3/h", "practice case of chapter 21 only, product of 93 %; "
                                       "not the plant of the project"),
        "standard_revision_rate": rec(round(lam, 4), "1/year", "nine ended editions of five lines of ISO standards")})


if __name__ == "__main__":
    main()
