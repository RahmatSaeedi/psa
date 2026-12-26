"""Appendix F: the numbers of the example plant and every form table.

    python companion/app_f/forms_f.py

The limits are those of one production line of the project (companion/design); the readings,
errors, days, log and scores are invented for teaching (see the ledger).
forms.yml is the one source of the forms: filled example and empty form have the same boxes.
"""
from __future__ import annotations

import csv
import itertools
import math
import os
import re
import sys
from statistics import NormalDist

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
PLOT = os.path.join(ROOT, "diagrams", "data")
PHI = NormalDist().cdf
K95 = NormalDist().inv_cdf(0.95)
T4 = 2.776                                    # Student, 4 degrees of freedom, 95 % two-sided

LIMIT = float(read("design", "train_capacity"))    # Nm3/h, product flow of one line on the hot day
PEAK = read("design", "demand_design_peak")        # Nm3/h, largest hourly demand of the project
FEED = read("design", "feed_flow")                 # Nm3/h, dry air for LIMIT at the design recovery
P_ATM = read("design", "site_herat_pressure_measured") / 100       # bar
DROP_CLEAN, DROP_FOUND = read("design", "compressor_intake_drop"), 0.075    # bar, intake filter
PLATE = read("design", "compressor_suction_flow")          # m3/h, plate of the compressor
PLATE_NEEDED = read("design", "compressor_suction_needed")  # m3/h, plate for FEED, clean filter, delivery 5 % below the plate
Y_READ = 0.936                                # purity read in the first test, mole fraction
U_PURITY = 0.4                                # standard uncertainty of the oxygen analyser, percentage points
T_N, T_REF = 273.15, 293.15                   # K, reference states of Nm3 and of the display
READINGS = [39.8, 38.9, 38.4, 38.0, 37.7, 37.5, 37.6, 37.4, 37.5, 37.5, 37.5]   # m3/h, hourly
WINDOW, DRIFT_ALLOWED = 6, 0.01               # readings, share of the mean
E_LEFT, E_FOUND, E_LIMIT, MONTHS = 0.002, 0.020, 0.010, 12
U_REF, U_INSTALL = 0.005, 0.008               # relative standard uncertainties
RETEST = [38.8, 38.7, 38.8, 38.9, 38.8, 38.8]
E_LEFT_NEW = 0.001
ALARM_SET = 30.0                              # Nm3/h, low-flow alarm, chosen for this example
ALARM_DISPLAY = 32.0                          # m3/h on the display when the alarm acted
ITEMS = [(0, 4), (2, 12), (5, 8), (9, 20), (12, 16)]           # opened, closed (day)
LOG = [("drain", 12, 0.2, 0.8), ("alarm", 20, 0.1, 0.4), ("analyser", 4, 1, 2),
       ("seal", 2, 8, 6), ("compressor", 1, 52, 8)]            # events, wait h, work h per event
HOURS = 8760
RESERVE_FAILS = 0.005                         # chance that the reserve does not take over, chosen


# [start: slope]
def slope(y, dt=1.0):
    """Least-squares slope of equally spaced readings and its standard uncertainty."""
    n = len(y)
    t = [dt * (i - (n - 1) / 2) for i in range(n)]       # time from the middle
    mean, sxx = sum(y) / n, sum(x * x for x in t)
    b = sum(x * v for x, v in zip(t, y)) / sxx
    sse = sum((v - mean - b * x) ** 2 for x, v in zip(t, y))
    return mean, b, math.sqrt(sse / (n - 2) / sxx)
# [end: slope]


def drift_bound(y, dt=1.0, k=T4):
    """Largest plausible change over the window, as a share of the mean."""
    mean, b, sb = slope(y, dt)
    return (abs(b) + k * sb) * dt * (len(y) - 1) / mean


def normal_flow(reading, error=0.0):
    return reading * T_N / T_REF / (1 + error)


def recovery(product, purity, feed):
    """Oxygen in the product over oxygen in the dry feed air."""
    return purity * product / (constant("air_oxygen") * feed)


def look_back(left, found, limit, interval):
    """Months after the last calibration at which a steadily growing error passes the limit."""
    return interval * (limit - left) / (found - left)


def little(items, span):
    lives = [b - a for a, b in items]
    return len(items) / span, sum(lives) / len(lives), sum(lives) / span


def close_rate(inflow, open_now, weeks):
    return inflow + open_now / weeks


def downtime(log):
    return {name: n * (w + r) for name, n, w, r in log}


def risk(o, s, d):
    """Scores 1 to 5, each step a factor of ten: lost days per year, undetected."""
    return 10.0 ** (o - 3) * 10.0 ** (s - 1) * 10.0 ** (d - 5)


def stale(edges, changes, tested):
    """Records not tested after every change that can reach them. Day + share of a day, if both fall on one day."""
    late = {}
    for node, day in changes.items():
        todo, seen = [node], set()
        while todo:
            for b in edges.get(todo.pop(), ()):
                if b not in seen:
                    seen.add(b)
                    todo.append(b)
        for r in seen & tested.keys():
            late[r] = max(late.get(r, -1), day)
    return sorted((r for r, day in late.items() if tested[r] <= day), key=lambda r: int(r[1:]))


EDGES = {"filter": ["feed"], "feed": ["R8", "R9", "R10"], "meter": ["R5", "R7", "R8", "R10"],
         **{f"R{i}": ["R12"] for i in range(1, 12)}}
TESTED = {"R1": 4, "R2": 8, "R3": 6, "R4": 9, "R5": 9, "R6": 12, "R7": 12, "R8": 14, "R9": 14, "R10": 14,
          "R11": 13, "R12": 15}
CHANGES = {"filter": 18, "meter": 17}


def fa(x, n=None):
    s = f"{x:.{n}f}" if n is not None else str(x)
    return s.replace("-", "−").translate(str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫"))


def results():
    first = sum(READINGS) / len(READINGS)
    steady, b, sb = slope(READINGS[-WINDOW:])
    rep = math.sqrt(sum((v - steady) ** 2 for v in READINGS[-WINDOW:]) / (WINDOW - 1)) / math.sqrt(WINDOW)
    urel = math.sqrt(U_REF ** 2 + U_INSTALL ** 2 + (rep / steady) ** 2)
    flow, again = normal_flow(steady, E_FOUND), normal_flow(sum(RETEST) / 6, E_LEFT_NEW)
    u = urel * LIMIT
    feed = air(DROP_FOUND)
    return dict(first=first, a=normal_flow(first), c=normal_flow(first, E_FOUND), steady=steady, slope=b, slope_u=sb,
                bound=drift_bound(READINGS[-WINDOW:]), rep=rep, urel=urel, u=u, limit=LIMIT, accept=LIMIT + K95 * u,
                flow=flow, chance=PHI((flow - LIMIT) / u), again=again, again_bound=drift_bound(RETEST),
                back=look_back(E_LEFT, E_FOUND, E_LIMIT, MONTHS),
                upper=flow * (1 + K95 * urel), lower=flow * (1 - K95 * urel), peak=PEAK,
                feed=feed, psi=recovery(flow, Y_READ, feed))


def air(drop):
    """Dry feed air, Nm3/h: what the bed asks for, or less if the compressor, always loaded, cannot give it."""
    return FEED * min(1.0, PLATE / PLATE_NEEDED * (P_ATM - drop) / (P_ATM - DROP_CLEAN))


def drop_limit():
    """Intake drop (bar) at which the compressor stops idling: air(drop) = FEED."""
    return P_ATM - PLATE_NEEDED / PLATE * (P_ATM - DROP_CLEAN)


# ---- form tables --------------------------------------------------------------
def row(cells):
    return "| " + " | ".join(cells) + " |"


def tables(values):
    with open(os.path.join(HERE, "forms.yml"), encoding="utf-8") as fh:
        forms = yaml.safe_load(fh)
    problems = []
    for f in forms:
        n, cols = f["n"], f["columns"]
        head = [row(cols), "|" + "|".join("-" * w for w in f["widths"]) + "|"]
        rows = [[re.sub(r"\{(\w+):(\d)\}", lambda m: fa(values[m[1]], int(m[2])), str(c)) for c in r] for r in f["rows"]]
        for r in rows:
            if len(r) != len(cols) or not all(c.strip() for c in r):
                problems.append(f"form {n}: {r}")
        total = sum(f["widths"])                     # dots fill most of each column, so narrow ones do not collide
        dots = ["…" * max(2, int(45 * w / total)) for w in f["widths"]]
        keep = f.get("keep", 1)                       # columns printed on the empty form too
        if f.get("blank_rows"):
            empty = [[fa(i + 1)] + dots[1:] for i in range(f["blank_rows"])]
        else:
            empty = [r[:keep] + dots[keep:] for r in rows]
        note = "<!-- written by companion/app_f/forms_f.py from forms.yml: do not edit -->\n"
        for kind, body, cap in (("filled", rows, f"نمونه پرشده فرم {fa(n)}: {f['title']}. {f['caption']}"),
                                ("empty", empty, f"فرم {fa(n)}: {f['title']}")):
            path = os.path.join(ROOT, "appendices", "F", f"_F-t-{n:02d}-{kind}.qmd")
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(note + "\n" + "\n".join(head + [row(r) for r in body])
                         + f"\n\n: {cap} {{#tbl-app-f-{kind}-{n}}}\n")
    if problems:
        raise SystemExit("\n".join(problems))
    return len(forms)


def csv_out(name, head, rows):
    with open(os.path.join(PLOT, name), "w", encoding="utf-8", newline="\n") as fh:
        csv.writer(fh, lineterminator="\n").writerows([head, *rows])


def main():
    r = results()
    write_output(__file__, "a_flow", [f"{k:12s} {v:.5f}" for k, v in r.items()] + [
        f"factor {T_N / T_REF:.5f}; the display must show {LIMIT * T_REF / T_N:.2f} for {LIMIT} Nm3/h",
        f"feed air {FEED:.1f} Nm3/h x {PLATE:.0f}/{PLATE_NEEDED:.0f} x ({P_ATM:.4f} - {DROP_FOUND:.3f})/({P_ATM:.4f} - {DROP_CLEAN:.3f}) = {r['feed']:.1f}",
        f"clean filter, always loaded: {FEED * PLATE / PLATE_NEEDED:.1f} Nm3/h; no idling left at {1000 * drop_limit():.1f} mbar",
        f"needed at the design recovery: {Y_READ * LIMIT / (constant('air_oxygen') * FEED):.3f}",
        *[f"all {n} boxes filled, 2 % left empty: {.98 ** n:.3f}" for n in (10, 20, 40)],
        *[f"window from hour {i}: slope {slope(READINGS[i:i + 6])[1]:+.4f} +/- {slope(READINGS[i:i + 6])[2]:.4f},"
          f" bound {100 * drift_bound(READINGS[i:i + 6]):.2f} %" for i in range(6)]])
    lam, life, mean = little(ITEMS, 20)
    write_output(__file__, "b_open", [f"rate {lam} /d, mean life {life} d, mean open {mean}",
                                      f"12 open, 3 a week: {12 / 3} weeks; clear in 2 weeks: {close_rate(3, 12, 2)} a week"])
    d, total = downtime(LOG), sum(downtime(LOG).values())
    n = sum(x[1] for x in LOG)
    wait = sum(x[1] * x[2] for x in LOG)
    write_output(__file__, "e_log", [
        *[f"{k:10s} {x[1]:3d} events {100 * x[1] / n:5.1f} %, {d[k]:6.1f} h {100 * d[k] / total:5.1f} %"
          for k, x in zip(d, LOG)],
        f"events {n}, down {total:.1f} h, waiting {wait:.1f} h, availability {1 - total / HOURS:.4f}",
        f"mean time between failures {(HOURS - total) / n:.1f} h, mean down time {total / n:.2f} h",
        f"compressor part on the shelf (wait 4 h): down {total - 48:.1f} h, availability {1 - (total - 48) / HOURS:.4f}"])
    small = list(itertools.product(range(1, 6), repeat=3))
    pairs = [(a, b) for a, b in itertools.combinations(small, 2)]
    prod = {x: math.prod(x) for x in small}
    inv = [(a, b) for a, b in pairs if (prod[a] - prod[b]) * (sum(a) - sum(b)) < 0]
    diff = [1 for a, b in pairs if sum(a) != sum(b)]
    worst = max(abs(sum(a) - sum(b)) for a, b in inv)
    tied = [abs(sum(a) - sum(b)) for a, b in pairs if prod[a] == prod[b] and sum(a) != sum(b)]
    write_output(__file__, "f_scores", [
        f"distinct products, scores 1-5: {len(set(prod.values()))}; scores 1-10:"
        f" {len({math.prod(x) for x in itertools.product(range(1, 11), repeat=3)})}",
        f"(3,3,3): product 27, risk {risk(3, 3, 3):g}; (5,5,1): product 25, risk {risk(5, 5, 1):g}",
        f"pairs with different risk {len(diff)}, wrong order {len(inv)} = {100 * len(inv) / len(diff):.1f} %",
        f"largest wrong order: {worst} decades",
        f"different risk, equal product: {len(tied)} = {100 * len(tied) / len(diff):.1f} %, apart by {max(tied)} decade",
        f"rounding: one score {10 ** .5:.1f} times, three scores {10 ** 1.5:.0f} times"])
    write_output(__file__, "g_order", ["repeat: " + ", ".join(stale(EDGES, CHANGES, TESTED))])
    power, warm = [62.0, 61.7, 61.6, 61.5, 61.6], [40.0, 40.2, 40.1, 40.3]
    sensor = 0.8 * 80 / 90
    write_output(__file__, "m_examples", [
        f"sensor: limit passed on day {look_back(0, .8, .5, 90):.1f}; error on day 80 {sensor:.2f}; 91.2 -> {91.2 - sensor:.2f}",
        f"power: mean {slope(power)[0]:.2f}, slope {slope(power)[1]:+.3f} +/- {slope(power)[2]:.3f},"
        f" bound {100 * drift_bound(power, k=3.182):.2f} %",
        f"  slope alone {100 * abs(slope(power)[1]) * 4 / slope(power)[0]:.2f} %",
        f"close 18 to 2 in 3 weeks, 4 new a week: {close_rate(4, 16, 3):.2f} a week; life then {7 * 2 / 4} d",
        f"display at 15 C, 50.0: {50 * T_N / 288.15:.1f} Nm3/h",
        f"30 boxes, 1 %: {.99 ** 30:.3f}; for 90 %: {100 * (1 - .9 ** (1 / 30)):.2f} %",
        f"40 boxes, second reader finds 80 %: {(1 - .02 * .2) ** 40:.3f}",
        f"sensor -0.1 to 0.9, limit 0.5, 6 months: {look_back(-.1, .9, .5, 6):.1f} months",
        f"four readings: slope {slope(warm)[1]:.3f} +/- {slope(warm)[2]:.4f}, bound {100 * drift_bound(warm, k=4.303):.2f} %",
        f"log: availability {1 - 54 / 4380:.4f}, between failures {(4380 - 54) / 7:.0f} h, down {54 / 7:.2f} h",
        "only the meter changed: " + ", ".join(stale(EDGES, {"meter": 17}, TESTED))])
    csv_out("app-f-run.csv", ["t", "v"], list(enumerate(READINGS)))
    csv_out("app-f-scores.csv", ["product", "total"], sorted({(prod[x], sum(x)) for x in small}))
    leak = 0.1                                    # leaks a year (Ch 40)
    o40, d40 = 3 + math.log10(leak), 5 + math.log10(read("ch40", "unwarned_enrichment_shared_breaker") / leak)
    cuts = read("design", "grid_cut_count")
    p_out = read("design", "generator_failure") * RESERVE_FAILS
    write_output(__file__, "f_register", [
        f"leak: O {o40:.1f}, D {d40:.2f}",
        f"grid cuts {cuts:g} a year: O {3 + math.log10(cuts):.1f}; both supplies fail {p_out:.1e}: D {5 + math.log10(p_out):.1f}",
        f"drain valve 12 a year: O {3 + math.log10(12):.2f}"])
    percent = lambda key: 100 * read("design", key)                                        # noqa: E731
    values = {**r, "ch40_d": d40, "ch40_o": o40, "ch40_sum": round(o40) + 5 + round(d40), "bound_pct": 100 * r["bound"],
              "urel_pct": 100 * r["urel"], "rep_pct": 100 * r["rep"] / r["steady"], "alarm_set": ALARM_SET, "alarm_display": ALARM_DISPLAY,
              "alarm": normal_flow(ALARM_DISPLAY), "p_atm": P_ATM, "hot": read("design", "site_herat_temperature_hot"),
              "p_tank": read("design", "product_pressure_min_herat") - P_ATM, "feed_design": FEED,
              "drop_clean": 1000 * DROP_CLEAN, "drop_found": 1000 * DROP_FOUND,
              "energy": read("design", "energy_specific_full"), "restart": read("design", "plant_restart_time"),
              "bed_min": read("design", "pipeline_outlet_pressure_min"), "low_set": read("design", "changeover_set_max"),
              "y_min": percent("rule_product_purity_min"), "y_max": percent("rule_product_purity_max"),
              "y_nominal": percent("product_purity"), "y_read": 100 * Y_READ, "u_purity": U_PURITY,
              "y_low": percent("rule_product_purity_min") + K95 * U_PURITY,
              "y_high": percent("rule_product_purity_max") - K95 * U_PURITY}
    print(tables(values), "forms written")


if __name__ == "__main__":
    main()
