"""Chapter 25: what valve size and leakage do to the product, asked of companion/psa.

    python companion/ch25/sweep.py       (about a quarter of an hour, 6 processes)

Two beds, 93 % oxygen, the cycle of the PROJECT (7 + 32 + 4 s, equalising valve 4.5e-5, feed
valve in two stages: class TwoStage of chapter 22) with one valve changed at a time.
Fast grid (20 cells): compare the rows with each other, not with other programs.
"""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, read, write_output  # noqa: E402
from ch22 import variants22 as plan  # noqa: E402
from ch25 import valves as v  # noqa: E402
from psa import cycle as psa_cycle  # noqa: E402

WASTE = (6, 8, 12, 18.6, 26, 30.4, 40, 60)      # Kv of the whole waste path
LEAKS = {"waste": (1e-3, 5e-3, 1e-2, 2e-2),         # share of the Kv of that valve
         "feed": (5e-3, 1e-2, 2e-2), "equal": (1e-2, 2e-2)}
KV_VALVE, KV_PATH = float(read("design", "valve_waste_kv")), 40.0
PURGE = (1.5, 2.0)                                  # purge orifice / its size in the design, no leak


def cases():
    size = v.size_of_kv
    out = [("path", k, {"C_waste": size(k)}) for k in WASTE]
    for f in LEAKS["waste"]:
        out.append(("waste", f, {"C_waste": size(KV_PATH), "leak_waste": f * KV_VALVE / KV_PATH}))
    for f in LEAKS["feed"]:
        out.append(("feed", f, {"C_waste": size(KV_PATH), "leak_feed": f}))
    for f in LEAKS["equal"]:                        # gas goes from top to top in every step but equalising
        purge = plan.BASE.C_purge + f * plan.BASE.C_eq
        out.append(("equal", f, {"C_waste": size(KV_PATH), "C_purge": purge,
                                 "leak_link": f * plan.BASE.C_eq / purge}))
    for f in PURGE:
        out.append(("purge", f, {"C_waste": size(KV_PATH), "C_purge": f * plan.BASE.C_purge}))
    return out


def one(case):
    kind, x, change = case
    plan.TwoStage.small = plan.FEED_START / plan.BASE.C_feed
    psa_cycle.Plant = plan.TwoStage                 # simulate() builds this plant
    r = psa_cycle.simulate(replace(plan.BASE, **change), halves=500)
    return (kind, x, r.product * v.BED.area, r.feed * v.BED.area, r.recovery, r.energy,
            r.P_low / 1e5, r.u_down, r.steady)


def line(row):
    k, x, n, f, rec, e, low, u, ok = row
    return (f"{k:6}{x:7.4g} {n:8.4f}{f:8.4f}{100 * rec:7.2f}{e:8.4f}{low:7.3f}{u:6.2f}"
            f" {'' if ok else '*'}").rstrip()


def main():
    rows = []
    with ProcessPoolExecutor(6) as pool:
        for row in pool.map(one, cases()):
            rows.append(row)
            print(line(row), flush=True)
    write_output(__file__, "sweep", [
        "Project cycle, two-stage feed valve. Rows: Kv of the waste path; leak of one",
        "closed valve (share of its Kv); purge orifice, no leak (ratio to the design)",
        "           product   feed  recov. energy P low  down",
        "             mol/s  mol/s     %  kWh/Nm3   bar   m/s"]
        + [line(r) for r in rows] + ["* not yet steady after 500 half cycles"])
    data = os.path.join(ROOT, "diagrams", "data")
    path = [r for r in rows if r[0] == "path"]
    best, zero = max(r[2] for r in path), next(r[4] for r in path if r[1] == KV_PATH)
    tables = {"sweep": [["kv", "product", "relative"]]
              + [[r[1], f"{r[2]:.5g}", f"{r[2] / best:.5g}"] for r in path]}
    for kind in LEAKS:
        tables[f"leak-{kind}"] = [["share", "recovery"], [0, f"{100 * zero:.4g}"]] + [
            [100 * r[1], f"{100 * r[4]:.4g}"] for r in rows if r[0] == kind]
    for name, table in tables.items():
        with open(os.path.join(data, f"ch25-{name}.csv"), "w", newline="\n", encoding="utf-8") as fh:
            csv.writer(fh, lineterminator="\n").writerows(table)


if __name__ == "__main__":
    main()
