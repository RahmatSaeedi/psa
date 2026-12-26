"""How recovery and product flow follow the conditions, from the simulator.

    python companion/ch38/sensitivity38.py        (several minutes)

Steady cycles of companion/psa at 0.90 bar outside pressure, fast grid:
feed at 15 to 45 C with 93 % product, and three purities at 25 C. Two more
runs at 35 C fix the air flow (a compressor in place of the feed valve) at the
flow of the 35 C case and at 90 % of it: does recovery follow the amount of
air? Writes expected/sensitivity.csv and expected/air.csv. Used in chapter 38 only as differences
(per cent per kelvin, per cent per point of purity).
"""
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from psa.cycle import simulate                                   # noqa: E402
from psa.parameters import Cycle                                 # noqa: E402

CASES = [(15.0, .93), (25.0, .93), (35.0, .93), (45.0, .93),
         (25.0, .92), (25.0, .94)]


def run(case):
    t, y = case
    r = simulate(Cycle(purity=y, T_feed=t + 273.15, P_waste=9.0e4,
                       P_ambient=9.0e4), halves=400)
    return (t, y, r.recovery, r.product, r.feed, r.energy, int(r.steady))


def run_air(flow):
    r = simulate(Cycle(purity=.93, T_feed=308.15, P_waste=9.0e4,
                       P_ambient=9.0e4, feed_flow=flow), halves=400)
    return (flow, r.recovery, r.product, r.feed, int(r.steady))


if __name__ == "__main__":
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(run, CASES))
        base = next(r[4] for r in rows if r[:2] == (35.0, .93))
        air = list(pool.map(run_air, (base, 0.9 * base)))
    with open(os.path.join(HERE, "expected", "sensitivity.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(["T", "y", "recovery", "product", "feed", "energy",
                      "steady"])
        out.writerows([[f"{x:.6g}" for x in r] for r in rows])
    for r in rows:
        print(*(round(float(x), 5) for x in r))
    with open(os.path.join(HERE, "expected", "air.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(["valve_flow", "recovery", "product", "feed", "steady"])
        out.writerows([[f"{x:.6g}" for x in r] for r in air])
    print(*air, sep="\n")
