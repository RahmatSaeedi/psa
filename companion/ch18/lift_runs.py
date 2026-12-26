"""Would the cycles of chapter 18 lift their beds?

    python companion/ch18/lift_runs.py           (minutes, after cycle_runs.py)

One half cycle of the steady state of each run is repeated. At every place
and moment the upward velocity is divided by the velocity that lifts the bed
there (pressure gradient of Ergun = weight of the grains, chapter 6). The
recorder is the one of chapter 22. The flow of the first 0.1 s after a valve
moves is left out. Result: expected/lift_runs.csv, largest ratio per step.
"""
from __future__ import annotations

import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import bookdata                                             # noqa: E402, F401
from ch18.cycle_runs import CASES, simulate                 # noqa: E402
from ch22.variants22 import TwoStage                        # noqa: E402
from psa.parameters import Cycle                            # noqa: E402

CSV = os.path.join(HERE, "expected", "lift_runs.csv")
NAMES = ("psa", "noeq_p3", "eq_2", "eq_4", "vpsa", "vpsa_noeq",
         "vpsa_low_0.3", "vpsa_low_0.6")


class Loads(TwoStage):
    small = 1.0                       # the feed valve opens fully at once


def one(name):
    cy = Cycle(purity=0.93, **CASES[name])
    r = simulate(cy, halves=440)
    pl = Loads(r.cycle, 20)
    pl.set_state(r.state)
    pl.seen = {}
    pl.half([])
    row = dict(name=name)
    for step in ("pressurise", "adsorb", "equalise"):
        s = pl.seen.get(step) or {}
        row[step] = f"{s.get('ratio', 0):.3f}"
        row["u_" + step] = f"{s.get('u', 0):.3f}"
        row["P_" + step] = f"{s.get('P', 0) / 1e5:.3f}"
    print(row, list(pl.seen), flush=True)
    return row


def main():
    with ProcessPoolExecutor(5) as pool:
        rows = list(pool.map(one, NAMES))
    with open(CSV, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
