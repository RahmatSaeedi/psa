"""Chapter 42, lesson j: purity after a leak starts, cycle by cycle, and after the
repair. No cycles are skipped, so the slow change of temperature is followed too.

    python companion/ch42/transient.py          (about 6 min of one processor)
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output                              # noqa: E402
from ch42.faulty_plant import (SPARE, Fault, FaultyPlant,      # noqa: E402
                               example, purity_of)
from ch42.hold import CASE                                 # noqa: E402
from ch42.signatures import KEYS, STATE, load                  # noqa: E402
from psa.parameters import O2, R, Cycle                           # noqa: E402

CSV = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data",
                   "ch42-transient.csv")


def follow(state, fault, cycles, t0, P_feed=6e5, warm=None):
    import dataclasses
    kept = np.load(STATE)
    pl = FaultyPlant(example(), fault, SPARE * load()["healthy"]["feed"])
    pl.set_state(state or tuple(kept[k] for k in KEYS), Cycle())
    pl.product_flow = pl.cy.product_flow
    pl.cy = dataclasses.replace(pl.cy, P_feed=P_feed)
    if warm is not None:              # only the temperatures of the zeolite change
        pl.retune(pl.col.c * R * pl.col.T, warm)
    rows = []
    for n in range(cycles):
        made = np.zeros(3)
        for _ in range(2):
            log = pl.half()
            made -= log["made"]
            pl.refill(log)
            pl.exchange()
        rows.append((t0 + (n + 1) * pl.cy.t_cycle / 60,
                     100 * pl.tank[O2] / pl.tank.sum(),
                     100 * made[O2] / made.sum(), pl.cy.P_feed / 1e5))
    return rows, pl


def main():
    leak = Fault(waste_leak=(CASE, 0.0))
    first, early = follow(None, leak, 16, 0.0)
    bad, pl = follow(early.state(), leak, 154, first[-1][0], early.cy.P_feed)
    bad = first + bad
    good, _ = follow(pl.state(), Fault(), 80, bad[-1][0], pl.cy.P_feed)
    with open(CSV, "w", newline="\n") as fh:
        fh.write("t,y,ybeds,P\n")
        for r in bad + good:
            fh.write(",".join(f"{v:.4f}" for v in r) + "\n")
    lines = [f"leak of {100 * CASE:g} % of the waste valve of bed 1 starts at t = 0,"
             f" repaired at {bad[-1][0]:.0f} min", "t min   tank %   beds %   bar"]
    lines += [f"{t:6.1f} {y:8.2f} {yb:8.2f} {P:6.2f}"
              for t, y, yb, P in (bad + good)[::5]]
    # is the slow part the temperature? The end of the leak, but with the
    # temperatures the beds had 23 minutes after its start
    back, _ = follow(pl.state(), leak, 16, 0.0, pl.cy.P_feed, early.col.T.copy())
    same, _ = follow(pl.state(), leak, 16, 0.0, pl.cy.P_feed)
    change = pl.col.T - early.col.T
    lines += ["", "bed temperature after 244 min minus that after 23 min:"
              f" {change.min():.1f} to {change.max():.1f} K",
              f"16 more cycles: temperatures kept {same[-1][1]:.2f} %, temperatures"
              f" of 23 min {back[-1][1]:.2f} %", f"(purity after 23 min {first[-1][1]:.2f} %)"]
    write_output(__file__, "transient", lines)


if __name__ == "__main__":
    main()
