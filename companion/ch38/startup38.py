"""A cold start of the simulator, followed for twelve hours of plant time.

    python companion/ch38/startup38.py        (about an hour)

Every half cycle is computed (no leaps of the temperature). Both beds start
at 25 C, full of air at the waste pressure; the tank is full of air too. The
product flow is constant. Writes expected/startup.csv: time in h, purity of
the gas that leaves the beds, purity in the tank, mean temperature of the
beds and recovery, each averaged over one full cycle. A second file,
expected/profile.csv, keeps the temperature along the bed every half hour: it
shows why the mean temperature rises and then falls. The other programs of
chapter 38 read these files, so they stay fast.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from psa.cycle import FAST, Plant                                # noqa: E402
from psa.parameters import AIR, O2, Cycle, R                     # noqa: E402

FLOW = 2.06                 # mol/(s m2): 93 % when steady, fast grid
HOURS = 12.0


def cold_plant(flow=FLOW, cells=FAST):
    cy = Cycle(product_flow=flow)
    pl = Plant(cy, cells)
    pl.col.fill(np.full(2 * cells, float(cy.P_waste)), AIR, cy.T_feed)
    pl.tank = AIR * cy.P_waste * pl.V / (R * cy.T_feed)
    return pl


def follow(hours=HOURS, flow=FLOW, cells=FAST, show=False, profiles=None):
    """Rows (h, purity made, purity in tank, mean T in C, recovery).

    profiles: a list that receives (h, T of every cell from the feed end,
    mean of the two beds) every half hour."""
    pl = cold_plant(flow, cells)
    half = pl.cy.t_cycle / 2
    rows = []
    for n in range(1, int(hours * 3600 / pl.cy.t_cycle) + 1):
        made, fed = np.zeros(3), np.zeros(3)
        for _ in range(2):
            log = pl.half()
            pl.exchange()
            made -= log["made"]
            fed += log["feed"]
        rows.append((2 * n * half / 3600, made[O2] / made.sum(),
                     pl.tank[O2] / pl.tank.sum(),
                     pl.col.T.mean() - 273.15, made[O2] / fed[O2]))
        if profiles is not None and rows[-1][0] >= 0.5 * (len(profiles) + 1):
            T = pl.col.T - 273.15
            profiles.append((rows[-1][0],
                             *(0.5 * (T[:cells] + T[cells:][::-1]))))
        if show and n % 20 == 0:
            print(*(round(float(x), 4) for x in rows[-1]), flush=True)
    return rows


if __name__ == "__main__":
    along = []
    data = follow(show=True, profiles=along)
    with open(os.path.join(HERE, "expected", "startup.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(["h", "made", "tank", "T", "recovery"])
        out.writerows([[f"{x:.6g}" for x in r] for r in data])
    with open(os.path.join(HERE, "expected", "profile.csv"), "w",
              encoding="utf-8", newline="\n") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(["h"] + [f"c{i + 1}" for i in range(len(along[0]) - 1)])
        out.writerows([[f"{x:.5g}" for x in r] for r in along])
