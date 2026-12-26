"""The simulator against a published experiment: Sun et al. 2023.

    python companion/psa/validate_sun.py          (some ten minutes)

Fourteen runs with steps of milliseconds, each continued until the cycle
is steady. The heat of these small beds leaves through the wall with a
time constant of some 45 half cycles, so that 90 half cycles from a cold
start, as in the first version of this program, are too few.

Four small beds (40 g of LiLSX beads of 0.45 mm in each, 26 mm wide and
120 mm long) work in two pairs, with a cycle of 6 s, between 248 and
102 kPa. The paper gives the isotherm, the steps, the feed, the product
flow, the purity and the recovery. It does not give the purge. So here
the purge valve is set until the highest pressure is the measured
248 kPa; no number is fitted to a measured purity.
"""
from __future__ import annotations

import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
from bookdata import write_output                              # noqa: E402
from psa.cycle import Plant, purity_of                         # noqa: E402
from psa.parameters import (AR, O2, P_ATM, R, Bed, Cycle,  # noqa: E402
                            Sorbent)

# Fig. 2(b), read from the plot by eye: +-0.2 points of purity, +-0.2 of
# recovery. Columns: product L/min, purity %, recovery %.
MEASURED = [(0.8, 93.6, 28.4), (1.0, 93.3, 30.2), (1.2, 92.6, 31.4),
            (1.4, 91.8, 33.2), (1.6, 91.0, 34.4), (1.8, 89.5, 35.3),
            (2.0, 86.8, 35.9)]
P_HIGH = 2.48e5                          # Pa, measured
AREA = np.pi / 4 * 0.026**2              # m2
LITRE = 1e-3 / 60 * P_ATM / (R * 298.15) / AREA / 2    # L/min of four
#   beds at 25 C and 1 atm -> mol/(s m2) of one bed, for one pair


def experiment(feed, product, peclet=0.75, wall_h=50.0, d_p=0.45e-3):
    """The cycle of the paper for one pair of beds (flows in L/min)."""
    return Cycle(
        sorbent=Sorbent(d_p=d_p),
        bed=Bed(length=0.12, diameter=0.026, peclet=peclet, wall_h=wall_h),
        t_pr=0.5, t_ad=2.0, t_eq=0.5, eq_at_feed_end=True,
        P_feed=P_HIGH, P_waste=1.02e5,
        feed_flow=feed * LITRE * 3.0 / 2.5,      # it flows 2.5 s of 3 s
        product_flow=product * LITRE,
        C_waste=5e-4, C_eq=5e-4, C_product=1e-4, C_purge=1.1e-5)


# Steady means: in the last cycle (two half cycles) no gas is stored above
# STORED (part of the feed); over ten half cycles the purity moves less
# than MOVED (points of %) and no temperature more than WARMED (K); the
# highest pressure is within 0.1 % of the measured one.
STORED, MOVED, WARMED = 5e-5, 2e-3, 0.02


def settle(cy, cells=20, most=1500, jump=True):
    """Half cycles until the cycle is steady, the purge valve set for the
    pressure 248 kPa. After each 20 half cycles the temperature profile is
    moved to the end of its approach, when that approach is one decaying
    pattern (ratio r of two successive changes); the test needs 20 half
    cycles without a move. Returns the plant and what the test found."""
    pl = Plant(cy, cells, dt_max=0.02)
    temps, y, stored, moved = [pl.col.T.copy()], [], [], 0
    for n in range(1, most + 1):
        log = pl.half()
        pl.exchange()
        if n > 4:
            size = pl.cy.C_purge * (log["high"][1] / P_HIGH)**0.7
            pl.cy = dataclasses.replace(pl.cy, C_purge=size)
        temps = (temps + [pl.col.T.copy()])[-21:]
        y.append(100 * purity_of(log))
        stored.append(log["stored"] / log["feed"].sum())
        if n % 10 or n - moved < 20:
            continue
        d1, d2 = temps[10] - temps[0], temps[20] - temps[10]
        cycle = (stored[-1] + stored[-2]) / 2
        found = dict(halves=n, stored=np.abs(cycle).max(),
                     moved=abs(y[-1] - y[-11]), warmed=np.abs(d2).max())
        found["steady"] = bool(
            found["stored"] < STORED and found["moved"] < MOVED
            and found["warmed"] < WARMED
            and abs(log["high"][1] / P_HIGH - 1) < 1e-3)
        if found["steady"]:
            break
        r = d2 @ d1 / (d1 @ d1)
        if jump and 0 < r < 0.95 and (
                np.linalg.norm(d2 - r * d1) < 0.3 * np.linalg.norm(d2)):
            pl.retune(pl.col.c * R * pl.col.T,
                      pl.col.T + np.clip(d2 * r / (1 - r), -4, 4))
            temps, moved = [pl.col.T.copy()], n
    return pl, found


def run(job, cells=20, most=1500, jump=True):
    """Steady cycle of the small apparatus for one pair of flows."""
    pl, found = settle(experiment(**job), cells, most, jump)
    trace = []
    log = pl.half(trace)
    made, fed = -log["made"], log["feed"]
    return dict(purity=100 * purity_of(log), Ar=100 * made[AR] / made.sum(),
                recovery=100 * made[O2] / fed[O2], P=log["high"][1] / 1e3,
                P_eq=trace[-1][1] / 1e3, T=(log["low"][0], log["high"][0]),
                purge=log["purge"] / fed.sum(), **found)


def main():
    y_air = 0.21                              # the paper's feed
    jobs = [dict(feed=16.0, product=1.2)]
    for qp, y, rec in MEASURED:               # feed that the paper's own
        jobs.append(dict(product=qp,          # purity and recovery imply
                         feed=qp * y / rec / y_air))
    base = jobs[0]
    others = [("Pe = 2 (less mixing)", dict(base, peclet=2.0)),
              ("Pe = 0.4 (more)", dict(base, peclet=0.4)),
              ("no heat to the wall", dict(base, wall_h=0.0)),
              ("wall 150 W/(m2 K)", dict(base, wall_h=150.0)),
              ("feed 15 L/min", dict(base, feed=15.0)),
              ("feed 17 L/min", dict(base, feed=17.0))]
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(run, jobs + [j for _, j in others]))
    a = out[0]
    lines = [
        "Sun et al. 2023, Table 5: feed 16, product 1.2 L/min",
        "                 purity %  recovery %   P after eq.   T min..max",
        "experiment          92.6      31.4        169 kPa        -",
        "their model 1       96.3      34.7        (pellet pores only)",
        "their model 3       93.2      32.4        (+ film, mixing)"
        "   290..308 K",
        f"this simulator     {a['purity']:5.1f}     {a['recovery']:5.1f}"
        f"      {a['P_eq']:5.0f} kPa      "
        f"{a['T'][0]:.0f}..{a['T'][1]:.0f} K",
        f"  Ar in the product {a['Ar']:.1f} %, highest pressure"
        f" {a['P']:.0f} kPa,",
        f"  purge {100 * a['purge']:.1f} % of the feed (moles)",
        "",
        "Fig. 2(b): purity against product flow (feed from the paper's",
        "purity and recovery; purge from the pressure)",
        "product  feed   purity %            difference   this Ar %",
        " L/min   L/min  measured  computed"]
    diff = []
    for (qp, y, rec), job, r in zip(MEASURED, jobs[1:], out[1:]):
        diff.append(r["purity"] - y)
        lines.append(f"  {qp:.1f}    {job['feed']:5.1f}   {y:5.1f}    "
                     f"{r['purity']:5.1f}       {diff[-1]:+5.1f}"
                     f"        {r['Ar']:.1f}")
    lines += [
        f"mean difference {np.mean(diff):+.1f}, largest"
        f" {max(diff, key=abs):+.1f} points",
        "", "What the first case depends on",
        "                        purity %  recovery %"]
    for (name, _), r in zip(others, out[len(jobs):]):
        lines.append(f"{name:24s}{r['purity']:5.1f}    {r['recovery']:5.1f}")
    lines += [
        "", "Test of steadiness, each run",
        f"limits: stored {STORED:.0e} of the feed in a cycle; in ten",
        f"half cycles {MOVED} points of purity and {WARMED} K",
        "run                    half cycles  stored   points    K"
        "      steady"]
    names = ["Table 5"] + [f"product {m[0]}" for m in MEASURED]
    for name, r in zip(names + [n for n, _ in others], out):
        lines.append(f"{name:24s}{r['halves']:5d}     {r['stored']:.1e}"
                     f"  {r['moved']:.4f}  {r['warmed']:.4f}  {r['steady']}")
    write_output(__file__, "validate_sun", lines)


if __name__ == "__main__":
    main()
