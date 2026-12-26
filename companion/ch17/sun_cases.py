"""Chapter 17, lessons g and h: the simulator against Sun et al. 2023, and
what happens when one constant is calibrated with that experiment.

    python companion/ch17/sun_cases.py            (about an hour)

The experiment and the way the purge valve is set are those of
companion/psa/validate_sun.py; every run goes on until the test of
steadiness there is met. New here: other values of the unknown
constants, a least-squares fit, a test with points that were not used,
and the hospital bed computed with each calibrated constant.
"""
import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from psa.cycle import purity_of, simulate               # noqa: E402
from psa.parameters import O2, Bed, Cycle, Sorbent             # noqa: E402
from psa.validate_sun import MEASURED, experiment, settle      # noqa: E402

Y_FEED = 0.21                                 # the paper's feed
QP = np.array([m[0] for m in MEASURED])
Y = np.array([m[1] for m in MEASURED])
FEED = np.array([q * y / r / Y_FEED for q, y, r in MEASURED])
FIT = [1, 3, 5]                               # points used for the fit
TEST = [0, 2, 4, 6]                           # points kept for the test


def change(cy, name, x):
    """The cycle with one constant multiplied by x."""
    s, b = cy.sorbent, cy.bed
    if name == "none":
        return cy
    if name == "Pe":                          # less mixing if larger
        return dataclasses.replace(cy, bed=dataclasses.replace(
            b, peclet=b.peclet * x))
    if name == "rate":                        # pore diffusion of a pellet
        new = dataclasses.replace(s, tortuosity=s.tortuosity / x)
    elif name == "bO":                        # O2 and Ar held more strongly
        b0 = s.b0
        new = dataclasses.replace(s, b0=(b0[0], b0[1] * x, b0[2] * x))
    elif name == "qmax":
        new = dataclasses.replace(s, qmax=s.qmax * x)
    else:
        raise KeyError(name)
    return dataclasses.replace(cy, sorbent=new)


def small(job, cells=20):
    """Steady cycle of the small apparatus; purge set by the pressure.
    Purity and recovery in %, half cycles, stored part, steady or not."""
    feed, product, name, x = job
    pl, found = settle(change(experiment(feed, product), name, x), cells)
    log = pl.half()
    return (100 * purity_of(log),
            -100 * log["made"][O2] / log["feed"][O2],
            found["halves"], found["stored"], found["steady"])


def tests(results):
    """Runs, runs not steady, most half cycles, largest stored part."""
    halves, stored, steady = zip(*[r[2:5] for r in results])
    return np.array([len(halves), len(steady) - sum(steady),
                     max(halves), max(stored)], float)


def hospital(job):
    name, x = job
    cy = change(Cycle(purity=0.93), name, x)
    r = simulate(cy, halves=400)
    return r.product, r.recovery, r.steady


GRID = {"none": (1.0,),
        "Pe": (0.25, 0.35, 0.5, 0.7),
        "rate": (0.2, 0.3, 0.45, 0.7),
        "bO": (1.3, 1.8, 2.4, 3.0),
        "qmax": (0.7, 0.8, 0.9)}


# [start: fit]
def curve(runs, name):
    """Multipliers (rising) and the purities at the seven flows."""
    x = np.array(sorted([*GRID[name], 1.0]))
    y = [runs["none|1.0"] if v == 1 else runs[f"{name}|{v}"] for v in x]
    return x, np.array(y)


def predict(runs, name, m):
    """Purities at multiplier m, straight lines in ln(m)."""
    x, y = curve(runs, name)
    return np.array([np.interp(np.log(m), np.log(x), c) for c in y.T])


def fit(runs, name, points=FIT):
    """Multiplier with the least sum of squares over the fit points."""
    x, _ = curve(runs, name)
    m = np.exp(np.linspace(np.log(x[0]), np.log(x[-1]), 2001))
    sse = np.array([((predict(runs, name, v) - Y)[points]**2).sum()
                    for v in m])
    k = int(sse.argmin())
    return float(m[k]), m, sse
# [end: fit]


def main():
    store = os.path.join(HERE, "sun_cases.npz")
    with ProcessPoolExecutor(4) as pool:
        jobs = {(k, x): [pool.submit(small, (f, q, k, x))
                         for f, q in zip(FEED, QP)]
                for k in GRID for x in GRID[k]}
        runs = {f"{k}|{x}": np.array([j.result()[0] for j in v])
                for (k, x), v in jobs.items()}
        runs["steady"] = tests([j.result() for v in jobs.values()
                                for j in v])
        np.savez(store, **runs)
        names = [k for k in GRID if k != "none"]
        best = [1.0] + [round(fit(runs, k)[0], 3) for k in names]
        bed = list(pool.map(hospital, zip(["none", *names], best)))
    np.savez(store, **runs, names=np.array(["none", *names]),
             best=np.array(best), hospital=np.array(bed, float))


if __name__ == "__main__":
    main()
