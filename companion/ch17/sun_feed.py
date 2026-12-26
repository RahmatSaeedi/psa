"""Chapter 17, lessons g and h: how much of the comparison with Sun et al.
2023 depends on the feed that the experiment had.

    python companion/ch17/sun_feed.py             (more than an hour)

Under its Figure 2 the paper states 16 L/min for every point. Its own
recoveries do not fit that flow. sun_cases.py uses the feed that purity
and recovery imply; here
(1) every run of sun_cases.py again with 16 L/min, and the fits;
(2) the product flow at the measured purity with the SAME air, for the
    feeds that purity and recovery imply;
(3) the case of Table 5 with the feed at 37 C (as in the paper), and with
    air of 21 % O2 and 79 % N2 (the paper's model has no argon).
Results are kept in sun_feed.npz; ch17_validation.py reads them.
"""
import dataclasses
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
import bookdata                                       # noqa: E402,F401
import numpy as np                                             # noqa: E402

import sun_cases as sun                                        # noqa: E402
from psa.cycle import purity_of                                # noqa: E402
from psa.parameters import O2                                  # noqa: E402
from psa.validate_sun import settle                            # noqa: E402

STATED = 16.0                                  # L/min, caption of Fig. 2
MORE = (1.0, 1.15, 1.3, 1.45, 1.6, 1.75)       # times the measured product
SAME_AIR = (1, 2, 3, 4)                        # points 93.3 to 91.0 %
SPECIAL = {"37 C": dict(T_feed=310.15), "no argon": dict(
    y_feed=(0.79, 0.21, 0.0)), "as stored": {}}


def special(name):
    """Feed 16, product 1.2 L/min with something of the gas changed."""
    cy = dataclasses.replace(sun.experiment(STATED, 1.2), **SPECIAL[name])
    pl, found = settle(cy)
    log = pl.half()
    made = -log["made"]
    return (100 * purity_of(log), 100 * made[O2] / log["feed"][O2],
            found["halves"], found["stored"], found["steady"],
            *(100 * made / made.sum()))


def main():
    store = os.path.join(HERE, "sun_feed.npz")
    out = {}
    with ProcessPoolExecutor(4) as pool:
        grid = {f"{k}|{x}": [pool.submit(sun.small, (STATED, q, k, x))
                             for q in sun.QP]
                for k in sun.GRID for x in sun.GRID[k]}
        air = {k: [pool.submit(sun.small, (sun.FEED[k], sun.QP[k] * m,
                                           "none", 1.0)) for m in MORE]
               for k in SAME_AIR}
        extra = {k: pool.submit(special, k) for k in SPECIAL}
        for k, v in grid.items():
            out[k] = np.array([j.result()[0] for j in v])
        for k, v in air.items():
            out[f"air|{k}"] = np.array([j.result()[0] for j in v])
        for k, v in extra.items():
            r = v.result()
            out[f"special|{k}"] = np.array(r[:2] + r[5:])
        out["steady"] = sun.tests(
            [j.result() for v in [*grid.values(), *air.values(),
                                  extra.values()] for j in v])
        np.savez(store, **out)
        names = [k for k in sun.GRID if k != "none"]
        best = [1.0] + [round(sun.fit(out, k)[0], 3) for k in names]
        bed = list(pool.map(sun.hospital, zip(["none", *names], best)))
    np.savez(store, **out, names=np.array(["none", *names]),
             best=np.array(best), hospital=np.array(bed, float))


if __name__ == "__main__":
    main()
