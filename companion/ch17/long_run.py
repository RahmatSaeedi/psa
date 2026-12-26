"""Chapter 17, lesson c: thousands of half cycles without any shortcut.

    python companion/ch17/long_run.py       (half an hour, 3 processes)

Base case on the fast grid with a FIXED product flow, so that purity is a
result. Nothing is skipped and nothing is evened out: every half cycle is
computed. Three starts: a bed at the feed temperature, the same bed 25 K
hotter, and the stored steady state of the simulator. The states are kept
in long_run.npz; ch17_steady.py reads them.
"""
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from psa.cycle import FAST, Plant, load_start, purity_of       # noqa: E402
from psa.parameters import N2, O2, R, Cycle                    # noqa: E402

FLOW = 2.06            # mol/(s m2): the product flow of 93 % on this grid
HALVES = 1600
STORE = os.path.join(HERE, "long_run.npz")
PART = os.path.join(tempfile.gettempdir(), "ch17_long_{}.npz")


def start(kind):
    pl = Plant(Cycle(product_flow=FLOW), FAST)
    if kind == "stored":
        pl.set_state(load_start(FAST))
        pl.product_flow = FLOW
    if kind == "hot":
        c = pl.col
        pl.retune(c.c * R * c.T, c.T + 25.0)
    return pl


def run(kind, halves=HALVES):
    """Rows: purity, recovery, highest T, N2 held; and T of every cell."""
    pl = start(kind)
    row, T = [], []
    for n in range(1, halves + 1):
        log = pl.half()
        pl.exchange()
        row.append((purity_of(log), -log["made"][O2] / log["feed"][O2],
                    log["high"][0], pl.col.moles()[N2]))
        T.append(pl.col.T.copy())
        if n % 100 == 0:                  # a long run is worth a copy
            np.savez_compressed(PART.format(kind), row=np.array(row),
                                T=np.array(T, dtype=np.float32))
    return np.array(row), np.array(T, dtype=np.float32)


def main():
    kinds = ("cold", "hot", "stored")
    with ProcessPoolExecutor(3) as pool:
        out = dict(zip(kinds, pool.map(run, kinds)))
    keep = {}
    for k, (row, T) in out.items():
        keep[k + "_row"], keep[k + "_T"] = row, T
    np.savez_compressed(STORE, **keep)
    print("written", STORE)


if __name__ == "__main__":
    main()
