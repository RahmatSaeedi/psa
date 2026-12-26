"""Chapter 42: what the stored runs do not keep, from one more cycle of the healthy
plant: loading swing along the bed, purge gas, pressure drop during the feed.

    python companion/ch42/one_more_cycle.py       (under a minute)
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output                    # noqa: E402
import numpy as np                                             # noqa: E402

from ch42 import diagnosis as d                                # noqa: E402
from ch42.faulty_plant import SPARE, Fault, FaultyPlant, example  # noqa: E402
from ch42.signatures import KEYS, STATE, load                  # noqa: E402
from psa.parameters import Cycle                               # noqa: E402


class Watched(FaultyPlant):
    """Keeps the pressure drop of the bed on feed after every time step."""
    drops = ()

    def watch(self, log, trace):
        super().watch(log, trace)
        c, N = self.col, self.N
        P = c.c.sum(0) * d.R * c.T
        self.drops = [*self.drops, (log["t"], (P[0] - P[N - 1]) / 1e5)]


def healthy():
    kept = np.load(STATE)
    c = example()
    pl = Watched(c, Fault(), SPARE * load()["healthy"]["feed"])
    pl.set_state(tuple(kept[k] for k in KEYS), Cycle())
    pl.product_flow, pl.cy = c.product_flow, c
    return pl


def main():
    pl = healthy()
    one = pl.half()
    pl.exchange()
    pl.drops = []
    two = pl.half()
    hot, cold = one["profiles"]["adsorb A"], two["profiles"]["adsorb B"]
    z, dq, dT = hot[0], hot[2] - cold[2], hot[3] - cold[3]
    formula = constant("lilsx_heat_capacity") * 1000 * dT / constant("lilsx_n2_heat")
    lines = ["swing of bed 1 between the end of adsorption and the end of the purge",
             "  z m   dT K   N2 mol/kg   O2 mol/kg   N2 from dT"]
    lines += [f"{z[k]:5.2f} {dT[k]:6.1f} {dq[0][k]:10.3f} {dq[1][k]:11.3f}"
              f" {formula[k]:12.3f}" for k in range(len(z))]
    waste = -(one["waste"].sum() + two["waste"].sum())
    purge = abs(one["purge"]) + abs(two["purge"])
    c = pl.cy
    lines += ["", f"waste per cycle {waste * c.bed.area:.1f} mol, purge gas"
              f" {purge * c.bed.area:.1f} mol = {100 * purge / waste:.0f} % of it"]
    t, drop = np.array(pl.drops).T
    on = (t > c.t_pr) & (t <= c.t_pr + c.t_ad)
    lines += ["pressure drop of the bed that takes feed (first to last cell), mbar",
              f"  largest while the pressure rises {1000 * drop[t <= c.t_pr].max():.1f};",
              f"  adsorption step: 1 s after its start"
              f" {1000 * np.interp(c.t_pr + 1, t, drop):.1f},",
              f"  mean over time {1000 * np.trapezoid(drop[on], t[on]) / np.ptp(t[on]):.1f},"
              f" end {1000 * drop[on][-1]:.1f}"]
    write_output(__file__, "one_more_cycle", lines)


if __name__ == "__main__":
    main()
