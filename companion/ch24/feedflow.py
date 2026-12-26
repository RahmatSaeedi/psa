"""Feed flow of the simulated plant during one cycle, for the receiver lesson.

    python companion/ch24/feedflow.py          (about ten seconds)

Uses companion/psa (base case, 20 cells). Writes diagrams/data/ch24-feed.csv:
time (s), flow into the beds / mean flow, and the running surplus in seconds of mean flow.
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT  # noqa: E402
from psa.cycle import FAST, Plant, load_start  # noqa: E402
from psa.parameters import Cycle  # noqa: E402

PATH = os.path.join(ROOT, "diagrams", "data", "ch24-feed.csv")


class Metered(Plant):
    """The plant of chapter 17 with a flow meter on the feed valves."""
    meter: list = []
    base = 0.0

    def ports(self, step):
        out = super().ports(step)
        self.open = out[0]
        return out

    def run_step(self, step, seconds, log, trace=None):
        super().run_step(step, seconds, log, trace)
        self.base += sum(p.moles.sum() for p in self.open)

    def watch(self, log, trace):
        super().watch(log, trace)
        if trace is not None:
            self.meter.append((log["t"], self.base + sum(p.moles.sum() for p in self.open)))


def profile():
    pl = Metered(Cycle(purity=0.93), FAST)
    pl.set_state(load_start(FAST), Cycle())
    for _ in range(4):
        pl.half()
        pl.exchange()
    pl.meter, pl.base = [], 0.0
    pl.half([])
    t = np.array([0.0] + [m[0] for m in pl.meter])
    n = np.array([0.0] + [m[1] for m in pl.meter])
    grid = np.arange(0, t[-1] + 1e-6, 0.5)
    fed = np.interp(grid, t, n)
    mean = fed[-1] / grid[-1]
    return grid, np.diff(fed) / 0.5 / mean, mean


def main():
    grid, flow, mean = profile()
    lines = ["t,flow,surplus"]
    level = 0.0
    for a, f in zip(grid, flow):
        lines.append(f"{a:.2f},{f:.4f},{level:.4f}")
        level += (1 - f) * 0.5
    lines.append(f"{grid[-1]:.2f},{flow[-1]:.4f},{level:.4f}")
    with open(PATH, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"mean feed {mean:.3f} mol/(s m2); peak / mean {flow.max():.3f}")


if __name__ == "__main__":
    main()
