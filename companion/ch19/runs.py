"""Chapter 19: every run of the simulator companion/psa that the chapter uses.

    python companion/ch19/runs.py            # about an hour of one processor
    python companion/ch19/runs.py loads      # forces on the grains, one run

All runs look for the product flow at which the product has 93 % O2, on the
fast grid (20 cells; companion/psa/expected/grid.txt gives its error). The
results go to expected/runs.json; choice.py turns them into tables.
"""
from __future__ import annotations

import json
import os
import sys

os.environ.setdefault("OMP_NUM_THREADS", "1")       # before numpy
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
from dataclasses import replace
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402
from ch19.sorbents import ATM, lithium, sodium  # noqa: E402
from psa import cycle as pc  # noqa: E402
from psa.parameters import MOLAR_MASS, Cycle, Sorbent  # noqa: E402
from psa.physics import ergun_mobility  # noqa: E402

CELLS = 20
OUT = os.path.join(HERE, "expected", "runs.json")
LOADS = os.path.join(HERE, "expected", "loads.json")


def sorbent(z, **change):
    """The zeolite of sorbents.py as the simulator wants it. Pellet and bed
    are those of the base case for both zeolites (assumption)."""
    b0 = (z.b0[0] / ATM, z.b0[1] / ATM, z.b0[1] / ATM)      # Ar as O2
    heat = (z.heat[0], z.heat[1], z.heat[1])
    return Sorbent(qmax=change.pop("qmax", z.qmax), b0=b0, heat=heat,
                   cp=z.cp, **change)


def aged(z, share):
    """The first `share` of the bed at the feed end takes up no gas."""
    one = np.ones(CELLS)
    one[:round(share * CELLS)] = 1e-3
    return z.qmax * np.concatenate([one, one[::-1]])


def jobs():
    li, na = lithium(), sodium()
    C = Cycle().C_purge
    out = {}
    out["li purge 1.0 t 33"] = Cycle(purity=0.93, sorbent=sorbent(li))
    for x, t in ((1.0, 33.0), (2.0, 33.0), (3.0, 33.0), (2.0, 20.0),
                 (2.0, 45.0), (1.0, 45.0), (1.0, 20.0), (0.5, 33.0)):
        out[f"na purge {x} t {t:.0f}"] = Cycle(
            purity=0.93, sorbent=sorbent(na), C_purge=x * C, t_ad=t)
    for x in (1.0, 2.0):
        out[f"li5 purge {x} t 33"] = Cycle(
            purity=0.93, C_purge=x * C, sorbent=sorbent(lithium(5.1)))
    for x in (2.0, 3.0):
        out[f"na2 purge {x} t 33"] = Cycle(
            purity=0.93, C_purge=x * C, sorbent=sorbent(sodium(2.13)))
    for d, t in ((0.6, 33), (1.0, 33), (2.2, 33), (3.0, 33),
                 (1.6, 18), (2.2, 18)):
        out[f"size {d} t {t}"] = Cycle(
            purity=0.93, t_ad=float(t), sorbent=sorbent(li, d_p=d / 1000))
    for x in (0.9, 0.8, 0.7):
        out[f"even {x}"] = Cycle(purity=0.93,
                                 sorbent=sorbent(li, qmax=x * li.qmax))
    for x in (0.1, 0.2, 0.3):
        out[f"layer {1 - x:.1f}"] = Cycle(
            purity=0.93, sorbent=sorbent(li, qmax=aged(li, x)))
    for x in (1.0, 0.9, 0.8, 0.7):
        out[f"fixed {x}"] = Cycle(product_flow=1.75,
                                  sorbent=sorbent(li, qmax=x * li.qmax))
    # the same three beds without heat: b of 25 C at every temperature
    warm = dict(b0=tuple(li.b(i, 298.15) / ATM for i in (0, 1, 1)),
                heat=(1.0, 1.0, 1.0))
    for name, q in (("new", li.qmax), ("even 0.8", 0.8 * li.qmax),
                    ("layer 0.8", aged(li, 0.2))):
        out["iso " + name] = Cycle(purity=0.93, sorbent=replace(
            sorbent(li, qmax=q), **warm))
    return out


class Watched(pc.Plant):
    """Keeps the largest stress at the bottom and the largest upward
    gradient. The gradient is taken twice: from the pressures of two cells
    (an error of one time step in them is large beside it) and from Ergun
    with the velocity between them, which does not have that error."""
    worst = (0.0, "", 0.0, 0.0)
    lift = (-1e9, "", 0.0, 0.0)                   # from the pressures
    drag = (-1e9, "", 0.0, 0.0)                   # from Ergun
    top = -1e9                                    # Ergun, equalise only

    def run_step(self, step, seconds, log, trace=None):
        self.step = step
        super().run_step(step, seconds, log, trace)

    def watch(self, log, trace):
        super().watch(log, trace)
        N, dz = self.N, self.col.dz
        P = self.col.P
        w = self.col.rho_b * constant("standard_gravity")
        c, s, b = self.col, self.cy.sorbent, self.cy.bed
        if log["t"] > 0.05:                       # flow of the old step gone
            ct, rho = c.c.sum(0), MOLAR_MASS @ c.c
            for bed, side in (("A", slice(0, N)),
                              ("B", slice(2 * N - 1, N - 1, -1))):
                J = c.J[:N - 1] if bed == "A" else -c.J[N:][::-1]
                u = 2 * J / (ct[side][1:] + ct[side][:-1])
                g = u / ergun_mobility(s, b, np.abs(u), c.T[side][1:],
                                       rho[side][1:])
                i = int(g.argmax())
                if g[i] > self.drag[0]:
                    self.drag = (float(g[i]), f"{self.step} {bed}",
                                 (i + 1) * dz, log["t"])
                if self.step == "equalise":
                    self.top = max(self.top, float(g[i]))
        for bed, p in (("A", P[:N]), ("B", P[N:][::-1])):
            slope = np.diff(p) / dz                 # > 0: gas pushes down
            stress = w * N * dz + p[-1] - p[0]
            if stress > self.worst[0]:
                self.worst = (stress, f"{self.step} {bed}", slope.max(),
                              log["t"])
            if -slope.min() > self.lift[0]:
                self.lift = (-slope.min(), f"{self.step} {bed}", w, log["t"])


def load_case(job):
    cells, dt = job
    r = pc.simulate(Cycle(purity=0.93), cells)
    pl = Watched(r.cycle, cells, dt_max=dt)
    pl.set_state(r.state)
    pl.half([])
    return dict(cells=cells, dt=dt, stress=pl.worst, lift=pl.lift,
                drag=pl.drag, top=pl.top,
                own=pl.col.rho_b * constant("standard_gravity"))


def loads():
    """Base case, one steady half cycle, forces on the grains. The first
    entry is used; the others show what the time step and the grid change."""
    jobs = [(20, 0.002), (40, 0.002), (20, 0.01), (20, 0.1)]
    with ProcessPoolExecutor(4) as pool:
        return list(pool.map(load_case, jobs))


def one(job):
    name, cy = job
    r = pc.simulate(cy, halves=900)
    return name, dict(purity=float(r.purity), recovery=r.recovery,
                      product=r.product, bed=r.bed_size, energy=r.energy,
                      air=r.air_ratio, steady=bool(r.steady),
                      drift=float(r.T_drift), up=r.u_up, down=r.u_down)


def main():
    have = {}
    if os.path.exists(OUT):
        with open(OUT) as fh:
            have = json.load(fh)
    todo = [(k, v) for k, v in jobs().items() if k not in have]
    with ProcessPoolExecutor(int(os.environ.get("JOBS", 6))) as pool:
        for f in as_completed([pool.submit(one, j) for j in todo]):
            name, res = f.result()
            have[name] = {k: v if isinstance(v, bool) else float(v)
                          for k, v in res.items()}
            print(name, {k: round(float(v), 3) for k, v in res.items()},
                  flush=True)
            with open(OUT, "w", newline="\n") as fh:
                json.dump(have, fh, indent=1)


if __name__ == "__main__":
    if "loads" in sys.argv:                       # forces, one run
        with open(LOADS, "w", newline="\n") as fh:
            json.dump(loads(), fh, indent=1)
    else:
        main()
