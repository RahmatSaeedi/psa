"""Appendix B: the slow part. Every simulator run that the appendix quotes.

    python companion/app_b/runs.py             all groups (about an hour of
                                               processor time; use many cores)
    python companion/app_b/runs.py grid cold   only these groups

Results go to expected/runs.json (one record per run) and the history of a
run to expected/history_<name>.csv. guide.py reads them and makes every
number, table and curve of the appendix in seconds.
"""
from __future__ import annotations

import csv
import dataclasses
import json
import math
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402

import numpy as np  # noqa: E402
from psa import Bed, Cycle, Sorbent, pressure_at_altitude, simulate  # noqa: E402
from psa import cycle as psa_cycle  # noqa: E402
from psa import physics as ph  # noqa: E402
from psa.parameters import MOL_PER_NM3, MOLAR_MASS  # noqa: E402

EXPECTED = os.path.join(HERE, "expected")
JSON = os.path.join(EXPECTED, "runs.json")
P_SITE = pressure_at_altitude(constant("elevation_herat"))
VALVES = ("C_feed", "C_waste", "C_product", "C_purge", "C_eq")
BASE = Cycle()


# [start: own]
def valves(factor):
    """The five valves of the base case, all multiplied by one factor."""
    return {name: factor * getattr(BASE, name) for name in VALVES}


def own_case(length=1.5, factor=None, **change):
    """Two vessels of 0.6 m in Herat; valves grow with the bed length."""
    factor = length / BASE.bed.length if factor is None else factor
    inputs = dict(bed=Bed(length=length, diameter=0.6), P_feed=5.5e5,
                  P_waste=P_SITE, P_ambient=P_SITE, purity=0.93,
                  **valves(factor))
    return Cycle(**{**inputs, **change})
# [end: own]


def sorbent(**k):
    return dict(sorbent=dataclasses.replace(Sorbent(), **k))


def bed(**k):
    return dict(bed=dataclasses.replace(own_case().bed, **k))


def tall(length, **sizes):
    """The base valves on a longer bed, except the ones named."""
    return own_case(length=length, factor=1.0, **sizes)


GROWN = valves(2.5 / BASE.bed.length)
S = Sorbent()
B_N, B_O = S.b0[0], S.b0[1]
RATIO = 5.1          # selectivity of another sample measured with a mixture (Ch 9)
T23 = 296.15


def oxygen_b0(selectivity):
    """b0 of O2 (and Ar) that gives this ratio of b at 23 C."""
    r = constant("gas_constant")
    return B_N * math.exp((S.heat[0] - S.heat[1]) / (r * T23)) / selectivity


# input: (low value, high value) of the study, as changes of the own case
STUDY = {
    "d_p": (sorbent(d_p=1.4e-3), sorbent(d_p=1.8e-3)),
    "pore_radius": (sorbent(pore_radius=0.65e-7), sorbent(pore_radius=2.35e-7)),
    "qmax": (sorbent(qmax=S.qmax * 0.94), sorbent(qmax=S.qmax * 1.06)),
    "b_N": (sorbent(b0=(B_N * 0.95, B_O, B_O)), sorbent(b0=(B_N * 1.05, B_O, B_O))),
    "eps_b": (bed(eps_b=0.37), bed(eps_b=0.41)),
    "peclet": (bed(peclet=0.75), bed(peclet=3.25)),
}
SCENARIO = {
    "selectivity": sorbent(b0=(B_N, oxygen_b0(RATIO), oxygen_b0(RATIO))),
    "feed 15 C": dict(T_feed=288.15), "feed 40 C": dict(T_feed=313.15),
    "wall 5": bed(wall_h=5.0), "purity 0.90": dict(purity=0.90),
    "purity 0.95": dict(purity=0.95),
}


def groups():
    """group -> {name: (cycle, options of simulate)}"""
    own = own_case()
    out = {
        "first": {
            "base": (Cycle(purity=0.93), {}),
            "echo": (own_case(factor=1.0, purity=None), dict(halves=400)),
            "echo base": (Cycle(), dict(halves=400)),
            "own default valves": (own_case(factor=1.0), dict(halves=400)),
            "own": (own, dict(halves=400)),
            "own slow": (own_case(factor=1.0, t_eq=3 * 1.25, t_pr=7 * 1.25,
                                  t_ad=33 * 1.25), dict(halves=400)),
            "own 2.5 m": (own_case(length=2.5), dict(halves=400)),
            "base long": (Cycle(purity=0.93, bed=Bed(length=1.5),
                                **valves(1.25)), dict(halves=400)),
        },
        "grid": {f"own {n} cells": (own, dict(cells=n, halves=400))
                 for n in (15, 30, 40, 60)},
        "cold": {
            "cold plain": (own, dict(cold=True, leap=0, halves=600)),
            "cold leap": (own, dict(cold=True, halves=1500)),
            "stored plain": (own, dict(leap=0, halves=600)),
        },
        "study": {f"{k} {side}": (own_case(**v), dict(halves=400))
                  for k, pair in STUDY.items()
                  for side, v in zip(("low", "high"), pair)},
        "scenario": {k: (own_case(**v), dict(halves=400))
                     for k, v in SCENARIO.items()},
        "length": {**{f"L {x} grown": (own_case(length=x), dict(halves=600))
                      for x in (0.8, 1.2, 2.0, 3.5)},
                   **{f"L {x} fixed": (own_case(length=x, factor=1.0),
                                       dict(halves=600))
                      for x in (0.8, 2.0, 2.5, 3.5)}},
        # which valve holds a long bed back? one or two valves grow with 2.5 m
        "one valve": {
            "L 2.5 feed grown": (tall(2.5, C_feed=GROWN["C_feed"]), dict(halves=800)),
            "L 2.5 waste grown": (tall(2.5, C_waste=GROWN["C_waste"]), dict(halves=800)),
            "L 2.5 both grown": (tall(2.5, C_feed=GROWN["C_feed"],
                                      C_waste=GROWN["C_waste"]), dict(halves=800))},
        # is it the friction of the gas that spoils the rule at 3.5 m?
        "friction": {"L 3.5 grown, friction 5 %": (own_case(
            length=3.5, bed=Bed(length=3.5, diameter=0.6, ergun=0.05)),
            dict(halves=600))},
        "refused": {"purity 0.96": (own_case(purity=0.96), dict(halves=200))},
    }
    return out


def record(r):
    cy = r.cycle
    flow = r.product * cy.bed.area * 3600 / MOL_PER_NM3
    return dict(
        purity=r.purity, argon=r.Ar, recovery=r.recovery, product=r.product,
        nm3h=flow, feed=r.feed, air_ratio=r.air_ratio, bed_size=r.bed_size,
        productivity=r.productivity, energy=r.energy, P_high=r.P_high,
        P_low=r.P_low, T_min=r.T_min, T_max=r.T_max, u_up=r.u_up,
        u_down=r.u_down, purge_ratio=r.purge_ratio, T_drift=r.T_drift,
        stored=float(abs(r.stored).max()), closure=float(abs(r.closure).max()),
        halves=r.halves, steady=bool(r.steady), seconds=round(r.seconds),
        P_equal=float(r.trace[len(r.trace) // 2 - 1, 1]))


def one(job):
    name, cy, options = job
    r = simulate(cy, **options)
    if options.get("cold") or name in ("stored plain", "own"):
        path = os.path.join(EXPECTED, "history_%s.csv" % name.replace(" ", "_"))
        with open(path, "w", newline="\n", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(("n", "purity", "recovery", "T_mean", "flow"))
            w.writerows([int(h[0])] + ["%.6g" % v for v in h[1:]] for h in r.history)
    return name, record(r)


# ---- does the upward gas lift the bed? (Ch 6) ------------------------------
SETTLE = 0.1            # s after a valve moves: the flow of the last step


class Watched(psa_cycle.Plant):
    """The plant of the simulator, with a feed valve that may open in two
    stages, and with an eye on the upward velocity over the velocity that
    lifts the bed at the same place and moment."""
    small, full_at, seen = 1.0, 0.0, None

    def ports(self, step):
        feeds, wastes, products = super().ports(step)
        if step != "equalise":
            self.valve, self.open = feeds[-1], feeds[-1].C
            if self.col.P[:self.N].mean() < self.full_at:
                self.valve.C = self.open * self.small
        return feeds, wastes, products

    def run_step(self, step, *a, **k):
        self.now, self.began = step, None
        if self.seen is not None:
            self.seen[step] = 0.0
        super().run_step(step, *a, **k)

    def watch(self, log, trace):
        super().watch(log, trace)
        c, n, s, bed = self.col, self.N, self.cy.sorbent, self.cy.bed
        if self.now != "equalise" and c.P[:n].mean() >= self.full_at:
            self.valve.C = self.open
        if self.seen is None:
            return
        self.began = log["t"] if self.began is None else self.began
        if log["t"] - self.began < SETTLE:
            return
        ct = c.c.sum(0)
        rho = MOLAR_MASS @ c.c
        up = np.append(c.J[:n - 1], -c.J[n:])       # faces inside the beds
        cell = np.r_[1:n, n:2 * n - 1]              # the cell above each face
        r, t = rho[cell], c.T[cell]
        a = 1 / ph.ergun_mobility(s, bed, 0.0, t, r)
        b = 1.75 * r * (1 - bed.eps_b) / (bed.eps_b**3 * s.d_p)
        w = (1 - bed.eps_b) * (s.pellet_density - r) * constant("standard_gravity")
        lift = (np.sqrt(a * a + 4 * b * w) - a) / (2 * b)
        self.seen[self.now] = max(self.seen[self.now],
                                  float((up / ct[cell] / lift).max()))


SMALL = 3.4e-5 / 6.25e-5          # first opening of the feed valve / full one
SOFT = dict(C_eq=4.5e-5, t_ad=31.0, t_eq=5.0)
# name: (cycle, first opening / full, bed pressure in Pa for the full opening)
LIFT = {
    "lift one stage": (own_case(), 1.0, 0.0),
    "lift two stages": (own_case(), SMALL, 4.0e5),
    "lift late": (own_case(), SMALL, 4.6e5),       # never reached: stays small
    "lift gentle": (own_case(**SOFT), SMALL, 4.0e5),
    "lift gentle 40": (own_case(**SOFT), SMALL, 4.0e5),
    "lift 2.5 m": (own_case(length=2.5), 1.0, 0.0),
}


def watched(cy, small=1.0, full_at=0.0, cells=20):
    """The steady cycle with a feed valve that opens to `small` of its size
    and fully at the bed pressure `full_at` (Pa); then one half cycle in which
    the ratio is watched. Returns (result, {step: largest ratio})."""
    usual, psa_cycle.Plant = psa_cycle.Plant, Watched
    Watched.small, Watched.full_at = small, full_at
    try:
        r = simulate(cy, halves=400)
        if cells > 20:                       # the fine grid from there
            r = simulate(cy, cells=cells, halves=900, state=r.state)
        plant = Watched(cy, cells)
        plant.seen = {}
        plant.set_state(r.state)
        plant.half([])
    finally:
        psa_cycle.Plant = usual
    return r, plant.seen


def lifted(name):
    r, seen = watched(*LIFT[name], cells=40 if name.endswith(" 40") else 20)
    return name, dict(record(r), lift=seen, P_open=float(r.trace[0][1]))


def sun(job):
    """The published experiment (Ch 17): feed 16 L/min, other product flows.
    Every run goes on until the test of steadiness in validate_sun.py is met."""
    from psa import validate_sun as v
    name, product, change, *plain_run = job  # True: no moves of the temperature
    plain = v.experiment

    def experiment(**k):
        cy = plain(**k)
        return dataclasses.replace(cy, sorbent=dataclasses.replace(
            cy.sorbent, **(change or {})))
    v.experiment = experiment
    try:
        out = v.run(dict(feed=16.0, product=product), jump=not plain_run)
    finally:
        v.experiment = plain
    return name, {k: float(out[k]) for k in ("purity", "recovery", "stored", "P",
                                             "halves", "steady")}


def main(names):
    os.makedirs(EXPECTED, exist_ok=True)
    todo = groups()
    names = names or [*todo, "sun", "lift"]
    jobs = [(n, *j) for g in names if g in todo for n, j in todo[g].items()]
    lifts = [n for n in LIFT if "lift" in names or n in names]
    other = []
    if "sun" in names:
        flows = (1.2, 1.5, 1.6, 2.0, 2.2, 2.4, 2.6)
        weak = dict(b0=(B_N, oxygen_b0(RATIO), oxygen_b0(RATIO)))
        other = [(f"sun {q}", q, None) for q in flows]
        other += [(f"sun weak {q}", q, weak) for q in (0.8, 1.2, 1.6)]
        other += [("sun 1.6 plain", 1.6, None, True)]    # every half cycle computed
    with ProcessPoolExecutor(min(4, len(jobs) + len(other) + len(lifts))) as pool:
        work = [pool.submit(one, j) for j in jobs]
        work += [pool.submit(sun, j) for j in other]
        work += [pool.submit(lifted, n) for n in lifts]
        found = {}
        for w in work:
            name, rec = w.result()
            found[name] = rec
            print(name, {k: rec[k] for k in ("nm3h", "purity", "recovery",
                                             "halves", "steady") if k in rec},
                  flush=True)
            have = {}
            if os.path.exists(JSON):
                with open(JSON, encoding="utf-8") as fh:
                    have = json.load(fh)
            have.update(found)
            for q in (1.2, 1.5, 1.6):            # runs of an earlier version
                have.pop(f"sun {q} steady", None)
            with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
                json.dump(have, fh, indent=1, sort_keys=True)
                fh.write("\n")


if __name__ == "__main__":
    main(sys.argv[1:])
