"""Chapter 22: the simulator with other valves, heights, sites and zeolites.

    python companion/ch22/variants22.py        up to half an hour, 6 processes

Every line is one steady cycle of companion/psa on the fast grid (20 cells),
at the product purity asked for. One input changes at a time. Beside the
results of the simulator the program records, for every step, the largest
upward velocity divided by the velocity that lifts the bed at the same
place and moment (Ergun gradient = weight, Ch 6), where and when that
happens, the largest loss of pressure over the bed in both directions, and
the nitrogen that crosses between the beds.

The cycle is that of the project (design.process.PLAN: 7 + 32 + 4 s,
equalising valve 4.5e-5), not the base case of the simulator (7 + 33 + 3 s,
6e-5), which is one line of the table.

The feed valve of the design opens in two stages (design.process): a small
opening first, then fully when the bed has passed FULL_AT.
Results: expected/variants22.json and .txt. sizing22.py reads them.
"""
from __future__ import annotations

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402
from design.process import FEED_FULL_AT, FEED_START, PLAN  # noqa: E402
from psa import cycle as psa_cycle  # noqa: E402
from psa import physics as ph  # noqa: E402
from psa.cycle import FAST, Plant, simulate  # noqa: E402
from psa.parameters import MOLAR_MASS, N2, Bed, Sorbent  # noqa: E402

G0 = constant("standard_gravity")
BASE = replace(PLAN, purity=0.93)
SETTLE = 0.1            # s after a valve moves: the flow of the last step
VALVES = ("C_feed", "C_waste", "C_product", "C_purge", "C_eq")
HERAT, KABUL = 90093.0, 81590.0                       # Pa


def taller(length):
    """The same half cycle in a taller bed: every flow per m2 grows with
    the zeolite per m2, so every valve grows in the same ratio."""
    f = length / BASE.bed.length
    return dict(bed=Bed(length=length),
                **{v: getattr(BASE, v) * f for v in VALVES})


CASES = {
    "design": {},
    "one stage": dict(one_stage=True),
    "base equalising": dict(C_eq=6.0e-5, t_ad=33.0, t_eq=3.0),
    "eq valve small": dict(C_eq=2.0e-5, t_ad=31.0, t_eq=5.0),
    "height 0.9 m": taller(0.9),
    "height 1.6 m": taller(1.6),
    "height 2.0 m": taller(2.0),
    "feed 10 C": dict(T_feed=283.15),
    "feed 40 C": dict(T_feed=313.15),
    "Herat": dict(P_waste=HERAT, P_ambient=HERAT),
    "Kabul": dict(P_waste=KABUL, P_ambient=KABUL),
    "capacity 0.9": dict(sorbent=replace(Sorbent(),
                                         qmax=0.9 * Sorbent().qmax)),
    "purity 0.945": dict(purity=0.945),
    "purity 0.90": dict(purity=0.90),
}


class TwoStage(Plant):
    """The feed valve starts small and opens fully at FULL_AT."""
    small = FEED_START / BASE.C_feed
    seen = None                          # a dictionary: record the loads

    def ports(self, step):
        feeds, wastes, products = super().ports(step)
        if step != "equalise":
            self.valve, self.full = feeds[-1], feeds[-1].C
            if self.col.P[:self.N].mean() < FEED_FULL_AT:
                self.valve.C = self.full * self.small
        return feeds, wastes, products

    def run_step(self, step, *a, **k):
        self.now, self.began = step, None
        before = self.col.link_moles.copy()
        if self.seen is not None:
            self.seen[step] = dict(ratio=0.0, up=0.0, down=0.0)
        super().run_step(step, *a, **k)
        if self.seen is not None:         # N2 from bed A to B, mol/m2
            self.seen[step]["link"] = float(
                (self.col.link_moles - before)[N2])

    def watch(self, log, trace):
        super().watch(log, trace)
        if (self.now != "equalise"
                and self.col.P[:self.N].mean() > FEED_FULL_AT):
            self.valve.C = self.full
        if self.seen is None:
            return
        self.began = log["t"] if self.began is None else self.began
        if log["t"] - self.began < SETTLE:
            return
        see = self.seen[self.now]
        c, n, s, bed = self.col, self.N, self.cy.sorbent, self.cy.bed
        ct = c.c.sum(0)
        rho = MOLAR_MASS @ c.c
        P = c.P
        for side in (slice(0, n), slice(2 * n - 1, n - 1, -1)):
            r, t, flow = rho[side], c.T[side], ct[side]
            # flux upward (feed end to product end) between the cells
            J = c.J[:n - 1] if side.start == 0 else -c.J[n:][::-1]
            u = J / flow[1:]
            w = (1 - bed.eps_b) * (s.pellet_density - r[1:]) * G0
            a = 1 / ph.ergun_mobility(s, bed, 0.0, t[1:], r[1:])
            b = 1.75 * r[1:] * (1 - bed.eps_b) / (bed.eps_b**3 * s.d_p)
            umf = (np.sqrt(a * a + 4 * b * w) - a) / (2 * b)
            p = P[side]
            see["up"] = max(see["up"], float(p[0] - p[-1]))
            see["down"] = max(see["down"], float(p[-1] - p[0]))
            i = int((u / umf).argmax())
            if u[i] / umf[i] > see["ratio"]:
                see.update(ratio=float(u[i] / umf[i]), u=float(u[i]),
                           bed="B" if side.start else "A",
                           t=log["t"] - self.began,
                           height=(i + 1) / n * bed.length,
                           P=float(p[i + 1]), mean=float(p.mean()),
                           T=float(t[i + 1]))


def run(name):
    change = dict(CASES[name])
    TwoStage.small = 1.0 if change.pop("one_stage", False) else (
        FEED_START / BASE.C_feed)
    psa_cycle.Plant = TwoStage               # simulate() builds this plant
    cy = replace(BASE, **change)
    r = simulate(cy, halves=500)
    plant = TwoStage(cy, FAST)
    plant.seen = {}
    plant.set_state(r.state)
    plant.half([])
    out = {k: float(getattr(r, k)) for k in (
        "purity", "Ar", "recovery", "product", "feed", "bed_size", "energy",
        "P_high", "P_low", "T_max", "T_min", "u_up", "u_down")}
    out.update(case=name, steady=bool(r.steady), loads=plant.seen,
               start=float(r.trace[0][1]), equal=float(r.trace[0][2]),
               length=cy.bed.length)
    if name == "design":
        out["trace"] = r.trace[:: max(1, len(r.trace) // 90), :4].tolist()
        keep = {k: r.profiles[k] for k in ("adsorb A", "adsorb B")}
        out["profiles"] = {k: [p[0].tolist(), p[2][0].tolist(),
                               p[3].tolist()] for k, p in keep.items()}
    return out


def table(rows):
    lines = ["Simulator, 20 cells, half cycle 7 + 32 + 4 s, one change a "
             "line",
             "case               psi  prod.  feed  kg per   u / u_mf by step"
             "  dP down T max",
             "                     %   mol/(m2 s)   Nm3/h  press   ads    eq"
             "   kPa     C"]
    for r in rows:
        s = r["loads"]
        lines.append(
            f"{r['case']:18}{100 * r['recovery']:5.1f}{r['product']:6.3f}"
            f"{r['feed']:7.2f}{r['bed_size']:7.2f}"
            + "".join(f"{s[k]['ratio']:{w}.2f}" for k, w in (
                ("pressurise", 7), ("adsorb", 6), ("equalise", 6))) +
            f"{max(s[k]['down'] for k in s) / 1000:6.1f}"
            f"{r['T_max'] - 273.15:6.0f}{'' if r['steady'] else ' *'}")
    return lines + ["* temperatures still drift slowly"]


def main():
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(run, CASES))
    path = os.path.join(HERE, "expected", "variants22.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({r["case"]: r for r in rows}, fh, indent=1)
    write_output(__file__, "variants22", table(rows))


if __name__ == "__main__":
    main()
