"""The slow part of chapter 18: twenty-odd cycles in companion/psa.

    python companion/ch18/cycle_runs.py          (only cases not in the file)
    python companion/ch18/cycle_runs.py --all    (20 to 60 minutes)

Every run changes a few inputs of the base case and looks for the product
flow at which the product again has 93 % O2 (20 cells per bed). The result
is expected/cycle_runs.csv; the other programs of the chapter only read it.
One extra half cycle of each steady run is followed closely, to know at
which bed pressure the waste gas leaves: a vacuum pump that sucks at the
pressure of the bed does less work than one that holds the lowest pressure.
"""
from __future__ import annotations

import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from psa.cycle import Plant, simulate                       # noqa: E402
from psa.parameters import R, Cycle                         # noqa: E402

CSV = os.path.join(HERE, "expected", "cycle_runs.csv")
BAR = 1e5
VPSA = dict(P_feed=1.5 * BAR, P_waste=0.4 * BAR, C_feed=2.5e-4, C_waste=5e-4,
            C_purge=4e-6, C_eq=1.5e-4, C_product=2e-4, P_extra=0.1 * BAR)
CEQ, CPU = Cycle().C_eq, Cycle().C_purge


def v(**k):
    return {**VPSA, **k}


CASES = {"psa": {}}
CASES |= {f"noeq_p{x}": dict(t_eq=0.0, C_purge=x * CPU) for x in (1, 2, 3, 4)}
CASES |= {f"eq_{x}": dict(C_eq=x * CEQ) for x in (0.25, 0.5, 2, 4)}
CASES |= {f"eq_4_p{x}": dict(C_eq=4 * CEQ, C_purge=x * CPU)
          for x in (0.5, 0.75)}
CASES |= {"eq_long": dict(C_eq=4 * CEQ, t_eq=6.0)}
CASES |= {"psa_herat": dict(P_ambient=90083.0, P_waste=90083.0),
          "psa_kabul": dict(P_ambient=81605.0, P_waste=81605.0)}
CASES |= {"vpsa": v(), "vpsa_purge_half": v(C_purge=2e-6),
          "vpsa_purge_two": v(C_purge=8e-6), "vpsa_noeq": v(t_eq=0.0),
          "vpsa_noeq_p0.5": v(t_eq=0.0, C_purge=2e-6),
          "vpsa_noeq_p2": v(t_eq=0.0, C_purge=8e-6),
          "vpsa_noeq_p3": v(t_eq=0.0, C_purge=12e-6),
          "vpsa_noeq_p4": v(t_eq=0.0, C_purge=16e-6)}
CASES |= {f"vpsa_low_{p}": v(P_waste=p * BAR) for p in (0.3, 0.5, 0.6)}
CASES |= {f"vpsa_high_{p}": v(P_feed=p * BAR) for p in (1.25, 2.0)}


class Watched(Plant):
    """Plant that notes, after every time step, the pressure at the feed
    end of bed B and the moles that have left it as waste (per m2)."""
    def watch(self, log, trace):
        super().watch(log, trace)
        c, N = self.col, self.N
        inside = ((c.eps * c.c + c.rho_b * c.q)[:, N:].sum() * c.dz)
        self.notes.append((log["t"], c.P[-1], inside, c.link_moles.sum()))


def waste_path(r, cells=20):
    """t, pressure at the waste end, moles of waste gone (mol per m2)."""
    pl = Watched(r.cycle, cells)
    pl.set_state(r.state)
    pl.notes = []
    link = pl.col.link_moles.sum()
    c = pl.col
    start = (c.eps * c.c + c.rho_b * c.q)[:, cells:].sum() * c.dz
    pl.half()
    t, P, inside, through = np.array(pl.notes).T
    on = t <= r.cycle.t_pr + r.cycle.t_ad + 1e-9
    gone = start + (through - link) - inside
    return t[on], P[on], gone[on]


def one(job):
    name, change = job
    cy = Cycle(purity=0.93, **change)
    r = simulate(cy, halves=440)
    t, P, gone = waste_path(r)
    dn = np.diff(gone, prepend=0.0)
    Pm = np.maximum(P, cy.P_waste)
    r0 = np.maximum(cy.P_ambient / Pm, 1.0)
    k = 2 / 7
    follow = (dn * (r0**k - 1) / k).sum() / gone[-1]     # w / RT per mole
    lobe = (dn * (r0 - 1)).sum() / gone[-1]
    half = len(r.trace) // 2
    end = r.trace[half - 1]
    volume = r.feed * R * cy.T_feed / cy.P_ambient       # m3/(s m2)
    print(name, r.steady, round(r.recovery, 4), round(r.seconds), flush=True)
    return dict(
        name=name, P_high_set=cy.P_feed / BAR, P_low_set=cy.P_waste / BAR,
        P_ambient=cy.P_ambient / BAR, purity=r.purity, argon=r.Ar,
        recovery=r.recovery, air_ratio=r.air_ratio, bed_size=r.bed_size,
        product=r.product, energy_psa=r.energy, purge_ratio=r.purge_ratio,
        P_high=r.P_high / BAR, P_low=r.P_low / BAR,
        P_eq_from=end[1] / BAR, P_eq_to=end[2] / BAR,
        follow=follow, lobe_follow=lobe, waste_check=gone[-1]
        / ((r.feed - r.product) * cy.t_cycle / 2),
        volume_feed=volume, u_up=r.u_up, T_min=r.T_min - 273.15,
        T_max=r.T_max - 273.15, T_drift=r.T_drift, steady=int(r.steady))


def main():
    os.makedirs(os.path.dirname(CSV), exist_ok=True)
    old = {}
    if "--all" not in sys.argv and os.path.exists(CSV):
        with open(CSV, encoding="utf-8") as fh:
            old = {r["name"]: r for r in csv.DictReader(fh)}
    todo = {k: x for k, x in CASES.items() if k not in old}
    with ProcessPoolExecutor(6) as pool:
        new = {r["name"]: r for r in pool.map(one, todo.items())}
    rows = [new.get(k) or old[k] for k in CASES]
    with open(CSV, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: x if isinstance(x, (str, int)) else f"{x:.5g}"
                        for k, x in row.items()})


if __name__ == "__main__":
    main()
