"""Chapter 42: the two-bed simulator (companion/psa) with one fault put into it.

Three things are added to `psa.cycle.Plant`:
  1. each bed has its own valves, so one valve of one bed can leak or stick;
  2. a compressor of limited capacity fills the air receiver: if the beds take
     more air than it makes, the receiver pressure falls until both agree;
  3. the zeolite can be dead over a part of the height (water, contamination).

Flows are per m2 of the cross section of one bed, as in companion/psa.
"""
from __future__ import annotations

import dataclasses
import os
import sys
from dataclasses import dataclass

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from psa import physics as ph                                  # noqa: E402
from psa.column import Port                                    # noqa: E402
from psa.cycle import Plant, compression, load_start, purity_of  # noqa: E402
from psa.parameters import MOL_PER_NM3, O2, R, Cycle, Sorbent  # noqa: E402

CELLS = 20
FLOW = 2.00          # mol/(s m2), product of the healthy example plant (assumed)
SPARE = 1.06         # compressor capacity / air use of the healthy plant (assumed)


@dataclass(frozen=True)
class Fault:
    """Numbers of a healthy plant; a pair is (bed 1, bed 2)."""
    waste_leak: tuple = (0.0, 0.0)      # share of the open valve
    feed_leak: tuple = (0.0, 0.0)
    feed_open: tuple = (1.0, 1.0)       # share of the full opening
    waste_open: tuple = (1.0, 1.0)
    link_leak: float = 0.0              # equalisation valve, share of open
    dead: float = 0.0                   # share of the height without zeolite action
    ergun: float = 1.0                  # factor on the pressure drop of the bed
    purge: float = 1.0                  # factor on the purge valve
    compressor: float = 1.0             # factor on the compressor capacity


class FaultyPlant(Plant):
    def __init__(self, cy, fault, capacity=None, cells=CELLS):
        self.fault, self.bed_on_feed = fault, 0
        purge = cy.C_purge * fault.purge
        both = purge + fault.link_leak * cy.C_eq
        sorbent = cy.sorbent
        if fault.dead:
            z = (np.arange(cells) + 0.5) / cells
            # share of each cell above the dead height, so that `dead` need not
            # fall on a cell face
            live = np.clip((z + 0.5 / cells - fault.dead) * cells, 1e-6, 1)
            sorbent = dataclasses.replace(
                sorbent, qmax=sorbent.qmax * np.append(live, live[::-1]))
        cy = dataclasses.replace(
            cy, sorbent=sorbent, C_purge=both,
            leak_link=(both - purge) / both,
            bed=dataclasses.replace(cy.bed, ergun=cy.bed.ergun * fault.ergun))
        super().__init__(cy, cells)
        self.setpoint = cy.P_feed
        self.capacity = None if capacity is None else capacity * fault.compressor

    def exchange(self):
        super().exchange()
        self.bed_on_feed = 1 - self.bed_on_feed

    def ports(self, step):
        cy, N, f = self.cy, self.N, self.fault
        a, b = self.bed_on_feed, 1 - self.bed_on_feed
        on = step != "equalise"
        air = np.asarray(cy.y_feed)

        def feed(cell, size):
            return Port(cell, P=cy.P_feed, y=air, T=cy.T_feed,
                        C=cy.C_feed * size, way=1)

        def waste(cell, size):
            return Port(cell, P=cy.P_waste, y=air, C=cy.C_waste * size, way=-1)

        feeds = [feed(0, f.feed_open[a] if on else f.feed_leak[a]),
                 feed(2 * N - 1, f.feed_leak[b])]
        wastes = [waste(0, f.waste_leak[a]),
                  waste(2 * N - 1, f.waste_open[b] if on else f.waste_leak[b])]
        products = []
        if on:
            products = [Port(N - 1, C=cy.C_product, way=-1,
                             soft=R * cy.T_feed / self.V)]
        return [p for p in feeds if p.C], [p for p in wastes if p.C], products

    def refill(self, log, gain=0.6):
        """The compressor after half a cycle: the receiver pressure falls when the
        beds took more air than the capacity, and rises to the setpoint otherwise."""
        if self.capacity is None:
            return
        cy = self.cy
        took = log["feed"].sum() / (cy.t_cycle / 2)
        P = cy.P_feed * (1 + gain * (self.capacity - took) / self.capacity)
        self.cy = dataclasses.replace(cy, P_feed=min(P, self.setpoint))


def signals(pl, one, two, stock):
    """What the instruments show, from the last two half cycles (bed 1, bed 2)."""
    cy, half = pl.cy, pl.cy.t_cycle / 2
    made = [-one["made"], -two["made"]]
    fed = [one["feed"].sum(), two["feed"].sum()]
    waste = [-one["waste"].sum(), -two["waste"].sum()]
    total = made[0] + made[1]
    took = sum(fed) / (2 * half)
    out = dict(
        purity=100 * stock[O2] / stock.sum(),
        purity_1=100 * purity_of(one), purity_2=100 * purity_of(two),
        receiver=cy.P_feed / 1e5, feed=took,
        load=100 * took / pl.capacity if pl.capacity else float("nan"),
        product=total.sum() / (2 * half), waste=sum(waste) / (2 * half),
        recovery=100 * total[O2] / (0.0 + one["feed"][O2] + two["feed"][O2]),
        feed_1=fed[0] / half, feed_2=fed[1] / half,
        waste_1=waste[1] / half, waste_2=waste[0] / half,
        P_1=one["high"][1] / 1e5, P_2=two["high"][1] / 1e5,
        P_low_1=two["low"][1] / 1e5, P_low_2=one["low"][1] / 1e5)
    work = compression(cy, took * half * 2, cy.P_ambient,
                       cy.P_feed + cy.P_extra)
    out["energy"] = work / 3.6e6 / (total.sum() / MOL_PER_NM3)
    for name, log, n in (("1", one, 0), ("2", two, 0)):
        z, y, q, T, P = log["profiles"]["adsorb A"]
        out["drop_" + name] = (P[0] - P[-1]) / 1e5
        out["T_hot_" + name] = T - 273.15
    for name, log in (("1", two), ("2", one)):
        z, y, q, T, P = log["profiles"]["adsorb B"]
        out["T_cold_" + name] = T - 273.15
    # pressure at which the beds meet after equalising: bed that was on feed
    out["P_eq_1"] = one["profiles"]["equalise A"][4].mean() / 1e5
    out["P_eq_2"] = two["profiles"]["equalise A"][4].mean() / 1e5
    return out


def settle(cy, fault=Fault(), capacity=None, cells=CELLS, state=None,
           limit=160, tol=1.5e-4, leap=20):
    """Whole cycles until purity, receiver and temperatures stand still.
    Returns (signals, plant, steady). `limit` counts cycles."""
    pl = FaultyPlant(cy, fault, capacity, cells)
    pl.set_state(state or load_start(cells), Cycle())
    pl.product_flow = cy.product_flow
    temps, hist, steady = [], [], False
    for n in range(1, limit + 1):
        one = pl.half()
        pl.refill(one)
        pl.exchange()
        two = pl.half()
        pl.refill(two)
        pl.exchange()
        temps = (temps + [pl.col.T.copy()])[-6:]
        y = pl.tank[O2] / pl.tank.sum()
        hist.append((y, purity_of(one), purity_of(two), pl.cy.P_feed / 1e6))
        if n % 5 == 0 and n >= 20:
            old = np.array(hist[-5:])
            drift = np.abs(temps[-1] - temps[0]).max() / 5
            if np.ptp(old, axis=0).max() < tol and drift < 0.02:
                steady = True
                break
        if leap and n % 5 == 0 and n >= 10 and n < limit - 20:
            move = (temps[-1] - temps[-3]) / 2 * leap / 2
            pl.retune(pl.col.c * R * pl.col.T,
                      pl.col.T + np.clip(move, -4, 4))
    return signals(pl, one, two, pl.tank), pl, steady


def example(**change):
    """The example plant of the chapter: the base case of companion/psa with a
    product flow a little below the one that gives 93 %."""
    return Cycle(**{"product_flow": FLOW, **change})
