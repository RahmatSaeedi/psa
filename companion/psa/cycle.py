"""Two beds, a product tank and the clock: the cycle and its results.

The second half of a cycle is the first half with the beds exchanged. So
the program runs half a cycle with bed A on feed, then exchanges the
beds (`exchange`) and runs the same half again. A steady cycle is a
state that half a cycle and one exchange bring back.
"""
from __future__ import annotations

import dataclasses
import os
import time
from dataclasses import dataclass

import numpy as np

from . import physics as ph
from .shared_runs import once
from .column import Column, Port
from .parameters import AR, MOL_PER_NM3, O2, R, Cycle

START = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "start.npz")         # made by make_start.py
KI, KP = 0.5, 6.0           # controller: change of ln(product flow)
FAST, FINE = 20, 40         # cells per bed


@dataclass
class Result:
    """What the last cycle did. Flows belong to the pair of beds and are
    per m2 of the cross section of ONE bed."""
    purity: float                # mole fraction of O2 in the product
    Ar: float                    # mole fraction of Ar in the product
    recovery: float              # O2 in product / O2 in feed
    productivity: float          # mol O2 / (kg s), all zeolite counted
    product: float               # mol/(s m2)
    feed: float                  # mol/(s m2)
    air_ratio: float             # mol feed / mol product
    bed_size: float              # kg zeolite per (Nm3/h of product)
    energy: float                # kWh / Nm3 of product
    purge_ratio: float           # purge volume at P_L / feed volume at P_H
    P_high: float                # Pa, highest and lowest mean bed pressure
    P_low: float
    T_max: float                 # K, in any cell
    T_min: float
    u_up: float                  # m/s, superficial, largest upwards
    u_down: float                # the same downwards
    closure: np.ndarray          # moles lost by the program / moles fed
    closure_energy: float        # J lost by the program / J adsorbed
    stored: np.ndarray           # moles stored in the last cycle / fed
    T_drift: float               # K per cycle, the cell that changes most
    halves: int                  # half cycles computed
    steady: bool
    seconds: float               # run time
    history: np.ndarray          # half cycle, purity, recovery, T, product
    trace: np.ndarray            # t, P_A, P_B, P_tank, y_O2 above A; SI
    profiles: dict               # end of a step -> (z, y, q, T, P)
    state: tuple
    cycle: Cycle


class Plant:
    def __init__(self, cy, cells=FAST, limited=True, dt_max=0.1):
        self.cy, self.N, self.dt_max = cy, cells, dt_max
        self.col = Column(cy.sorbent, cy.bed, cells, 2, limited)
        self.V = cy.tank * cy.bed.length              # m3 per m2 of bed
        self.product_flow = cy.product_flow
        self.dt = 1e-3
        self.first_fill()

    # ---- states ---------------------------------------------------------
    def first_fill(self):
        """Oxygen-rich gas, A half full, B at waste pressure, one
        temperature. Far from the steady cycle: use only as a test."""
        cy, N = self.cy, self.N
        rich = np.array([0.02, 0.94, 0.04])
        P = np.full(2 * N, float(cy.P_waste))
        P[:N] = 0.5 * (cy.P_feed + cy.P_waste)
        self.col.fill(P, rich, cy.T_feed)
        self.tank = rich * 0.8 * cy.P_feed * self.V / (R * cy.T_feed)

    def set_state(self, state, base=None):
        """Start from the end of another run, also on another grid. If
        that run had other pressures or feed temperature (its cycle is
        `base`), partial pressures and temperatures are moved along."""
        c, q, T, tank, flow = state
        cy, col = self.cy, self.col
        old, N = c.shape[1] // 2, self.N
        zo, zn = (np.arange(old) + 0.5) / old, (np.arange(N) + 0.5) / N

        def grid(x):
            return np.concatenate([np.interp(zn, zo, x[:old]),
                                   np.interp(zn, zo, x[old:][::-1])[::-1]])
        col.T = grid(T)
        col.c = np.array([grid(x) for x in c])
        col.q = np.array([grid(x) for x in q])
        self.tank = np.array(tank, float)
        if base is not None:
            p = col.c * R * col.T
            p[:, :N] *= cy.P_feed / base.P_feed
            p[:, N:] *= cy.P_waste / base.P_waste
            self.retune(p, col.T + cy.T_feed - base.T_feed)
            self.tank *= (cy.P_feed * self.V / cy.T_feed) / (
                base.P_feed * base.tank * base.bed.length / base.T_feed)
        self.product_flow = float(flow)

    def retune(self, p, T):
        """New temperature and partial pressures; the loading keeps its
        distance from equilibrium."""
        col = self.col
        before = ph.equilibrium(col.s, col.c * R * col.T, col.T)
        col.q = col.q * ph.equilibrium(col.s, p, T) / before
        col.T, col.c = T, p / (R * T)

    def exchange(self):
        """Bed A becomes bed B: the row of cells is read backwards."""
        c = self.col
        c.c, c.q = c.c[:, ::-1].copy(), c.q[:, ::-1].copy()
        c.T, c.J = c.T[::-1].copy(), -c.J[::-1]

    def state(self):
        c = self.col
        return c.c.copy(), c.q.copy(), c.T.copy(), self.tank.copy(), \
            self.product_flow

    # ---- the clock ------------------------------------------------------
    def ports(self, step):
        """The valves of one step: feed, waste and product ports."""
        cy, N = self.cy, self.N
        on = step != "equalise"
        air = np.asarray(cy.y_feed)
        RT_V = R * cy.T_feed / self.V

        def feed(cell, C):
            return Port(cell, P=cy.P_feed, y=air, T=cy.T_feed, C=C, way=1)

        def waste(cell, C):
            return Port(cell, P=cy.P_waste, y=air, C=C, way=-1)

        A, B = 0, 2 * N - 1                      # the feed ends
        feeds = [feed(B, cy.C_feed * cy.leak_feed)]
        if cy.feed_flow is None:
            feeds.append(feed(A, cy.C_feed * (1 if on else cy.leak_feed)))
        elif on:
            feeds.append(Port(A, y=air, T=cy.T_feed, flow=cy.feed_flow))
        wastes = [waste(A, cy.C_waste * cy.leak_waste),
                  waste(B, cy.C_waste * (1 if on else cy.leak_waste))]
        products = []
        if on:
            products = [Port(N - 1, C=cy.C_product, way=-1, soft=RT_V)]
        if step == "pressurise" and cy.C_backfill:
            products.append(Port(N - 1, C=cy.C_backfill, way=1,
                                 T=cy.T_feed, soft=RT_V))
        return ([p for p in feeds if p.C or p.flow],
                [p for p in wastes if p.C], products)

    def run_step(self, step, seconds, log, trace=None):
        cy, N, col = self.cy, self.N, self.col
        feeds, wastes, products = self.ports(step)
        ports = feeds + wastes + products
        RT_V = R * cy.T_feed / self.V
        top = cy.C_eq if step == "equalise" and not cy.eq_at_feed_end else (
            cy.C_purge * (1 if step == "adsorb" else cy.leak_link))
        ring = cy.C_eq if step == "equalise" and cy.eq_at_feed_end else 0.0
        link0, left = col.link_moles.copy(), seconds
        while left > 1e-9:
            n = self.tank.sum()
            y = self.tank / n
            for p in products:
                p.P, p.y = n * RT_V, y
            before = [p.moles.copy() for p in products]
            done, self.dt = col.step(min(self.dt, self.dt_max, left), ports,
                                     top, ring)
            for p, m in zip(products, before):
                self.tank = self.tank - (p.moles - m)
            self.tank = self.tank - min(self.product_flow * done, 0.2 * n) * y
            left -= done
            log["t"] += done
            self.watch(log, trace)
        for name, group in (("feed", feeds), ("waste", wastes),
                            ("made", products)):
            for p in group:
                log[name] += p.moles
                log["heat"] += p.energy
        if step == "adsorb":
            log["purge"] += (col.link_moles - link0).sum()
        z = (np.arange(N) + 0.5) * col.dz
        P, y = col.P, col.y
        log["profiles"][step + " A"] = (
            z, y[:, :N], col.q[:, :N], col.T[:N], P[:N])
        log["profiles"][step + " B"] = (
            z, y[:, N:][:, ::-1], col.q[:, N:][:, ::-1], col.T[N:][::-1],
            P[N:][::-1])

    def watch(self, log, trace):
        """Extremes, and the record of the last half cycle."""
        col, N = self.col, self.N
        ct = col.c.sum(0)
        P = ct * R * col.T
        u = col.J / ct[1:]
        up = np.append(u[:N - 1], -u[N:])           # bed B stands reversed
        PA, PB = P[:N].mean(), P[N:].mean()
        log["low"] = np.minimum(log["low"], (col.T.min(), PB, up.min()))
        log["high"] = np.maximum(log["high"], (col.T.max(), PA, up.max()))
        if trace is not None:
            trace.append((log["t"], PA, PB, self.tank.sum() * R
                          * self.cy.T_feed / self.V,
                          col.c[O2, N - 1] / ct[N - 1], col.c[O2, N] / ct[N]))

    def half(self, trace=None):
        """Half a cycle, without the exchange. Returns what happened."""
        cy, col = self.cy, self.col
        log = dict(feed=np.zeros(3), waste=np.zeros(3), made=np.zeros(3),
                   purge=0.0, heat=0.0, t=0.0, profiles={},
                   low=np.full(3, 1e9), high=np.zeros(3))
        m0, E0, w0 = col.moles(), col.energy(), col.wall_heat
        for step, s in (("pressurise", cy.t_pr), ("adsorb", cy.t_ad),
                        ("equalise", cy.t_eq)):
            if s > 0:
                self.run_step(step, s, log, trace)
        log["stored"] = col.moles() - m0
        log["lost_heat"] = (log["heat"] + col.wall_heat - w0
                            - (col.energy() - E0))
        return log


def purity_of(log):
    made = -log["made"]
    return made[O2] / made.sum() if made.sum() > 0 else 0.0


@once
def simulate(cy=Cycle(), cells=FAST, halves=200, state=None, tol=3e-4,
             leap=None, limited=True, dt_max=0.1, cold=False, steer=None,
             verbose=False):
    """Repeat half cycles until nothing changes; then one with a record.

    halves  most half cycles to compute
    state   start here (default: the stored steady state of the base case)
    cold    start from a bed at one temperature instead
    leap    half cycles skipped after every ten (0 = none); see README
    steer   (KI, KP) of the controller that finds the product flow
    """
    clock = time.perf_counter()
    pl = Plant(cy, cells, limited, dt_max)
    if state is not None:
        pl.set_state(state)
    elif not cold and os.path.exists(START):
        pl.set_state(load_start(cells), Cycle())
        if cy.purity is None:
            pl.product_flow = cy.product_flow
    if leap is None:
        leap = 400 // cells
    ki, kp = steer or (KI, KP)
    hist, temps, steady = [], [], False
    for n in range(1, halves + 1):
        T0 = pl.col.T.copy()
        log = pl.half()
        pl.exchange()
        if cold and n in (5, 9, 13):          # even out A and B
            pl.col.T = 0.5 * (pl.col.T + T0)
        y = purity_of(log)
        hist.append((n, y, -log["made"][O2] / log["feed"][O2],
                     pl.col.T.mean(), pl.product_flow))
        temps = (temps + [pl.col.T])[-11:]
        if verbose and n % 10 == 0:
            print(n, *(round(float(v), 4) for v in hist[-1][1:]))
        if cy.purity is not None and n > 3:
            change = ki * (y - cy.purity) + kp * (y - hist[-2][1])
            pl.product_flow *= np.exp(np.clip(change, -0.05, 0.05))
        if n % 10 == 0 and n >= 30:
            old = np.array(hist[-10:])
            drift = np.abs(temps[-1] - temps[0]).max() / 5
            steady = (np.ptp(old[:, 1]) < tol and drift < 100 * tol
                      and np.abs(log["stored"]).max()
                      < 3 * tol * log["feed"].sum()
                      and (cy.purity is None or abs(y - cy.purity) < tol))
            if steady:
                break
        if leap and n % 10 == 0 and n >= 20 and n < halves - 30:
            move = (temps[-1] - temps[-5]) / 4 * leap
            pl.retune(pl.col.c * R * pl.col.T,
                      pl.col.T + np.clip(move, -4, 4))
    trace = []
    T0 = pl.col.T.copy()
    log = pl.half(trace)
    pl.exchange()
    drift = np.abs(temps[-1] - temps[0]).max() / (len(temps) - 1) * 2
    return report(pl, log, np.array(trace), hist, steady, drift,
                  time.perf_counter() - clock)


def simulate_fine(cy=Cycle(), fast=FAST, cells=FINE, halves=80, **kw):
    """Fast grid to its steady cycle, then the fine grid from there."""
    a = simulate(cy, fast, **kw)
    b = simulate(cy, cells, halves, state=a.state, **kw)
    return dataclasses.replace(b, seconds=a.seconds + b.seconds)


def compression(cy, moles, P1, P2):
    """Electric energy (J) for `moles` of gas from P1 to P2: equal
    isentropic stages with cooling back to T_feed between them."""
    if P2 <= P1:
        return 0.0
    k = 0.4 / 1.4
    ratio = (P2 / P1)**(1 / cy.stages)
    return (cy.stages * moles * R * cy.T_feed * (ratio**k - 1) / k
            / cy.efficiency)


def report(pl, log, trace, hist, steady, drift, seconds):
    cy, col = pl.cy, pl.col
    fed, made, waste = log["feed"], -log["made"], -log["waste"]
    t = cy.t_cycle / 2
    mass = 2 * cy.bed.length * col.rho_b              # kg per m2 of one bed
    P_out = max(cy.P_feed if cy.feed_flow is None else 0, log["high"][1])
    work = (compression(cy, fed.sum(), cy.P_ambient, P_out + cy.P_extra)
            + compression(cy, waste.sum(), cy.P_waste, cy.P_ambient))
    nm3 = made.sum() / MOL_PER_NM3
    nitrogen = waste[0] * col.heat[0]                 # J, heat of the swing
    # bed A goes on where bed B is: two halves make one cycle of bed A
    second = trace[:, [0, 2, 1, 3, 5, 4]].copy()
    second[:, 0] += t
    return Result(
        purity=made[O2] / made.sum(), Ar=made[AR] / made.sum(),
        recovery=made[O2] / fed[O2], productivity=made[O2] / t / mass,
        product=made.sum() / t, feed=fed.sum() / t,
        air_ratio=fed.sum() / made.sum(),
        bed_size=mass / (nm3 / t * 3600), energy=work / 3.6e6 / nm3,
        purge_ratio=(log["purge"] / log["low"][1])
        / (fed.sum() / log["high"][1]),
        P_high=log["high"][1], P_low=log["low"][1],
        T_max=log["high"][0], T_min=log["low"][0],
        u_up=log["high"][2], u_down=-log["low"][2],
        closure=(fed - made - waste - log["stored"]) / fed.sum(),
        closure_energy=log["lost_heat"] / nitrogen,
        stored=log["stored"] / fed.sum(), T_drift=drift,
        halves=len(hist), steady=steady, seconds=seconds,
        history=np.array(hist), trace=np.vstack([trace, second])[:, :5],
        profiles=log["profiles"], state=pl.state(), cycle=cy)


# ---- the stored steady state of the base case --------------------------
def load_start(cells):
    """State kept in start.npz for the grid nearest to `cells`."""
    data = np.load(START)
    grids = sorted({int(k.split("_")[1]) for k in data.files})
    g = min(grids, key=lambda n: abs(n - cells))
    return tuple(data[f"{k}_{g}"] for k in ("c", "q", "T", "tank", "flow"))


def save_start(states):
    """states: {cells: state}"""
    out = {}
    for g, s in states.items():
        for k, v in zip(("c", "q", "T", "tank", "flow"), s):
            out[f"{k}_{g}"] = v
    np.savez_compressed(START, **out)


simulate.freeze()          # the simulator as delivered: see shared_runs.py
