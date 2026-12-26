"""Chapter 25: valves and pipes of the cycle.

Pressures in bar (absolute), flows in mol/s, Kv in m3/h, lengths in m. results.py prints
the numbers of the chapter; sweep.py asks the simulator companion/psa.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from ch06 import gasflow as gas  # noqa: E402
from bookdata import read  # noqa: E402
from psa import Bed, Cycle, Sorbent  # noqa: E402
from psa.parameters import AIR  # noqa: E402

R, M, BAR = gas.R, gas.M, 1e5
CY, BED, ZEO = Cycle(), Bed(diameter=read("design", "vessel_inner_diameter")), Sorbent()
T, P_H, P_L = CY.T_feed, CY.P_feed / BAR, CY.P_waste / BAR
XT = 0.70                                           # assumed, as in chapter 6

# ---- the bed as a store of gas ------------------------------------------------
VOL = BED.area * BED.length
MASS = VOL * (1 - BED.eps_b) * ZEO.pellet_density
EPS_T = BED.eps_b + (1 - BED.eps_b) * ZEO.eps_p
B = float(np.dot([b * math.exp(q / R / T) * BAR for b, q in zip(ZEO.b0, ZEO.heat)], AIR))
C_G = EPS_T * VOL * BAR / (R * T)                   # mol/bar, gas between and in the pellets


# [start: store]
def held(P, zeolite=True):
    """Moles in the bed at pressure P: gas in the voids and gas on the zeolite."""
    q = ZEO.qmax * B * P / (1 + B * P)
    return C_G * P + (MASS * q if zeolite else 0.0)


def capacity(P, zeolite=True):
    """d(held)/dP in mol/bar."""
    return C_G + (MASS * ZEO.qmax * B if zeolite else 0.0) / (1 + B * P) ** 2
# [end: store]


# ---- valves ---------------------------------------------------------------------
def flow(Kv, P1, P2, T1=T, xT=XT):
    """mol/s of air through a valve (chapter 6): kg/h = 3468 Kv Y P1 sqrt(x M / T1)."""
    x = np.minimum(1 - P2 / P1, xT)
    return math.sqrt(1e8 / R) * Kv * (1 - x / (3 * xT)) * P1 * np.sqrt(x / (M * T1)) / 3600


def sonic(Kv, T1=T, xT=XT):
    """Sonic conductance: choked flow / inlet pressure, mol/(s bar)."""
    return flow(Kv, 1.0, 0.0, T1, xT)


def kv_of_size(C):
    """Kv of a valve size C of the simulator, mol/(s Pa) per m2 of bed."""
    return C * BED.area * BAR / sonic(1.0)


def size_of_kv(Kv):
    return sonic(Kv) / (BED.area * BAR)


# [start: blowdown]
def time_down(Kv, P1, P2, zeolite=True, back=P_L, steps=4000):
    """Seconds until the bed falls from P1 to P2: sum of capacity x dP / flow."""
    dP = (P1 - P2) / steps
    P = P2 + dP * (np.arange(steps) + 0.5)
    return float((capacity(P, zeolite) / flow(Kv, P, back)).sum() * dP)
# [end: blowdown]


def time_choked(Kv, P1, P2):
    """The same in closed form, if the valve were choked all the way."""
    def F(P):
        x = B * P
        return C_G * math.log(P) + MASS * ZEO.qmax * B * (math.log(x / (1 + x)) + 1 / (1 + x))
    return (F(P1) - F(P2)) / sonic(Kv)


def kv_line(D, total):
    """Kv of a pipe of inner diameter D with loss coefficient `total` (ch 6)."""
    return 3600 * gas.area(D) * math.sqrt(2 * BAR / 1000 / total)


def in_series(*kv):
    return 1 / math.sqrt(sum(1 / k**2 for k in kv))


def chain(kvs, P1, P2):
    """Flow (mol/s) through elements in a row, each with its own inlet pressure."""
    lo, hi = 0.0, min(sonic(k) for k in kvs) * P1
    for _ in range(40):
        n = (lo + hi) / 2
        P = P1
        for k in kvs:                               # outlet pressure of each element
            if n > flow(k, P, 0.0):
                P = 0.0
                break
            a, b = 0.0, 1.0                         # x = share of the pressure lost
            for _ in range(40):
                x = (a + b) / 2
                a, b = (x, b) if flow(k, P, P * (1 - x)) < n else (a, x)
            P *= 1 - b
        lo, hi = (n, hi) if P > P2 else (lo, n)
    return n


def time_down_chain(kvs, P1, P2, back=P_L, steps=60):
    dP = (P1 - P2) / steps
    P = P2 + dP * (np.arange(steps) + 0.5)
    return sum(capacity(p) / chain(kvs, p, back) for p in P) * dP


# ---- diameter of a line that is filled and emptied in every cycle ---------------------
def line_cost(D, length, equal, n, seconds, lost_bar, w_mol, eta, f, P=P_H):
    """J per half cycle: work against friction, work in the gas thrown away."""
    rho = gas.density(P * BAR, T)
    v = n * M / rho / gas.area(D)
    dp = f * (length + equal * D) / D * rho * v * v / 2
    friction = n * seconds * R * T * dp / (P * BAR) / eta
    volume = gas.area(D) * length
    return friction, volume * lost_bar * BAR / (R * T) * w_mol


def best_diameter(n, seconds, lost_bar, w_mol, eta, f, P=P_H):
    """Minimum of line_cost for a straight line (equal = 0): the length cancels."""
    rho = gas.density(P * BAR, T)
    a = 8 * f * (n * M) ** 2 / (math.pi**2 * rho) * n * seconds * R * T / (P * BAR) / eta
    b = math.pi / 4 * lost_bar * BAR / (R * T) * w_mol
    return (5 * a / (2 * b)) ** (1 / 7)


# ---- opening ---------------------------------------------------------------------------
def lift_flow(P, share=1.0):
    """Upward molar flow at which `share` of the lift velocity is reached at P (bar)."""
    return share * gas.lift_velocity(P * BAR, T) * BED.area * P * BAR / (R * T)


def ergun_terms(P):
    """a (Pa s/m2), b (Pa s2/m3) and weight w (N/m3) of a u + b u^2 = w at P bar (chapter 6)."""
    rho = gas.density(P * BAR, T)
    a, b = gas.ergun(1.0, rho, gas.viscosity(T))
    return a, b, (1 - gas.EPS) * (gas.RHO_P - rho) * gas.G0


def filling(Kv, P0, t_open, seconds, dt=0.005, P1=P_H, first=None, switch=0.0):
    """Bed filled through a valve that opens linearly in t_open. Rows t, P, flow.
    first, switch: the valve is held at Kv = first until the bed reaches `switch` bar."""
    rows, P, t = [], P0, 0.0
    while t < seconds:
        h = 1.0 if t_open <= 0 else min(1.0, (t + dt / 2) / t_open)
        K = first if first and P < switch else Kv
        n = h * flow(K, P1, P) if P < P1 else 0.0
        rows.append((t, P, n))
        P += n * dt / capacity(P)
        t += dt
    return np.array(rows)


def ramp_needed(Kv, P0, share):
    """Shortest opening time for which the flow stays below `share` of the lift flow."""
    def worst(t_open):
        a = filling(Kv, P0, t_open, t_open + 1.0, dt=0.05)
        return max(n / lift_flow(P, share) for _, P, n in a)
    lo, hi = 0.0, 60.0
    for _ in range(12):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if worst(mid) > 1 else (lo, mid)
    return hi


# ---- life ---------------------------------------------------------------------------------
def replace_at(N10, beta, strokes, p):
    """Cycles after which the first failure among the valves has probability p.
    strokes = openings of each valve per cycle."""
    return N10 * (-math.log(1 - p) / (-math.log(0.9) * sum(a**beta for a in strokes))) ** (1 / beta)


# ---- bed and air receiver filling with every outlet closed --------------------------------
def rise_time(n, P1, P2, receiver=0.0):
    """Seconds from P1 to P2 bar when n mol/s enters the bed and a receiver (m3) joined to it."""
    return (held(P2) - held(P1) + receiver * (P2 - P1) * BAR / (R * T)) / n


def pilot_delay(volume, p_open, Kv, p_supply, steps=2000):
    """Seconds to fill `volume` (m3) from ambient to p_open bar abs: (choked all the way, full valve relation)."""
    per = volume * BAR / (R * T)
    dp = (p_open - P_L) / steps
    p = P_L + dp * (np.arange(steps) + 0.5)
    return per * (p_open - P_L) / (sonic(Kv) * p_supply), float((per * dp / flow(Kv, p_supply, p)).sum())


# ---- relief valve ------------------------------------------------------------------------
def relief_area(n, P1, T1, Cd):
    """m2 of throat that passes n mol/s of air when choked at P1 bar."""
    return n * M / (Cd * gas.nozzle(P1 * BAR, 0.0, T1))


def relief_of_valve(Kv, P_source, P_relief, Cd):
    """m2 of throat that passes what a choked valve Kv lets in from P_source (same gas and temperature)."""
    return sonic(Kv) * P_source * M / (Cd * gas.nozzle(P_relief * BAR, 0.0, T))
