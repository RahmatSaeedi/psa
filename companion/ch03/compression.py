"""Chapter 3, lesson on rapid pressurisation: how hot does oxygen trapped at a dead end get?
The numbers are printed by fire.py.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402

from ch03 import flame  # noqa: E402

R = flame.R
ATM = 1.01325          # bar
K300, K1000 = constant("oxygen_conductivity_300K"), constant("oxygen_conductivity_1000K")   # read once


def ideal(r, T1, gamma=1.4):
    """T2 = T1 r^((gamma-1)/gamma), constant heat capacity."""
    return T1 * r ** ((gamma - 1) / gamma)


def variable(r, T1):
    """Same, with cp(T) of oxygen: integral of cp dT/T = R ln r. Bisection on entropy."""
    goal = flame.s("O2", T1) + R * math.log(r)
    lo, hi = T1, 3400.0
    for _ in range(60):
        T = (lo + hi) / 2
        lo, hi = (T, hi) if flame.s("O2", T) < goal else (lo, T)
    return T


def filled(r, T0, gamma=1.4):
    """Mixed temperature of a dead end filled from pressure P1 to r P1 with gas of T0,
    no heat loss, gas at T0 at the start: T = gamma T0 / (1 + (gamma-1)/r)."""
    return gamma * T0 / (1 + (gamma - 1) / r)


def conductivity(T):
    """W/(m K), straight line through two rows of the NIST table at 0.1 MPa (300, 1000 K)."""
    return K300 + (K1000 - K300) * (T - 300) / 700


NU = 5.783             # square of the first zero of the Bessel function J0


def loss_time(T, p_bar, radius):
    """s: rho cp a^2 / (5.783 k), conduction from a cylinder of gas to its cold wall."""
    rho_cp = p_bar * 1e5 / (R * T) * flame.cp("O2", T)
    return rho_cp * radius**2 / (NU * conductivity(T))


# [start: slug]
def pressurise(p1, p2, t_open, T0, radius, steps=20000):
    """Peak temperature (K) of the end slug when p rises on a straight line in t_open (s).
    dT/dt = (R T / cp) (dp/dt)/p - (T - T0)/tau"""
    T, peak, dt, dp = T0, T0, t_open / steps, (p2 - p1) / steps
    for i in range(steps):
        p = p1 + (i + 0.5) * dp
        cp = flame.cp("O2", T)
        T += R * T / cp * dp / p
        tau = loss_time(T, p, radius)
        T = T0 + (T - T0) * math.exp(-dt / tau)
        peak = max(peak, T)
    return peak
# [end: slug]


def slug(p1, T1, T2, length, radius):
    """Oxygen first in the hose: moles, and the heat (J) it can give up in cooling to T1
    at constant pressure."""
    n = p1 * 1e5 * math.pi * radius**2 * length / (R * T1)
    return n, n * (flame.h("O2", T2) - flame.h("O2", T1))
