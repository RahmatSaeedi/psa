"""Chapter 26: filling a steel cylinder: temperature, settled pressure, work of the booster."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from ch26 import realgas26 as g  # noqa: E402

BAR = g.BAR


def heat_isothermal(V, P1, P2, T, steps=1000):
    """J that must leave the gas so that it stays at T while the booster fills from P1 to P2.
    Gas enters at T and at the pressure of the cylinder: dQ = (h - u) dn - n du."""
    a, b = g.density(P1, T), g.density(P2, T)
    q = 0.0
    for i in range(steps):
        r0, r1 = a + (b - a) * i / steps, a + (b - a) * (i + 1) / steps
        m = 0.5 * (r0 + r1)
        q += g.Z(m, T) * g.R * T * (r1 - r0) - m * (g.u_res(r1, T) - g.u_res(r0, T))
    return V * q


def with_wall(V, P1, P2, T, M, c):
    """Warming (K) if gas and steel share one temperature and nothing leaves; ideal gas, Q = V dP."""
    n = P2 * V / (g.R * T)
    return V * (P2 - P1) / (n * g.CV + M * c)


# [start: fill]
def fill(V, P1, P_stop, T0, minutes, M, c, hA_in, hA_out, real=True):
    """Constant molar flow for `minutes` if the gas stayed at T0; stops at P_stop.
    Gas and wall each have one temperature. Rows: t, P, T_gas, T_wall, n."""
    dt = minutes / 40                                    # s; 2400 steps
    n = g.density(P1, T0) * V
    n_dot = (g.density(P_stop, T0) * V - n) / (60 * minutes)
    Tg, Tw, t, rows = T0, T0, 0.0, []
    while True:
        rho = n / V
        P = g.pressure(rho, Tg) if real else rho * g.R * Tg
        rows.append((t, P, Tg, Tw, n))
        if P >= P_stop:
            return rows
        h_in = g.h(P, T0) if real else g.R * T0          # J/mol, u_ideal(T0) = 0
        c_gas = n * g.CV                                 # decay within one step
        q = c_gas * (Tg - Tw) * (1 - math.exp(-hA_in * dt / c_gas)) / dt
        E = n * (g.u(rho, Tg) if real else g.CV * (Tg - T0))
        n += n_dot * dt
        E += (n_dot * h_in - q) * dt
        Tw += (q - hA_out * (Tw - T0)) / (M * c) * dt
        for _ in range(4):                               # u = Cv (T - T0) + u_res
            Tg = T0 + (E / n - (g.u_res(n / V, Tg) if real else 0.0)) / g.CV
        t += dt
# [end: fill]


def settled(n, V, T):
    return g.pressure(n / V, T)


def fill_pressure(P_set, T_set, T):
    """Pressure at gas temperature T that settles to P_set at T_set."""
    return g.pressure(g.density(P_set, T_set), T)


def mean_log(P1, P2, Ps):
    """Mean of ln(P/Ps) over the moles of an ideal gas put in between P1 and P2."""
    f = lambda P: P * math.log(P / Ps) - P           # noqa: E731
    return (f(P2) - f(P1)) / (P2 - P1)


def stage_out(T1, r, eta, gamma=1.4):
    """Discharge temperature (K) of an uncooled stage."""
    return T1 * (1 + (r ** ((gamma - 1) / gamma) - 1) / eta)


def staged(T1, r, N, eta, gamma=1.4):
    """J/mol, N equal stages, gas cooled to T1 between them."""
    a = (gamma - 1) / gamma
    return N * g.R * T1 / a * (r ** (a / N) - 1) / eta


def mean_staged(T1, Ps, P1, P2, N, gamma=1.4):
    """J/mol, reversible: mean of staged() over the moles while the cylinder goes from P1 to P2.
    The antiderivative of P^a is P^(a+1)/(a+1), a = (gamma-1)/(N gamma)."""
    a = (gamma - 1) / gamma / N
    x = (P2 * (P2 / Ps) ** a - P1 * (P1 / Ps) ** a) / ((a + 1) * (P2 - P1))
    return g.R * T1 / a * (x - 1)


def ratio_limit(T1, T_max, eta, gamma=1.4):
    return (1 + eta * (T_max / T1 - 1)) ** (gamma / (gamma - 1))
