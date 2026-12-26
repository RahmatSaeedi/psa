"""Chapter 6: pressure drop in pipes, valves and beds, choked flow, fluidisation.

SI units inside (Pa, m, kg, s, mol, K). results.py prints the numbers of the chapter.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
M = constant("molar_mass_dry_air")
GAM = constant("air_heat_capacity_ratio")
G0 = constant("standard_gravity")
BETA, SUTH = constant("sutherland_beta"), constant("sutherland_temperature")
RHO_P, EPS = constant("lilsx_pellet_density"), constant("lilsx_bed_void")
DP = constant("example_flow_bead_diameter")
T = constant("example_flow_temperature")


# ---- gas ------------------------------------------------------------------
def density(P, T=T, m=M):
    return P * m / (R * T)


def viscosity(T=T):
    """Air, Sutherland's formula with the constants of the standard atmosphere."""
    return BETA * T**1.5 / (T + SUTH)


def sound_speed(T=T, m=M, gam=GAM):
    return math.sqrt(gam * R * T / m)


# ---- pipe -----------------------------------------------------------------
# [start: friction]
def friction(Re, rel):
    """Darcy friction factor: exact for laminar flow, Colebrook for turbulent flow.
    rel = roughness height / diameter."""
    if Re < 2000:
        return 64 / Re
    x = 8.0                                   # x = 1/sqrt(f), a first guess
    for _ in range(50):
        x = -2 * math.log10(rel / 3.7 + 2.51 * x / Re)
    return 1 / x**2
# [end: friction]


def haaland(Re, rel):
    return (-1.8 * math.log10((rel / 3.7) ** 1.11 + 6.9 / Re)) ** -2


def area(D):
    return math.pi * D * D / 4


def laminar_drop(Q, L, D, mu):
    """Hagen-Poiseuille: 128 mu L Q / (pi D^4)."""
    return 128 * mu * L * Q / (math.pi * D**4)


def line(n, P1, D, L, equiv, K, rough, T=T):
    """Constant-density estimate of the pressure lost in a pipe line.
    n mol/s, equiv = sum of equivalent lengths / D, K = sum of other coefficients."""
    rho, mu = density(P1, T), viscosity(T)
    v = n * M / rho / area(D)
    Re = rho * v * D / mu
    f = friction(Re, rough / D)
    total = f * (L / D + equiv) + K
    q = rho * v * v / 2
    return {"v": v, "Re": Re, "f": f, "q": q, "total": total, "dp": total * q,
            "straight": f * L / D * q, "fittings": (f * equiv + K) * q}


def isothermal(n, P1, D, total, T=T):
    """Outlet pressure of an isothermal pipe with friction; None if impossible."""
    g2 = (n * M / area(D)) ** 2 * R * T / M

    def miss(P2):
        return P1**2 - P2**2 - g2 * (total + 2 * math.log(P1 / P2))
    lo, hi = math.sqrt(g2), P1               # below sqrt(g2) the flow cannot exist
    if miss(lo) < 0:
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if miss(mid) > 0 else (lo, mid)
    return (lo + hi) / 2


# ---- nozzle and valve ------------------------------------------------------
def critical_ratio(gam=GAM):
    return (2 / (gam + 1)) ** (gam / (gam - 1))


def nozzle(P1, P2, T=T, m=M, gam=GAM):
    """Isentropic mass flux (kg/m2/s) through the smallest section."""
    r = max(P2 / P1, critical_ratio(gam))
    return P1 * math.sqrt(m / (R * T)) * math.sqrt(
        2 * gam / (gam - 1) * (r ** (2 / gam) - r ** ((gam + 1) / gam)))


# [start: valve]
def valve_mass_flow(Kv, P1, P2, xT, T=T, m=M, gam=GAM):
    """kg/s through a valve. P in Pa (absolute), Kv in m3/h."""
    limit = gam / 1.4 * xT                    # x cannot act beyond this value
    x = min((P1 - P2) / P1, limit)
    Y = 1 - x / (3 * limit)
    rho1 = density(P1, T, m)
    return math.sqrt(1000 * rho1 * x * P1 / 1e5) * Kv * Y / 3600
# [end: valve]


def line_and_valve(P1, D, total, Kv, xT, T=T):
    """Flow (mol/s) and pressure before a CHOKED valve at the end of an isothermal line.
    The valve passes a flow proportional to its inlet pressure; the line must deliver it."""
    per_pa = valve_mass_flow(Kv, 1e5, 0, xT, T) / M / 1e5
    lo, hi = 0.0, per_pa * P1
    for _ in range(200):
        n = (lo + hi) / 2
        Px = isothermal(n, P1, D, total, T) if n else P1
        lo, hi = (n, hi) if Px and per_pa * Px > n else (lo, n)
    return n, n / per_pa


# ---- bed --------------------------------------------------------------------
# [start: ergun]
def ergun(u, rho, mu, dp=DP, eps=EPS):
    """Viscous and inertial part of the pressure gradient in a bed (Pa/m)."""
    viscous = 150 * mu * (1 - eps) ** 2 / (eps**3 * dp**2) * u
    inertial = 1.75 * rho * (1 - eps) / (eps**3 * dp) * u * u
    return viscous, inertial


def lift_velocity(P, T=T, dp=DP, eps=EPS, rho_p=RHO_P):
    """Superficial velocity at which the pressure gradient carries the grains."""
    rho, mu = density(P, T), viscosity(T)
    a, b = ergun(1.0, rho, mu, dp, eps)       # b u^2 + a u = weight
    weight = (1 - eps) * (rho_p - rho) * G0
    return (-a + math.sqrt(a * a + 4 * b * weight)) / (2 * b)
# [end: ergun]


def wen_yu(P, T=T, dp=DP, rho_p=RHO_P):
    rho, mu = density(P, T), viscosity(T)
    Ar = rho * (rho_p - rho) * G0 * dp**3 / mu**2
    return (math.sqrt(33.7**2 + 0.0408 * Ar) - 33.7) * mu / (rho * dp), Ar


def bed(n, P, D, mass, T=T):
    rho, mu = density(P, T), viscosity(T)
    L = mass / ((1 - EPS) * RHO_P * area(D))
    u = n * R * T / P / area(D)
    a, b = ergun(u, rho, mu)
    return {"L": L, "u": u, "visc": a, "inert": b, "grad": a + b, "dp": (a + b) * L,
            "ratio": u / lift_velocity(P, T), "Rep": rho * u * DP / mu / (1 - EPS)}
