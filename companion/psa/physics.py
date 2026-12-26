"""The closures: isotherm, kinetics, dispersion, friction, valves."""
from __future__ import annotations

import numpy as np

from bookdata import constant

from .parameters import MOLAR_MASS, R

CRITICAL = 0.5            # pressure ratio below which a valve is choked
LAMINAR = 0.999           # above this ratio the flow is linear in dP
MU, DIFF = constant("psa_viscosity"), constant("psa_diffusivity")


# ---- equilibrium -----------------------------------------------------
def affinity(sorbent, T):
    """b (1/Pa) of the three gases, one row per gas."""
    b0 = np.asarray(sorbent.b0)[:, None]
    heat = np.asarray(sorbent.heat)[:, None]
    return b0 * np.exp(heat / (R * np.atleast_1d(T)))


def equilibrium(sorbent, p, T):
    """Extended Langmuir: loadings (mol/kg) at partial pressures p (Pa)."""
    bp = affinity(sorbent, T) * p
    return sorbent.qmax * bp / (1 + bp.sum(axis=0))


# ---- transport -------------------------------------------------------
def viscosity(T):
    """Air, Pa s: power law from the value at 298 K."""
    return MU * (T / 298.15)**0.7


def diffusivity(P, T):
    """Molecular diffusivity of N2 in O2 (m2/s)."""
    return DIFF * (T / 298.15)**1.75 * 101325 / P


def transfer(sorbent, eps_b, u, P, T, rho):
    """1/s: supply of a pellet by film and macropores. LDF k_i = this / K_i,
    where K_i = pellet density x q_i* / c_i."""
    r = sorbent.d_p / 2
    D_m = diffusivity(P, T)
    D_K = 97.0 * sorbent.pore_radius * np.sqrt(T / 28.96)
    D_p = D_m * D_K / (D_m + D_K) / sorbent.tortuosity
    mu = viscosity(T)
    Re = rho * np.abs(u) * sorbent.d_p / mu
    Sc = mu / (rho * D_m)
    k_film = (2 + 1.1 * Sc**(1 / 3) * Re**0.6) * D_m / sorbent.d_p
    return 1 / (r * r / (15 * sorbent.eps_p * D_p) + r / (3 * k_film))


def dispersion(sorbent, bed, u, P, T):
    """D_ax (m2/s); v = u / eps_b is the interstitial velocity."""
    v = np.abs(u) / bed.eps_b
    a = (0.45 + 0.55 * bed.eps_b) * diffusivity(P, T)
    vd = v * sorbent.d_p
    return a + vd * vd / (bed.peclet * (vd + a) + 1e-30)


def ergun_mobility(sorbent, bed, u, T, rho):
    """m2/(Pa s): u = mobility x pressure gradient (|u| from last step)."""
    e, d = bed.eps_b, sorbent.d_p
    viscous = 150 * viscosity(T) * (1 - e)**2 / (e**3 * d * d)
    inertia = 1.75 * rho * (1 - e) / (e**3 * d) * np.abs(u)
    return 1 / (bed.ergun * (viscous + inertia))


# ---- valves ----------------------------------------------------------
def valve_flow(C, P1, P2):
    """mol/s from P1 to P2 (negative if P2 > P1): choked below half the
    upstream pressure, an ellipse above."""
    if P2 > P1:
        return -valve_flow(C, P2, P1)
    r = P2 / P1
    if r <= CRITICAL:
        return C * P1
    if r < LAMINAR:
        return C * P1 * np.sqrt(1 - ((r - CRITICAL) / (1 - CRITICAL))**2)
    edge = np.sqrt(1 - ((LAMINAR - CRITICAL) / (1 - CRITICAL))**2)
    return C * P1 * edge * (1 - r) / (1 - LAMINAR)


def conductance(C, P1, P2):
    """flow / (P1 - P2): how the pressure equation sees a valve."""
    if C == 0:
        return 0.0
    if abs(P1 - P2) < 1e-6 * P1:
        P2 = P1 * (1 - 1e-6)
    return valve_flow(C, P1, P2) / (P1 - P2)


def mass_density(c):
    return MOLAR_MASS @ c
