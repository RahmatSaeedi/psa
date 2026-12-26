"""Chapter 26: oxygen at cylinder pressure. A virial equation fitted to the NIST densities,
and the internal energy that follows from it without any energy data.

    Z = P/(rho R T) = 1 + B rho + C rho^2,   B = b0 + b1/T + b2/T^2,   C = c0 + c1/T + c2/T^2
"""
from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
CP = constant("cp_oxygen_298")
CV = CP - R
VN = R * 273.15 / 101325            # m3 of one mole in the reference state
BAR = 1e5


def nist():
    with open(os.path.join(HERE, "nist_o2.csv"), encoding="utf-8") as fh:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]


DATA = nist()


def _fit():
    """Least squares: (Z - 1)/rho is linear in the six constants. Densities only."""
    a, y = [], []
    for r in DATA:
        T, rho = r["T_K"], r["rho_mol_L"] * 1000
        a.append([1, 1 / T, 1 / T**2, rho, rho / T, rho / T**2])
        y.append((r["P_bar"] * BAR / (rho * R * T) - 1) / rho)
    w = np.array([r["rho_mol_L"] for r in DATA])          # equal weight to errors of Z
    a, y = np.array(a), np.array(y)
    scale = np.abs(a).max(axis=0)
    x, *_ = np.linalg.lstsq(a / scale * w[:, None], y * w, rcond=None)
    return [float(v) for v in x / scale]


K = _fit()


# [start: virial]
def B(T):
    """Second virial coefficient (m3/mol)."""
    return K[0] + K[1] / T + K[2] / T**2


def C(T):
    """Third virial coefficient (m6/mol2)."""
    return K[3] + K[4] / T + K[5] / T**2


def Z(rho, T):
    return 1 + B(T) * rho + C(T) * rho**2


def u_res(rho, T):
    """Internal energy (J/mol) minus that of the ideal gas:
    -R T^2 (B' rho + C' rho^2/2)."""
    dB = -K[1] / T**2 - 2 * K[2] / T**3
    dC = -K[4] / T**2 - 2 * K[5] / T**3
    return -R * T**2 * (dB * rho + dC * rho**2 / 2)
# [end: virial]


def density(P, T):
    """mol/m3 at P (Pa) and T (K): Newton steps for P = Z(rho, T) rho R T."""
    b, c, x = B(T), C(T), P / (R * T)
    rho = x
    for _ in range(50):
        step = (rho * (1 + b * rho + c * rho**2) - x) / (1 + 2 * b * rho + 3 * c * rho**2)
        rho -= step
        if abs(step) < 1e-11 * rho:
            break
    return rho


def u(rho, T, T0=293.15):
    """J/mol, zero for the ideal gas at T0; ideal heat capacity constant."""
    return CV * (T - T0) + u_res(rho, T)


def h(P, T, T0=293.15):
    rho = density(P, T)
    return u(rho, T, T0) + P / rho


def pressure(rho, T):
    return Z(rho, T) * rho * R * T


def vdp(P1, P2, T, n=1000):
    """Isothermal reversible flow work, integral of v dP (J/mol)."""
    x = math.log(P2 / P1)
    s = 0.0
    for i in range(n):
        P = P1 * math.exp((i + 0.5) / n * x)
        s += P / density(P, T)
    return s * x / n
