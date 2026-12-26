"""Chapter 26: the product tank (receiver) at low pressure, ideal gas, one temperature."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
VN = R * 273.15 / 101325
BAR = 1e5


def mols(nm3h):
    """Nm3/h -> mol/s."""
    return nm3h / VN / 3600


def ripple(n_out, phi, t_half, V, T):
    """Pa: swing of the tank pressure when the product comes only for the fraction phi of t_half."""
    return R * T * n_out * (1 - phi) * t_half / V


def simulate(n_out, phi, t_half, V, T, P0, halves=4, dt=1e-3):
    """The balance V dP/dt = R T (n_in - n_out), step by step. Returns highest - lowest P."""
    P, t, hi, lo = P0, 0.0, -1.0, 1e30
    for _ in range(int(round(halves * t_half / dt))):
        n_in = n_out / phi if (t % t_half) < phi * t_half else 0.0
        P += R * T / V * (n_in - n_out) * dt
        t += dt
        hi, lo = max(hi, P), min(lo, P)
    return hi - lo


def usable(V, P1, P2, T, Zm=1.0):
    """mol between two absolute pressures."""
    return V * (P1 - P2) / (Zm * R * T)


def on_off(n_plant, n_dem, V, band, T):
    """(run time, idle time) in s of a plant that starts and stops at two tank pressures."""
    n = V * band / (R * T)
    return n / (n_plant - n_dem), n / n_dem


def starts_max(n_plant, V, band, T):
    """1/s: largest number of starts, at n_dem = n_plant/2."""
    return R * T * n_plant / (4 * V * band)


def discharge(V, P1, P2, T0, hA, n_out, dt=0.01, gamma=1.4):
    """Seconds until P2 with heat from the wall (at T0): d(n Cv T)/dt = hA (T0 - T) - n_out Cp T."""
    cv = R / (gamma - 1)
    n, T, t = P1 * V / (R * T0), T0, 0.0
    while n * R * T / V > P2:
        T += (hA * (T0 - T) - n_out * R * T) / (n * cv) * dt
        n -= n_out * dt
        t += dt
    return t, T


def adiabatic_time(V, P1, P2, T, n_out, gamma=1.4):
    """s: the same without heat from the wall; the gas that stays keeps P v^gamma."""
    return P1 * V / (R * T) * (1 - (P2 / P1) ** (1 / gamma)) / n_out


def start_pressure(V, P_min, T, n_out, t_start):
    """Pa: tank pressure that carries the demand until the started plant delivers."""
    return P_min + R * T * n_out * t_start / V


def equal_pressure(V1, P1, V2, P2):
    """Two vessels joined, same temperature, ideal gas."""
    return (V1 * P1 + V2 * P2) / (V1 + V2)


def pipe_volume(sections):
    """m3; sections = [(length m, inside diameter m), ...]"""
    return sum(math.pi / 4 * d**2 * L for L, d in sections)


def tank_shape(V, D):
    """(shell length m, inside surface m2) of one tank of bore D with two 2:1 elliptical heads.
    One head: volume pi D^3/24; surface pi D^2/4 (1 + (1 - e^2)/e artanh e), e = sqrt(3)/2."""
    e = math.sqrt(3) / 2
    head = math.pi * D**2 / 4 * (1 + (1 - e * e) / e * math.atanh(e))
    L = (V - math.pi * D**3 / 12) / (math.pi * D**2 / 4)
    return L, math.pi * D * L + 2 * head
