"""Chapter 24: compressor, air receiver, cooler, dryer, filters and oil. Functions only;
line24.py prints the numbers of the chapter. SI inside (Pa, K, mol, J, s) unless a name says so;
temperatures called t are in Celsius."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402
from ch05 import thermo5 as t5  # noqa: E402

R, CP, T0, P0, MW = t5.R, t5.CP, t5.T0, 101325.0, t5.MW
K = t5.K                                    # 2/7
MOL_NM3 = P0 / (R * T0)                     # mol per Nm3
KB = 1.380649e-23
psat, dew_point, omega = t5.psat, t5.dew_point, t5.humidity_ratio
CPW = constant("cp_water_vapour_298")      # J/(mol K)


# [start: intake]
def intake(nm3h, P1, t1, p_w):
    """Volume of moist air (m3/h at the intake) that holds nm3h of DRY air."""
    return nm3h * P0 / (P1 - p_w) * (t1 + T0) / T0


def plate(nm3h, P1, t1, p_w, dp_filter, loss, tolerance):
    """The same with the drop of the intake filter, air lost before the beds
    and the test tolerance of the maker."""
    y = p_w / P1                            # a filter lowers both pressures alike
    P = P1 - dp_filter
    return intake(nm3h, P, t1, y * P) / ((1 - loss) * (1 - tolerance))
# [end: intake]


def recirculated(x, y_air, recovery, air_factor):
    """Oxygen fraction at the intake when the part x of the intake is waste gas."""
    g = (1 - recovery) / (1 - 1 / air_factor)
    return (1 - x) * y_air / (1 - x * g)


# ---- part load --------------------------------------------------------------
def load_unload(x, x0):
    """Mean power / full power when the machine runs loaded for the share x of the time."""
    return x0 + (1 - x0) * x


def straight(points):
    """Least-squares line through (x, y): intercept, slope."""
    n = len(points)
    mx, my = sum(p[0] for p in points) / n, sum(p[1] for p in points) / n
    b = sum((x - mx) * (y - my) for x, y in points) / sum((x - mx) ** 2 for x, _ in points)
    return my - b * mx, b


# ---- receiver ---------------------------------------------------------------
# [start: receiver]
def cycle_times(V, dP, T, n_c, n):
    """Loaded and unloaded time (s) of a compressor n_c (mol/s) that feeds a use n."""
    stored = V * dP / (R * T)               # mol between the two pressures
    return stored / (n_c - n), stored / n


def smallest_receiver(n_c, T, dP, t_min):
    """Volume (m3) that keeps the load cycle at least t_min long at any use."""
    return R * T * n_c * t_min / (4 * dP)


def pulse_receiver(times, flows, T, dP):
    """Volume (m3) that feeds a pulsing use from its mean flow: the range of the
    running surplus, in mol, turned into a volume. flows[i] holds from times[i]."""
    dt = [b - a for a, b in zip(times, times[1:])]
    mean = sum(f * h for f, h in zip(flows, dt)) / sum(dt)
    level, low, high, path = 0.0, 0.0, 0.0, [0.0]
    for f, h in zip(flows, dt):
        level += (mean - f) * h
        low, high = min(low, level), max(high, level)
        path.append(level)
    return (high - low) * R * T / dP, mean, path
# [end: receiver]


# ---- liquid water -----------------------------------------------------------
def viscosity(T):
    """Pa s, Sutherland form of the U.S. Standard Atmosphere (chapter 6)."""
    return 1.458e-6 * T**1.5 / (T + 110.4)


def settling(d, a, T, rho=1000.0):
    """Stokes velocity (m/s) of a drop of diameter d under the acceleration a."""
    return rho * d**2 * a / (18 * viscosity(T))


def smallest_drop(u, a, T, rho_air, rho=1000.0, corrected=False):
    """Diameter (m) of the drop that moves at u (m/s) under the acceleration a: Stokes, or
    with the usual larger drag 1 + 0.15 Re^0.687; and its Reynolds number."""
    mu, extra = viscosity(T), 1.0
    for _ in range(200 if corrected else 1):
        d = math.sqrt(18 * mu * u * extra / (rho * a))
        re = rho_air * u * d / mu
        extra = 1 + 0.15 * re**0.687 if corrected else 1.0
    return d, re


def drain_flow(d, P, T, cd=1.0):
    """mol/s of air through an open drain of bore d (m), choked (chapter 6)."""
    g = t5.GAMMA
    M = constant("molar_mass_dry_air")
    return cd * math.pi / 4 * d**2 * P * math.sqrt(g / (R * T * M)) * (2 / (g + 1)) ** ((g + 1) / (2 * (g - 1)))


# ---- refrigerated dryer -------------------------------------------------------
# [start: dryer]
def dryer_heat(t_in, w_in, t_pdp, P, approach):
    """Heat (J per mol of dry air) that the refrigerant must take: the outlet air
    leaves `approach` K colder than the inlet; the rest is condensed water."""
    w_out = min(w_in, omega(psat(t_pdp), P))
    latent = t5.latent_ref((t_in + t_pdp) / 2 + T0)
    return CP * approach + w_out * CPW * approach + (w_in - w_out) * latent


def dryer_factor(t_in, P, approach=8.75, t_pdp=3.0, saturated=True, w_in=None, share=False):
    """Air flow at these conditions / rated flow (35 C, 8 bar absolute) for one duty.
    share=True: the approach stays a fixed part of t_in - t_pdp."""
    a = approach * (t_in - t_pdp) / 32.0 if share else approach
    w = omega(psat(t_in), P) if saturated else w_in
    rated = dryer_heat(35.0, omega(psat(35.0), 8e5), 3.0, 8e5, approach)
    return rated / dryer_heat(t_in, w, t_pdp, P, a)
# [end: dryer]


def approach_from_plate(nm3_20c, rejected, electric, P=8e5):
    """Outlet approach (K) hidden in a data sheet: flow in m3/h at 20 C and 1 bar,
    heat rejected and electric power in W."""
    n = nm3_20c / 3600 * 1e5 / (R * 293.15)
    w1, w2 = omega(psat(35), P), omega(psat(3), P)
    latent = (w1 - w2) * t5.latent_ref(19 + T0)
    return (rejected - electric) / n, latent, ((rejected - electric) / n - latent) / (CP + w2 * CPW)


def interpolate(x, xs, ys):
    for (a, b), (c, d) in zip(zip(xs, xs[1:]), zip(ys, ys[1:])):
        if a <= x <= b:
            return c + (d - c) * (x - a) / (b - a)
    raise ValueError(x)


def overloaded(duty, t_in, w_in, P, share, approach=None):
    """Outlet dew point (C) when only `duty` J per mol of dry air can be removed;
    the approach is the part `share` of t_in - t_pdp, or fixed when `approach` is given."""
    lo, hi = 3.0, t_in
    for _ in range(60):
        mid = (lo + hi) / 2
        app = share * (t_in - mid) if approach is None else approach
        if dryer_heat(t_in, w_in, mid, P, app) > duty:
            lo = mid
        else:
            hi = mid
    return hi


# ---- fibrous filter (Wang 2013, eqs 1 to 12) -----------------------------------
# [start: filter]
def slip(d, T, P):
    """Cunningham correction: a drop smaller than the free path slips between molecules."""
    free = 6.63e-8 * P0 / P * viscosity(T) / 1.789e-5 * math.sqrt(T / 288.15)
    kn = 2 * free / d
    return 1 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))


def fibre(d, d_f, c, U, T, P, rho=880.0):
    """Efficiencies of one fibre: diffusion, interception, both together, inertia."""
    mu, C = viscosity(T), slip(d, T, P)
    D = KB * T * C / (3 * math.pi * mu * d)
    Pe, r = d_f * U / D, d / d_f
    Ku = -0.5 * math.log(c) - 0.75 - 0.25 * c**2 + c
    e_d = 2.7 * Pe ** (-2 / 3)
    e_r = (1 + r) / (2 * Ku) * (2 * math.log(1 + r) - 1 + c + (1 / (1 + r)) ** 2 * (1 - c / 2)
                                - c / 2 * (1 + r) ** 2)
    e_dr = 1.24 * r ** (2 / 3) / math.sqrt(Ku * Pe)
    stk = rho * d**2 * C * U / (18 * mu * d_f)
    s = min(r, 0.4)                         # assumed end of the correlation; its last value is kept
    e_i = max(0.0, ((29.6 - 28 * c**0.62) * s**2 - 27.5 * s**2.8) * stk / (2 * Ku) ** 2)
    return e_d, e_r, e_dr, e_i


def penetration(e, d_f, c, thick):
    """Part of the drops that leaves a layer of fibres, from eta of one fibre."""
    return math.exp(-4 * c * e * thick / (math.pi * d_f * (1 - c)))


def layer_drop(d_f, c, thick, U, T):
    """Pressure drop (Pa) of the dry layer, Davies' correlation."""
    return viscosity(T) * thick * U * 64 * c**1.5 * (1 + 56 * c**3) / d_f**2
# [end: filter]


# ---- oil ----------------------------------------------------------------------
def vapour_ratio(t2, t1, heat):
    """Saturated oil vapour (mass per Nm3) at t2 / at t1, constant heat of vaporisation."""
    return math.exp(-heat / R * (1 / (t2 + T0) - 1 / (t1 + T0)))


def heat_from_ratio(ratio, t2, t1):
    return R * math.log(ratio) / (1 / (t1 + T0) - 1 / (t2 + T0))


# ---- price of pressure -----------------------------------------------------------
def pressure_price(P1, P2, stages=1):
    """Relative rise of the compression work per Pa of outlet pressure."""
    k, r = K / stages, P2 / P1
    return k * r**k / ((r**k - 1) * P2)


def isothermal_price(P1, P2):
    return 1 / (P2 * math.log(P2 / P1))
