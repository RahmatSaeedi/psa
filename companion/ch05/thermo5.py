"""Chapter 5: heat, work, compression and humid air. Functions only; the numbers of the
chapter are printed by chapter5.py. SI units inside (Pa, K, mol, J)."""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
CP = 3.5 * R                # J/(mol K), two-atom molecules that move and rotate
CV = 2.5 * R
GAMMA = CP / CV             # 1.4
K = (GAMMA - 1) / GAMMA     # 2/7
MW = constant("molar_mass_water")
T0 = 273.15


# ---- compression ----------------------------------------------------------------
# [start: compress]
def hot(T1, ratio):
    """Temperature (K) after adiabatic, reversible compression by the pressure ratio."""
    return T1 * ratio**K


def stage_work(T1, ratio, eta=1.0):
    """Shaft work (J/mol) of one stage with isentropic efficiency eta."""
    return CP * (hot(T1, ratio) - T1) / eta


def staged_work(T1, ratio, stages, eta=1.0):
    """The same for equal stages; the gas is cooled back to T1 between them."""
    return stages * stage_work(T1, ratio ** (1 / stages), eta)


def isothermal_work(T1, ratio):
    return R * T1 * math.log(ratio)
# [end: compress]


# ---- water ------------------------------------------------------------------------
TC, PC, RHOC = 647.096, 22.064e6, 322.0     # Wagner and Pruss 1993, section 2


def psat_ref(T):
    """Vapour pressure (Pa) of water, Wagner and Pruss 1993, eq (1); 273.16 K and above."""
    x = 1 - T / TC
    a = ((-7.85951783, 1), (1.84408259, 1.5), (-11.7866497, 3), (22.6807411, 3.5),
         (-15.9618719, 4), (1.80122502, 7.5))
    return PC * math.exp(TC / T * sum(c * x**n for c, n in a))


def latent_ref(T):
    """Heat of vaporisation (J/mol) from the same source: T (v''-v') dp/dT."""
    x, h = 1 - T / TC, 1e-3
    b = ((1.99274064, 1 / 3), (1.09965342, 2 / 3), (-0.510839303, 5 / 3), (-1.75493479, 16 / 3),
         (-45.5170352, 43 / 3), (-6.74694450e5, 110 / 3))
    c = ((-2.03150240, 2 / 6), (-2.68302940, 4 / 6), (-5.38626492, 8 / 6), (-17.2991605, 18 / 6),
         (-44.7586581, 37 / 6), (-63.9201063, 71 / 6))
    liquid = RHOC * (1 + sum(k * x**n for k, n in b))
    vapour = RHOC * math.exp(sum(k * x**n for k, n in c))
    slope = (psat_ref(T + h) - psat_ref(T - h)) / (2 * h)
    return T * (1 / vapour - 1 / liquid) * slope * MW / 1000


# [start: water]
def psat(t):
    """Vapour pressure of water (Pa) at t (Celsius); Magnus form, -40 to 50 C."""
    return 610.94 * math.exp(17.625 * t / (t + 243.04))


def dew_point(p_water):
    """Temperature (Celsius) at which this partial pressure (Pa) saturates the air."""
    x = math.log(p_water / 610.94)
    return 243.04 * x / (17.625 - x)


def humidity_ratio(p_water, P):
    """mol of water vapour per mol of dry air."""
    return p_water / (P - p_water)
# [end: water]


def magnus_latent(T):
    """Heat of vaporisation hidden in the Magnus form: R T^2 d ln(psat)/dT."""
    return R * 17.625 * 243.04 * (T / (T - T0 + 243.04))**2


def psat_ice(t):
    """Vapour pressure (Pa) over ice at t (Celsius), -80 to 0 C; Alduchov and Eskridge 1997, eq (27)."""
    return 611.21 * math.exp(22.587 * t / (t + 273.86))


def frost_point(p_water):
    """Temperature (Celsius) at which this partial pressure (Pa) is in equilibrium with ice."""
    x = math.log(p_water / 611.21)
    return 273.86 * x / (22.587 - x)


def enhancement(t, P):
    """Partial pressure of vapour in saturated air / vapour pressure of pure water: the fits (20), (22)
    and (24) of Alduchov and Eskridge 1997. Made near atmospheric pressure."""
    h, e = P / 100, psat(t) / 100
    f24 = 1 + 1e-4 * e / (273 + t) * ((38 + 173 * math.exp(-t / 43)) * (1 - e / h)
                                     - (6.339 + 4.28 * math.exp(-t / 107)) * (1 - h / e))
    return 1.00071 * math.exp(4.5e-6 * h), 1.0007 + 3.46e-6 * h, f24


def boiling_point(P, T0=373.15):
    """Temperature (K) at which the vapour pressure equals P, integrated Clausius-Clapeyron from T0."""
    return 1 / (1 / T0 - R / latent_ref(T0) * math.log(P / psat_ref(T0)))


def doubling(T):
    """Warming (K) that doubles the vapour pressure near T."""
    return math.log(2) * R * T**2 / latent_ref(T)


# ---- the sample compressor ----------------------------------------------------------
# [start: machine]
def machine(P1, P2, t1, phi, dry, eta, stages=2, cp_water=CP):
    """Compressor with a cooler after every stage that brings the air back to t1 (C).
    dry = mol/s of dry air. Returns shaft power and heat of the coolers (W), and the
    condensate of every cooler (mol/s)."""
    T1, r = t1 + T0, (P2 / P1) ** (1 / stages)
    w, P = humidity_ratio(phi * psat(t1), P1), P1
    power, heat, drops = 0.0, 0.0, []
    for _ in range(stages):
        cp = (CP + w * cp_water) / (1 + w)
        rise = (T1 * r ** (R / cp) - T1) / eta
        work = dry * (1 + w) * cp * rise
        P *= r
        left = min(w, humidity_ratio(psat(t1), P))
        drops.append(dry * (w - left))
        power += work
        heat += work + drops[-1] * latent_ref(T1)
        w = left
    return power, heat, drops, w
# [end: machine]


# ---- altitude -------------------------------------------------------------------------
P_SEA = constant("standard_sea_level_pressure")


T_SEA, LAPSE = constant("standard_sea_level_temperature"), constant("standard_lapse_rate")
AIR_EXPONENT = constant("standard_gravity") * constant("molar_mass_dry_air") / (R * LAPSE)


def air_pressure(height):
    """Standard-atmosphere pressure (Pa) at a height (m) below 11 km."""
    return P_SEA * (1 - LAPSE * height / T_SEA) ** AIR_EXPONENT
