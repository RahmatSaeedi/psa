"""Chapter 42: the hand formulas of fault diagnosis. Only numpy.

SI units, pressures absolute, unless a name says otherwise.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
MOL = 101325 / (R * 273.15)                        # mol per Nm3
Y_AIR = 100 * constant("air_oxygen")               # %


# ---- a: is the reading true? ----
def diluted(y, share, y_air=Y_AIR):
    """Reading (%) when `share` of the sample flow is air that leaked in."""
    return (1 - share) * y + share * y_air


def leak_share(y, reading, y_air=Y_AIR):
    return (y - reading) / (y - y_air)


def z_score(a, b, u_a, u_b):
    """Difference of two readings over its standard uncertainty."""
    return (a - b) / math.hypot(u_a, u_b)


# ---- b: load or fault? ----
def purity_floor(y0, extra, y_air=Y_AIR):
    """Purity if the product flow grows by the share `extra` and every extra mole
    has the composition of air: no healthy bed does worse."""
    return (y0 + extra * y_air) / (1 + extra)


# ---- c: leak and compressor ----
def choked(size, P):
    """mol/(s m2) through a leak of conductance `size`, mol/(s Pa m2)."""
    return size * P


def leak_share_of_air(x, open_size, P, air, t_ad, t_cycle):
    """lambda: mean leak over the cycle / air use of the healthy plant."""
    return x * choked(open_size, P) * t_ad / t_cycle / air


def receiver_ratio(spare, leak):
    """P / setpoint in the steady state; both arguments are shares of the healthy
    air use, which is taken proportional to pressure."""
    return min(1.0, (1 + spare) / (1 + leak))


# ---- d: symmetry ----
def split(one, two):
    """(common part, half difference) of a signal of bed 1 and bed 2."""
    return (one + two) / 2, (one - two) / 2


# ---- e: a closed bed under pressure ----
class ClosedBed:
    """Per m3 of bed: gas in the voids plus adsorbed gas (one Langmuir term B for a
    gas of constant composition)."""

    def __init__(self, y=(0.7808, 0.2095 + 0.0093), T=298.15):
        eb, ep = constant("psa_bed_porosity"), constant("psa_pellet_porosity")
        self.T, self.eps = T, eb + (1 - eb) * ep
        self.rho = (1 - eb) * constant("psa_pellet_density")
        self.qmax = constant("lilsx_saturation")
        self.heat = (constant("lilsx_n2_heat"), constant("lilsx_o2_heat"))
        b = [constant(f"lilsx_{g}_b0") / 1000 * math.exp(q / (R * T))
             for g, q in zip(("n2", "o2"), self.heat)]
        self.parts = [yi * bi for yi, bi in zip(y, b)]
        self.B = sum(self.parts)                    # 1/Pa
        self.Q = sum(p * q for p, q in zip(self.parts, self.heat)) / self.B

    def content(self, P):
        return self.eps * P / (R * self.T) + self.rho * self.qmax * self.B * P / (1 + self.B * P)

    def ratio(self, P):
        """dn(adsorbed)/dP over dn(gas)/dP."""
        return self.rho * self.qmax * self.B * R * self.T / (self.eps * (1 + self.B * P)**2)

    def leak_time(self, P1, P2, size_per_volume):
        """Seconds from P1 to P2 through a choked leak of `size_per_volume`,
        mol/(s Pa) per m3 of bed."""
        def F(P):
            x = self.B * P
            return (self.eps / (R * self.T) * math.log(P)
                    + self.rho * self.qmax * self.B * (math.log(x / (1 + x)) + 1 / (1 + x)))
        return (F(P1) - F(P2)) / size_per_volume

    def empty_time(self, P1, P2, size_per_volume):
        """The same if the zeolite held nothing."""
        return self.eps / (R * self.T) * math.log(P1 / P2) / size_per_volume

    def per_kelvin(self, P):
        """dP/dT (Pa/K) of a closed bed without any leak."""
        k = self.ratio(P)
        return P / self.T * (1 + k * self.Q / (R * self.T)) / (1 + k)


# ---- g: pressure drop, part 1 ----
def nitrogen_b(T):
    """Langmuir constant of nitrogen, 1/Pa."""
    return constant("lilsx_n2_b0") / 1000 * math.exp(constant("lilsx_n2_heat") / (R * T))


def slope_ratio(b, p_high, p_low):
    return ((1 + b * p_high) / (1 + b * p_low))**2


# ---- f: dead height ----
def saturation_pressure(t_c):
    """Pa over liquid water, Magnus form (Ch 5)."""
    return 610.94 * math.exp(17.625 * t_c / (243.04 + t_c))


def dead_speed(feed, y_w, w, rho_b, kept=1.0):
    """m/s: feed in mol/(s m2), w = kg water per kg zeolite."""
    return kept * feed * y_w * 0.018015 / (rho_b * w)


# ---- g: pressure drop ----
def ergun(u, eps, d, mu, rho):
    """Pa/m: (viscous, inertial)."""
    return (150 * mu * (1 - eps)**2 * u / (eps**3 * d * d),
            1.75 * rho * (1 - eps) * u * u / (eps**3 * d))


def slow_thermometer(tau, period):
    """Share of a sinusoidal swing that a first-order sensor shows (Ch 27)."""
    return 1 / math.sqrt(1 + (2 * math.pi * tau / period)**2)


def void_powers(eps):
    """d ln(term) / d ln(eps) of the two terms."""
    return -(3 + 2 * eps / (1 - eps)), -(3 + eps / (1 - eps))


# ---- h: signatures ----
# [start: match]
def match(r, s):
    """Measured residuals r and one signature s, both in units of the standard
    uncertainty. Returns (size of the fault, cosine, misfit squared)."""
    r, s = np.asarray(r, float), np.asarray(s, float)
    size = (r @ s) / (s @ s)
    cos = (r @ s) / math.sqrt((r @ r) * (s @ s))
    return size, cos, (r @ r) * (1 - cos**2)
# [end: match]


# ---- j: time ----
def time_to_limit(y, y_lim, rate):
    """Same unit of time as `rate` (loss per unit time, positive)."""
    return (y - y_lim) / rate


def buffer_time(V, P1, P2, T, flow_nm3h):
    """Minutes that a tank feeds `flow_nm3h` while it falls from P1 to P2 (Pa)."""
    normal = V * (P1 - P2) / 101325 * 273.15 / T
    return 60 * normal / flow_nm3h


# ---- e, deeper: the bed cools while it gives gas off ----
def adiabatic_ratio(bed, P):
    """Like bed.ratio, but the heat of desorption comes from the zeolite."""
    k = bed.ratio(P)
    a = k * bed.eps / (R * bed.T) / bed.rho          # dq/dP at constant T
    cs = 1000 * constant("lilsx_heat_capacity")
    chi = a * P * bed.Q**2 / (cs * R * bed.T**2)
    return k / (1 + chi)


def adiabatic_leak_time(bed, P1, P2, size_per_volume, n=2000):
    """Numerical integral of dn/dP / (size P); T stays near its first value."""
    P = np.linspace(P2, P1, n + 1)
    f = [bed.eps / (R * bed.T) * (1 + adiabatic_ratio(bed, p)) / p for p in P]
    h = (P1 - P2) / n
    return h * (sum(f) - (f[0] + f[-1]) / 2) / size_per_volume
