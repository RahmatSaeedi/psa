"""Chapter 29: formulas of electrical power, start, generator, cooling air, noise and altitude.

SI units inside, except where a name says otherwise (kw, kva, h in m, t in C).
"""
from __future__ import annotations

import math

R = 8.314462618
M_AIR = 0.0289644
CP = 1005.0                      # J/(kg K), dry air (chapter 5)
C = 273.15
S3 = math.sqrt(3)


# --- power ---------------------------------------------------------------
# [start: load]
def load_sum(rows):
    """rows of (input kW, cos phi, share in use) -> P, Q, S in kW, kvar, kVA.
    P and Q are added; the apparent powers are not."""
    P = sum(p * use for p, _, use in rows)
    Q = sum(p * use * math.tan(math.acos(c)) for p, c, use in rows)
    return P, Q, math.hypot(P, Q)


def line_current(kva, volt=400.0):
    return kva * 1000 / (S3 * volt)
# [end: load]


def input_kw(shaft_kw, eta):
    return shaft_kw / eta


def capacitor_kvar(p, cos1, cos2):
    return p * (math.tan(math.acos(cos1)) - math.tan(math.acos(cos2)))


# --- cable ---------------------------------------------------------------
R20 = {25: 0.727, 35: 0.524, 50: 0.387, 70: 0.268, 95: 0.193, 120: 0.153}      # ohm/km, IEC 60228 class 2 copper
R20_PE = {16: 1.15, 25: 0.727, 35: 0.524}
ALPHA = 0.00393                  # 1/K, copper, recalled


def r_hot(r20, t):
    return r20 * (1 + ALPHA * (t - 20))


def drop(current, length, r, x, cosphi):
    """Fall of the line voltage (V); length in m, r and x in ohm/km."""
    s = math.sqrt(1 - cosphi**2)
    return S3 * current * length / 1000 * (r * cosphi + x * s)


def drop_exact(current, length, r, x, cosphi, volt=400.0):
    """The same without the approximation: the receiving phase voltage is taken as volt/sqrt3."""
    z = complex(r, x) * length / 1000
    i = current * complex(cosphi, -math.sqrt(1 - cosphi**2))
    u = volt / S3
    return S3 * (abs(u + i * z) - u)


# --- start ---------------------------------------------------------------
def torque_curve(speed, ts, tb, nb, nn):
    """Torque over rated torque, straight lines between the four points of the catalogue."""
    pts = [(0.0, ts), (nb, tb), (nn, 1.0), (1.0, 0.0)]
    for (a, ta), (b, tb_) in zip(pts, pts[1:]):
        if speed <= b:
            return ta + (tb_ - ta) * (speed - a) / (b - a)
    return 0.0


def run_up(factor, load, J, tn, w0, curve, dt=1e-3, limit=60.0, until=0.95):
    """Time to `until` of the synchronous speed; None if the motor stays behind."""
    w, t = 0.0, 0.0
    while w < until:
        a = (factor * curve(w) - load(w)) * tn / J
        if a <= 0 or t > limit:
            return None
        w += a * dt / w0
        t += dt
    return t


def rotor_fit(rated, start, cosphi, slip):
    """Estimate of R/X of the rotor at rest and of the magnetising current (A) from the plate.

    Active current a(s) = start * s * r * sqrt(1 + r^2)/(r^2 + s^2); reactive current a s/r + magnetising.
    r is the root that gives the rated active current at the rated slip."""
    target, lo, hi = rated * cosphi, 1e-3, 1.0
    for _ in range(80):
        r = (lo + hi) / 2
        if start * slip * r * math.sqrt(1 + r * r) / (r * r + slip * slip) > target:
            lo = r
        else:
            hi = r
    return r, rated * math.sqrt(1 - cosphi**2) - target * slip / r


def running_current(slip, start, r, magnetising):
    """Line current (A) in delta at any slip, same model."""
    a = start * slip * r * math.sqrt(1 + r * r) / (r * r + slip * slip)
    return math.hypot(a, a * slip / r + magnetising)


# [start: dip]
def dip(start_kva, set_kva, x):
    """Fall of the voltage as a fraction, behind the reactance x (per unit of set_kva)."""
    return x / (x + set_kva / start_kva)


def set_for_dip(start_kva, x, d):
    return x * start_kva * (1 - d) / d
# [end: dip]


def dip_exact(start_kva, set_kva, x, cosphi):
    """The same with the resistance of the standing motor kept (complex numbers)."""
    zl = set_kva / start_kva * complex(cosphi, math.sqrt(1 - cosphi**2))
    return 1 - abs(zl / (zl + 1j * x))


# --- altitude ------------------------------------------------------------
def air_pressure(h):
    return 101325.0 * (1 - 0.0065 * h / 288.15) ** (9.80665 * M_AIR / (R * 0.0065))


def density(p, t):
    return p * M_AIR / (R * (t + C))


ABB_H = [(1000, 100), (1500, 96), (2000, 92), (2500, 88), (3000, 84), (3500, 80), (4000, 76)]
ABB_T = [(30, 107), (40, 100), (45, 96.5), (50, 93), (55, 90), (60, 86.5), (70, 79), (80, 70)]


def table(tab, x):
    if x <= tab[0][0]:
        return tab[0][1]
    for (a, ya), (b, yb) in zip(tab, tab[1:]):
        if x <= b:
            return ya + (yb - ya) * (x - a) / (b - a)
    raise ValueError(x)


def motor_factor(h, fixed, m=0.8, t=40.0, rise=80.0):
    """Largest output over the output at 1000 m and 40 C. Losses = fixed + (1 - fixed) k^2, carried
    away in proportion to density^m and to the allowed rise. The density falls with t as well."""
    ratio = (density(air_pressure(max(h, 1000)), t) / density(air_pressure(1000), 40.0)) ** m * (rise + 40 - t) / rise
    return math.sqrt((ratio - fixed) / (1 - fixed))


def alternator_factor(h, t):
    return 1 - 0.03 * max(h - 1000, 0) / 500 - 0.03 * max(t - 40, 0) / 5


def engine_factor(h, t):
    return 1 - 0.015 * h / 100 - 0.005 * max(t - 25, 0) / 5


def room_absorption(surfaces):
    """Equivalent absorption area (m2): sum of area times coefficient."""
    return sum(a * s for s, a in surfaces)


def air_for_waste(waste, y_waste, y_air, y_min):
    """Fresh air that keeps the oxygen of the room at y_min; same unit as waste."""
    return waste * (y_min - y_waste) / (y_air - y_min)


# --- room ----------------------------------------------------------------
def air_flow(q_kw, rise, p, t):
    """Outdoor air (m3/s) that carries q_kw with a rise of `rise` kelvin."""
    return q_kw * 1000 / (density(p, t) * CP * rise)


def add_levels(levels):
    return 10 * math.log10(sum(10 ** (x / 10) for x in levels))


def level_outdoor(lw, r):
    """Half sphere above hard ground."""
    return lw - 10 * math.log10(2 * math.pi * r * r)


# --- tank ----------------------------------------------------------------
def adiabatic_share(high, low, gamma=1.4):
    """Gas that leaves between two absolute pressures if the rest gets no heat, over the gas at constant temperature:
    (1 - r^(1/gamma))/(1 - r), r = low/high."""
    r = low / high
    return (1 - r ** (1 / gamma)) / (1 - r)


# --- compressor ----------------------------------------------------------
def normal_flow(v, p, pw, t):
    """Dry Nm3/h of v m3/h sucked in at p and water pressure pw (Pa) and t (C)."""
    return v * (p - pw) / 101325.0 * C / (t + C)


def stage_power(v, p1, p2, eta, k=2 / 7):
    """Shaft power (kW) of one adiabatic stage that sucks v m3/h at p1."""
    return p1 * v / 3600 / k * ((p2 / p1) ** k - 1) / eta / 1000
