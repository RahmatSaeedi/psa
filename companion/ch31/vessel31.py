"""Chapter 31: relations for a vertical adsorber vessel. Units: MPa, mm, N; stress range in MPa.

Every function is one displayed equation of the chapter (see report31.py for the numbers).
"""
from __future__ import annotations

import math


# ---- membrane stresses (lessons a, b) ---------------------------------------
def hoop(P, D, t):
    return P * D / (2 * t)


def axial(P, D, t):
    return P * D / (4 * t)


def ellipse_radii(r, a, b):
    """Meridional and circumferential radius of curvature of an ellipsoid at distance r from its axis."""
    r2 = math.sqrt(a ** 4 / b ** 2 + r * r * (1 - a * a / (b * b)))
    return r2 ** 3 * b * b / a ** 4, r2


def head_stress(P, r, a, b, t):
    """(meridional, hoop) membrane stress of an ellipsoidal head."""
    r1, r2 = ellipse_radii(r, a, b)
    s1 = P * r2 / (2 * t)
    return s1, r2 * (P / t - s1 / r1)


def flat_plate(P, R, sigma):
    """Round flat plate, edge free to turn: wall for the mean bending stress sigma on a diameter."""
    return R * math.sqrt(P / sigma)


def head_area(d):
    """Surface of a 2:1 head (half an ellipsoid, a = 2 b) of diameter d: 1.084 d^2 = 1.380 pi d^2/4."""
    k = math.sqrt(0.75)
    return math.pi * d * d / 4 * (1 + 0.25 / k * math.atanh(k))


# ---- junction of the shell and a 2:1 head: beam on an elastic foundation -----
def junction(x, R, t, nu=0.3, mismatch=2.0):
    """Shell side, in units of P R / t at distance x: (hoop, axial at the inner or outer face, larger one).
    mismatch: free radial growth of shell minus head, in units of P R^2/(E t)."""
    beta = (3 * (1 - nu * nu)) ** .25 / math.sqrt(R * t)
    y = beta * x
    w = mismatch / 2 * math.exp(-y) * math.cos(y)              # inward pull, units P R^2/(E t)
    moment = mismatch / 4 * math.exp(-y) * math.sin(y) / beta ** 2  # units P
    bend = 6 * moment / t ** 2 / (R / t)
    return 1 - w + nu * bend, 0.5 + bend


# ---- thick wall and the code form (lesson c) --------------------------------
def lame(P, Ri, Ro, r):
    k = P * Ri ** 2 / (Ro ** 2 - Ri ** 2)
    return k * (1 - Ro ** 2 / r ** 2), k * (1 + Ro ** 2 / r ** 2)      # radial, hoop


def t_thin(P, R, SE):
    return P * R / SE


def t_lame(P, R, SE):
    return R * (math.sqrt((SE + P) / (SE - P)) - 1)


# [start: code]
def t_shell(P, R, SE):
    """Cylinder, inside radius R: hoop stress governs."""
    return P * R / (SE - 0.6 * P)


def t_head(P, D, SE):
    """2:1 ellipsoidal head, inside diameter D."""
    return P * D / (2 * SE - 0.2 * P)


def mawp_shell(t, R, SE):
    return SE * t / (R + 0.6 * t)


def mawp_head(t, D, SE):
    return 2 * SE * t / (D + 0.2 * t)
# [end: code]


def t_sphere(P, R, SE):
    return P * R / (2 * SE - 0.2 * P)


def t_sphere_lame(P, R, SE):
    return R * (((2 * SE + 2 * P) / (2 * SE - P)) ** (1 / 3) - 1)


# ---- openings (lesson e) -----------------------------------------------------
def hole_hoop(s1, s2, k):
    """Stress along s1 at distance k*a from the centre, on the diameter across s1 (Kirsch); s2 is across."""
    p2, p4 = k ** -2, k ** -4
    return s1 / 2 * (2 + p2 + 3 * p4) + s2 / 2 * (p2 - 3 * p4)


def carried(k, ratio=0.0):
    """Share of the force of the missing metal that the plate carries between the edge and k*a."""
    one, three = 1 - 1 / k, 1 - 1 / k ** 3
    return (one + three) / 2 + ratio * (one - three) / 2


# [start: area]
def reinforcement(P, R, S, t, d_out, t_n, S_n, ca, F=1.0):
    """Area replacement for a set-in nozzle without a pad: all thicknesses corroded inside."""
    t, t_n, R = t - ca, t_n - ca, R + ca
    d = d_out - 2 * t_n                             # finished opening, corroded
    fr = min(1.0, S_n / S)
    t_r = P * R / (S - 0.6 * P)                     # wall needed without a weld (E = 1)
    t_rn = P * d / 2 / (S_n - 0.6 * P)
    need = d * t_r * F + 2 * t_n * t_r * F * (1 - fr)
    shell = max(d * (t - F * t_r) - 2 * t_n * (t - F * t_r) * (1 - fr),
                2 * (t + t_n) * (t - F * t_r) - 2 * t_n * (t - F * t_r) * (1 - fr))
    nozzle = 5 * min(t, t_n) * (t_n - t_rn) * fr
    return dict(d=d, t_r=t_r, t_rn=t_rn, fr=fr, need=need, shell=shell, nozzle=nozzle,
                pad=max(0.0, need - shell - nozzle))
# [end: area]


# ---- fatigue (lessons f, g) --------------------------------------------------
# [start: fatigue]
def life(ds, cat=90.0, gamma=1.35):
    """Allowed cycles at the stress range ds: slope 3 to 5e6, 5 to 1e8, no damage below."""
    c = cat / gamma                                 # range at 2e6 cycles
    knee = c * (2 / 5) ** (1 / 3)                   # range at 5e6
    cut = knee * (5 / 100) ** (1 / 5)               # range at 1e8
    if ds >= knee:
        return 2e6 * (c / ds) ** 3
    return 5e6 * (knee / ds) ** 5 if ds > cut else math.inf


def damage(history, factor, **curve):
    """Miner: sum of n_i / N_i; history = [(cycles, pressure range)], factor = stress per pressure."""
    return sum(n / life(factor * dp, **curve) for n, dp in history)
# [end: fatigue]


def oval_factor(P, D, t, out, Es=210000.0, nu=0.3):
    """Membrane plus bending over membrane for Dmax - Dmin = out (chapter 36)."""
    chi = P * (1 - nu * nu) / (2 * Es) * (D / t) ** 3
    return 1 + 1.5 * out / t / (1 + chi)


def offset_factor(e, t1, t2=None):
    """Bending by an offset e of the middle lines of two plates t1 <= t2; equal plates: 1 + 3 e/t.
    The share of the moment follows t^1.5 (exponent recalled, not opened)."""
    a, b = t1 ** 1.5, (t2 or t1) ** 1.5
    return 1 + 6 * e / t1 * a / (a + b)


# [start: seam]
def seam_factor(P, D, t, out=0.0, offset=0.0, peak=0.0, Es=210000.0, nu=0.3):
    """Longitudinal seam: 1 + (6/t) x (distance of the hoop force from the wall):
    out-of-round out = Dmax - Dmin, offset of the two edges, height of a peaked seam."""
    chi = P * (1 - nu * nu) / (2 * Es) * (D / t) ** 3
    return 1 + 6 / t * (out / 4 / (1 + chi) + offset / 2 + peak)
# [end: seam]


# ---- supports and relief (lesson h) -------------------------------------------
def anchor_pull(M, W, n, circle):
    """Largest pull of one of n bolts: moment 4 M/(n d) minus the share of the weight."""
    return 4 * M / (n * circle) - W / n


# [start: quake]
def quake_ratio(ss, fa, rp, ap=2.5, ip=1.5):
    """Horizontal design force over weight, vessel standing on the ground (rule recalled from chapter 37).
    ss: short-period spectral acceleration as a part of g; fa: soil factor; rp: 2.5 deep, 1.25 short anchor."""
    sds = 2 / 3 * fa * ss
    return min(max(0.4 * ap * sds * ip / rp, 0.3 * sds * ip), 1.6 * sds * ip)
# [end: quake]


def shell_axial(P, W, M, D, t):
    """Axial stress of the shell on both sides of a bending moment M (N mm); W in N."""
    s0 = P * D / (4 * t) - W / (math.pi * D * t)
    b = 4 * M / (math.pi * D * D * t)
    return s0 + b, s0 - b


def relief_area(mass_flow, P1, T, cd, M=0.028964, k=1.4, R=8.314462618):
    """Choked flow (chapter 6): m = cd A P1 sqrt(k M/(R T)) (2/(k+1))^((k+1)/(2(k-1))); m2, SI units."""
    return mass_flow / (cd * P1 * math.sqrt(k * M / (R * T)) * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1))))
