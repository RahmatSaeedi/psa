"""Chapter 11: how fast one pellet of zeolite takes up nitrogen, and what that says about
the adsorption step, the pellet diameter and the bed.

    python companion/ch11/kinetics.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, load_constants, publish, read, write_output  # noqa: E402

CONSTANTS = load_constants()                     # read once: the functions below run in loops


def constant(name):
    return CONSTANTS[name]["value"]


ATM = 101325.0                                   # Pa, by definition
T0 = 296.15                                      # K, 23 C
R = constant("gas_constant")
NA = 6.02214076e23                               # 1/mol, exact
M_N2 = constant("molar_mass_nitrogen")           # kg/mol
M_AIR = constant("molar_mass_dry_air")
YN, YO = constant("air_nitrogen"), constant("air_oxygen")
PN_HIGH, PN_LOW = constant("cycle_n2_pressure_high"), constant("cycle_n2_pressure_low")   # atm
P_FEED = PN_HIGH / YN                            # atm, total pressure of the feed air
PO_HIGH, PO_LOW = P_FEED * YO, 0.2               # atm; 0.2 as in Chapter 9 (A-004)
QMAX = constant("lilsx_saturation")
BN = constant("lilsx_n2_b0") * ATM / 1000 * math.exp(constant("lilsx_n2_heat") / R / T0)  # 1/atm
BO = constant("lilsx_o2_b0") * ATM / 1000 * math.exp(constant("lilsx_o2_heat") / R / T0)
EPS_P, RHO_P = constant("lilsx_pellet_void"), constant("lilsx_pellet_density")
EPS_B, RHO_B = constant("lilsx_bed_void"), constant("lilsx_bed_density")
TAU, R_PORE = constant("lilsx_tortuosity"), constant("lilsx_macropore_radius")
CS = constant("lilsx_heat_capacity") * 1000      # J/(kg K)
Q_N2 = constant("lilsx_n2_heat")                 # J/mol
U = 0.15                                         # m/s, superficial velocity (A: chosen)
TODAY = "2026-12-24"


# ---- lesson a: diffusion in open gas ----------------------------------------
def mean_speed(T=T0, molar_mass=M_N2):
    return math.sqrt(8 * R * T / (math.pi * molar_mass))


def free_path(P=1.0, T=T0):
    """m; P in atm. lambda = 1/(sqrt2 pi sigma^2 n)."""
    n = P * ATM / (R * T) * NA
    return 1 / (math.sqrt(2) * math.pi * constant("air_collision_diameter") ** 2 * n)


def d_kinetic(P=1.0, T=T0):
    return free_path(P, T) * mean_speed(T) / 3


def d_hard_spheres(P=1.0, T=T0):
    """First approximation of the exact theory, 3/(8 n d^2) sqrt(kT/(pi m)) (recalled: A)."""
    n = P * ATM / (R * T) * NA
    return 3 / (8 * n * constant("air_collision_diameter") ** 2) * math.sqrt(R * T / (math.pi * M_N2))


def d_molecular(P=1.0, T=T0):
    """m2/s, N2-O2, from the evaluated correlation P D = A T^s."""
    return constant("diffusion_n2_o2_a") * T ** constant("diffusion_n2_o2_s") / P * 1e-4


# ---- lesson b: diffusion in the macropores ------------------------------------
def d_knudsen(T=T0, radius=R_PORE):
    return 2 * radius * mean_speed(T) / 3


# [start: pore]
def d_effective(P, T=T0, radius=R_PORE, tau=TAU):
    """Flux per area of pellet = d_effective * gradient of c in the pores (m2/s)."""
    inside = 1 / (1 / d_molecular(P, T) + 1 / d_knudsen(T, radius))
    return EPS_P * inside / tau
# [end: pore]


def drift_factor(y0, y1, P=P_FEED):
    """Nitrogen flux with oxygen standing still over the flux of d_effective, mean over y."""
    dm, dk = d_molecular(P), d_knudsen()

    def anti(y):                                 # integral of 1/(1/dk + (1 - y)/dm)
        return -dm * math.log(1 / dk + (1 - y) / dm)
    return (anti(y1) - anti(y0)) / (y1 - y0) * (1 / dm + 1 / dk)


# ---- lesson c: storage ----------------------------------------------------------
def conc(p_atm, T=T0):
    return p_atm * ATM / (R * T)


def loading(pn, po):
    return QMAX * BN * pn / (1 + BN * pn + BO * po)


DQ = loading(PN_HIGH, PO_HIGH) - loading(PN_LOW, PO_LOW)     # mol/kg
DC = conc(PN_HIGH) - conc(PN_LOW)                            # mol/m3


def storage(dq=DQ, dc=DC):
    """Lambda: moles taken by 1 m3 of pellet per mol/m3 of rise in the gas."""
    return EPS_P + RHO_P * dq / dc


LAM = storage()


def local_storage(pn, po):
    """Lambda for a small change: slope of the extended Langmuir isotherm at constant O2."""
    return EPS_P + RHO_P * QMAX * BN * (1 + BO * po) / (1 + BN * pn + BO * po) ** 2 / conc(1)


def d_apparent(P=P_FEED):
    return d_effective(P) / LAM


# ---- lesson d: uptake of a sphere ------------------------------------------------
def uptake(x, terms=400):
    """Fraction of the step taken at x = D t/R^2 (surface held at the new value)."""
    if x <= 0:
        return 0.0
    n = np.arange(1, terms + 1)
    return float(1 - 6 / math.pi**2 * np.sum(np.exp(-(n * math.pi) ** 2 * x) / n**2))


def uptake_early(x):
    return 6 * math.sqrt(x / math.pi) - 3 * x


X90 = brentq(lambda x: uptake(x) - 0.9, 1e-4, 1)
X50 = brentq(lambda x: uptake(x) - 0.5, 1e-4, 1)


# ---- lesson e, f: linear driving force and resistances in series ----------------
def air_density(P, T=T0):
    return P * ATM * M_AIR / (R * T)


def viscosity(T=T0):
    return constant("air_viscosity_sutherland_beta") * T**1.5 / (T + constant("air_viscosity_sutherland_s"))


def conductivity(T=T0):
    return constant("air_conductivity_a") * T**1.5 / (T + constant("air_conductivity_b") * 10 ** (-12 / T))


def reynolds(d, P=P_FEED, u=U):
    return air_density(P) * u * d / viscosity()


def film(d, P=P_FEED, u=U):
    """(Sh, k_f in m/s): Sh = 2 + 1.1 Sc^(1/3) Re^0.6."""
    sc = viscosity() / air_density(P) / d_molecular(P)
    sh = 2 + 1.1 * sc ** (1 / 3) * reynolds(d, P, u) ** 0.6
    return sh, sh * d_molecular(P) / d


# [start: k]
def rate(d, P=P_FEED, u=U, lam=LAM):
    """Linear-driving-force coefficient k (1/s): two resistances in series (s)."""
    pore = lam * d**2 / (60 * d_effective(P))
    outside = lam * d / (6 * film(d, P, u)[1])
    return 1 / (pore + outside), pore, outside
# [end: k]


def sphere(d, dt, steps, c0, c1, store, slope, P=P_FEED, kf=None, cells=80, D=None):
    """Second route: diffusion equation in shells (finite volumes, implicit).
    store(c): moles per m3 of pellet. Returns times and fraction of the uptake."""
    r = np.linspace(0, d / 2, cells + 1)
    vol, area = np.diff(r**3) / 3, r**2
    mid = (r[1:] + r[:-1]) / 2
    D = d_effective(P) if D is None else D
    cond = np.zeros(cells + 1)
    cond[1:-1] = D * area[1:-1] / np.diff(mid)
    half = D * area[-1] / (r[-1] - mid[-1])
    cond[-1] = half if kf is None else 1 / (1 / half + 1 / (kf * area[-1]))
    c = np.full(cells, float(c0))
    s0, s1 = store(c0) * vol.sum(), store(c1) * vol.sum()
    out = [0.0]
    for _ in range(steps):
        old = store(c)
        for _ in range(30):
            res = vol * (store(c) - old) / dt
            res[1:] += cond[1:-1] * (c[1:] - c[:-1])
            res[:-1] -= cond[1:-1] * (c[1:] - c[:-1])
            res[-1] -= cond[-1] * (c1 - c[-1])
            band = np.zeros((3, cells))
            band[1] = vol * slope(c) / dt + cond[:-1] + cond[1:]
            band[0, 1:], band[2, :-1] = -cond[1:-1], -cond[1:-1]
            step = solve_banded((1, 1), band, -res)
            c = c + step
            if np.abs(step).max() < 1e-9 * abs(c1 - c0):
                break
        out.append((float(np.sum(store(c) * vol)) - s0) / (s1 - s0))
    return np.arange(steps + 1) * dt, np.array(out)


def time_to(frac, t, f):
    return float(np.interp(frac, f, t))


# ---- lesson g: cycles --------------------------------------------------------------
def swing_ldf(y):
    """Fraction of the equilibrium swing in a cycle of two equal steps; y = k t."""
    return math.tanh(y / 2)


def swing_exact(x, terms=20000):
    """Same for diffusion in a sphere; x = D t/R^2."""
    n = np.arange(1, terms + 1)
    return float(np.sum(6 / (math.pi * n) ** 2 * np.tanh((n * math.pi) ** 2 * x / 2)))


def swing_film(d, t, P=P_FEED, u=U, cells=300):
    """Same with the gas film: modes of the sphere cut in shells, each with tanh(k_n t/2)."""
    r = np.linspace(0, d / 2, cells + 1)
    vol, area, mid = np.diff(r**3) / 3, r**2, (r[1:] + r[:-1]) / 2
    D = d_effective(P)
    g = D * area[1:-1] / np.diff(mid)
    last = 1 / ((r[-1] - mid[-1]) / (D * area[-1]) + 1 / (film(d, P, u)[1] * area[-1]))
    A = np.diag(np.r_[g, last] + np.r_[0, g]) - np.diag(g, 1) - np.diag(g, -1)
    root = np.sqrt(vol)
    kn, vec = np.linalg.eigh(A / np.outer(root, root) / LAM)
    share = (root @ vec) ** 2 / vol.sum()
    return float(np.sum(share * np.tanh(kn * t / 2)))


# ---- lesson h: spreading in the bed ---------------------------------------------------
KP = (1 - EPS_B) / EPS_B * LAM                    # moles in pellets / moles in gas between them


GAMMA = 0.45 + 0.55 * EPS_B                       # molecular part, as in sun2023


def dispersion(d, P=P_FEED, u=U):
    v = u / EPS_B
    return GAMMA * d_molecular(P) + v * d / 2


def dispersion_small(d, P=P_FEED, velocity=U / EPS_B):
    """Relation of sun2023, table 1, with Pe = 3.35 r_p and r_p in cm (our reading: A)."""
    pe, still, flow = 3.35 * d / 2 * 100, GAMMA * d_molecular(P), velocity * d
    return still + flow / (pe * (1 + still / flow))


def lag_dispersion(k, u=U, kp=KP):
    v = u / EPS_B
    return kp * v**2 / ((1 + kp) ** 2 * k)


def spread(d, t, u=U):
    """Standard deviation of the front over the bed length, linear isotherm."""
    v = u / EPS_B
    length = v * t / (1 + KP)
    return math.sqrt(2 * (dispersion(d, u=u) + lag_dispersion(rate(d, u=u)[0], u)) * length / v) / length


# ---- lesson i: heat ---------------------------------------------------------------------
def heat_film(d, P=P_FEED, u=U):
    cp = 0.0
    for g, y in (("nitrogen", YN), ("oxygen", YO), ("argon", constant("air_argon"))):
        cp += y * constant(f"cp_{g}_298")
    cp /= M_AIR
    pr = viscosity() * cp / conductivity()
    nu = 2 + 1.1 * pr ** (1 / 3) * reynolds(d, P, u) ** 0.6
    return nu, nu * conductivity() / d, pr


def heat_time(d):
    return RHO_P * CS * d / (6 * heat_film(d)[1])


# ---- lesson j: pressure drop -------------------------------------------------------------
def ergun(d, u=U, P=P_FEED):
    """Pa/m."""
    m, e = viscosity(), EPS_B
    return 150 * m * (1 - e) ** 2 * u / (e**3 * d**2) + 1.75 * air_density(P) * (1 - e) * u**2 / (e**3 * d)


BED_WEIGHT = (1 - EPS_B) * (RHO_P - air_density(P_FEED)) * constant("standard_gravity")    # Pa/m


def lift_velocity(d):
    return brentq(lambda u: ergun(d, u) - BED_WEIGHT, 1e-4, 20)


def bed_length(t, dq, u=U):
    """All nitrogen of the feed of one step on a bed that reaches equilibrium."""
    return u * conc(PN_HIGH) * t / (RHO_B * dq)


def shortest_step(d, n_kt=50):
    """Without the film."""
    return n_kt * LAM * d**2 / (60 * d_effective(P_FEED))


def largest_pellet(t, n_kt):
    return math.sqrt(60 * d_effective(P_FEED) * t / (LAM * n_kt))


# ---- output ---------------------------------------------------------------------------------
def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def table(name, header, rows):
    folder = os.path.join(ROOT, "diagrams", "data")
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.5g}" for v in row] for row in rows])


def langmuir_store():
    """Pure-shape test: isotherm of N2 with O2 rising in step with it (chord 0.2 to 1.34 atm)."""
    slope_o = (PO_HIGH - PO_LOW) / (PN_HIGH - PN_LOW)
    a = conc(1.0)

    def q(c):
        p = c / a
        return loading(p, PO_LOW + slope_o * (p - PN_LOW))

    def store(c):
        return EPS_P * c + RHO_P * q(c)

    def slope(c):
        h = 1e-4 * a
        return (store(c + h) - store(c - h)) / (2 * h)
    return store, slope


DS = (0.5e-3, 1e-3, 2e-3)


def main():
    v = mean_speed()
    save("a_diffusion", [
        f"mean speed of N2 at 23 C {v:.1f} m/s; molar volume {R * T0 / ATM * 1e6:.0f} cm3/mol",
        f"free path 1 atm {free_path() * 1e9:.1f} nm; {P_FEED:.3f} atm {free_path(P_FEED) * 1e9:.2f} nm",
        f"lambda v/3 at 1 atm {d_kinetic():.3e}; measured correlation {d_molecular():.3e} m2/s;"
        f" at feed {d_molecular(P_FEED):.3e}",
        f"hard spheres, exact theory, same diameter {d_hard_spheres():.3e}; T^1.724 {T0**1.724:.0f}",
        f"straight flight over 1 mm {1e-3 / v * 1e6:.2f} us; L^2/2D 1 atm {1e-6 / 2 / d_molecular() * 1e3:.1f} ms;"
        f" feed {1e-6 / 2 / d_molecular(P_FEED) * 1e3:.0f} ms; 1 m: {1 / 2 / d_molecular() / 3600:.1f} h",
    ])
    pores = [f"Knudsen {d_knudsen():.3e} m2/s (diameter {2e9 * R_PORE:.0f} nm); x 9/13 at 303 K"
             f" {d_knudsen(303.15) * 9 / 13:.3e} (thesis 1.44e-5)"]
    for P in (1.0, P_FEED, 10.0):
        dm = d_molecular(P)
        pores.append(f"P {P:.2f} atm: Dm {dm:.3e}; both {1 / (1 / dm + 1 / d_knudsen()):.3e};"
                     f" De {d_effective(P):.3e}; Dm/De {dm / d_effective(P):.1f}")
    ref = d_effective(1.5e5 / ATM, 300.0) / EPS_P
    pores += [f"1.5 bar, 300 K: Dm {d_molecular(1.5e5 / ATM, 300):.3e}; pore diffusivity/tau {ref:.2e} m2/s"
              " (patent table: 2.6e-6 to 3.2e-6 for untreated beads, 5.5e-6 best)",
              f"De with tau 3.3: {d_effective(P_FEED, tau=3.3):.3e}; pore radius x2 {d_effective(P_FEED, radius=2 * R_PORE):.3e},"
              f" /2 {d_effective(P_FEED, radius=R_PORE / 2):.3e}"]
    y0 = PN_LOW / P_FEED
    pores.append(f"oxygen standing still, y {y0:.3f} to {YN:.3f}: flux x {drift_factor(y0, YN):.2f};"
                 f" wall left out x {math.log((1 - y0) / (1 - YN)) / (YN - y0):.2f}")
    save("b_pores", pores)

    save("c_storage", [
        f"P feed {P_FEED:.3f} atm; O2 {PO_HIGH:.3f} atm; q high {loading(PN_HIGH, PO_HIGH):.4f}"
        f" low {loading(PN_LOW, PO_LOW):.4f}; dq {DQ:.4f} (Ch 9 {read('ch09', 'working_capacity_n2_isothermal')})",
        f"1 atm = {conc(1):.2f} mol/m3; dc {DC:.1f} mol/m3; rho_p dq {RHO_P * DQ:.0f} mol/m3;"
        f" adsorbed/gas {RHO_P * DQ / DC:.2f}; Lambda {LAM:.3f}; Lambda/eps {LAM / EPS_P:.1f}",
        f"D apparent {d_apparent():.3e} m2/s; Dm/Dapp {d_molecular(P_FEED) / d_apparent():.0f}",
        *[f"d {1e3 * d:.1f} mm: R^2/D {d * d / 4 / d_apparent():.3f} s; without adsorption"
          f" {d * d / 4 * EPS_P / d_effective(P_FEED):.4f} s" for d in DS]])

    save("d_uptake", [
        f"x50 {X50:.4f}; x90 {X90:.4f}; from the first term {math.log(6 / math.pi**2 / .1) / math.pi**2:.4f}",
        *[f"x {x}: exact {uptake(x):.4f} early {uptake_early(x):.4f} first term"
          f" {1 - 6 / math.pi**2 * math.exp(-math.pi**2 * x):.4f}" for x in (.001, .01, .02, .05, .1, .15, .2, .3)],
        *[f"d {1e3 * d:.1f} mm: t50 {X50 * d * d / 4 / d_apparent():.3f} t90 {X90 * d * d / 4 / d_apparent():.3f} s"
          for d in DS],
        *[f"d {1e3 * d:.1f} mm, {t} s: {uptake(t * 4 * d_apparent() / d / d):.3f}" for d in DS for t in (.3, 3, 30)]])

    diff = max(((abs(1 - math.exp(-15 * x) - uptake(x)), x) for x in np.arange(.001, 1, .001)))
    save("e_ldf", [
        f"largest gap LDF - exact {diff[0]:.3f} at x {diff[1]:.3f}",
        *[f"x {x}: exact {uptake(x):.3f} LDF {1 - math.exp(-15 * x):.3f}" for x in (.005, .01, .02, .05, .1, .1535, .2, .3)],
        f"LDF t90: x {math.log(10) / 15:.4f}; area 1/15 = {1 / 15:.4f}",
        *[f"k pore only d {1e3 * d:.1f} mm: {60 * d_apparent() / d**2:.3f} 1/s; 1/k {d**2 / 60 / d_apparent():.4f} s" for d in DS]])

    lines = [f"mu {viscosity():.3e}; rho {air_density(P_FEED):.3f}; Sc"
             f" {viscosity() / air_density(P_FEED) / d_molecular(P_FEED):.3f}"]
    for d in DS:
        k, po, fi = rate(d)
        sh, kf = film(d)
        n = 2500
        t, f = sphere(d, 5 / k / n, n, conc(PN_LOW), conc(PN_HIGH), lambda c: LAM * c, lambda c: LAM + 0 * c, kf=kf)
        lines.append(f"d {1e3 * d:.1f} mm: Re {reynolds(d):.1f} Sh {sh:.2f} kf {kf:.4f} m/s; pore {po:.4f} film {fi:.4f} s"
                     f" ({100 * fi * k:.1f} %); k {k:.3f} 1/s; t90 LDF {math.log(10) / k:.3f}, sphere with film {time_to(.9, t, f):.3f} s")
    store, slope = langmuir_store()
    a, b = conc(PN_LOW), conc(PN_HIGH)
    d = 1e-3
    lin = X90 * d * d / 4 / d_apparent()
    up = time_to(.9, *sphere(d, lin / 800, 2400, a, b, store, slope))
    down = time_to(.9, *sphere(d, lin / 800, 6400, b, a, store, slope))
    lines += [f"1 mm, no film, real curvature, same De: t90 up {up:.3f} down {down:.3f} linear {lin:.3f} s;"
              f" ratios {up / lin:.2f} {down / lin:.2f}",
              f"down with De at 1 atm: {down * d_effective(P_FEED) / d_effective(1.0):.3f} s"]
    for name, P, pn, po_ in (("feed air, step", P_FEED, None, None), ("air 1 atm, local", 1.0, YN, YO),
                             ("air at feed pressure, local", P_FEED, PN_HIGH, PO_HIGH),
                             ("after regeneration, local", 1.0, PN_LOW, PO_LOW)):
        if pn is None:
            lam = LAM
        else:
            lam = local_storage(pn, po_)
        lines.append(f"{name}: P {P:.2f} De {d_effective(P):.3e} Lambda {lam:.2f} k(1 mm) {rate(1e-3, P, U, lam)[0]:.2f}"
                     f" pore only {60 * d_effective(P) / lam / 1e-6:.2f} 1/s")
    lines.append(f"patent S-0: 15 eps_p (1-eps_b) Dp/rp^2 = {15 * .33 * .64 * 2.9e-6 / .95e-3**2:.1f} 1/s per gas concentration;"
                 f" same quantity divided by (1-eps_b) Lambda = {15 * .33 * 2.9e-6 / .95e-3**2 / LAM:.2f} 1/s with our Lambda")
    pn, po2 = 1.5e5 / ATM * YN, 1.5e5 / ATM * YO
    clean = storage(loading(pn, po2), conc(pn))
    lines.append(f"clean pellet filled by air at 1.5 bar: Lambda {clean:.1f}; k of a patent k' = 10 1/s with eps_b"
                 f" {EPS_B}: {10 / (1 - EPS_B) / clean:.2f}, with our Lambda {10 / (1 - EPS_B) / LAM:.2f} 1/s")
    lines.append("our material: diameter for k " + "; ".join(
        f"{q}: {1e3 * brentq(lambda d: rate(d)[0] - q, 1e-5, 5e-3):.2f} mm" for q in (3, 10, 100)))
    for rc in (.5e-6, 1e-6, 2e-6):
        lines.append(f"crystal radius {rc * 1e6:.1f} um: Dc for r2/15D = 1 % of the pore time of 0.5 mm"
                     f" {rc**2 / 15 / (.01 * rate(.5e-3)[1]):.1e} m2/s")
    save("f_series", lines)

    n_dot = 3.438                                      # mol N2/s for 1 mol/s of product, Chapter 9
    lines = [f"kt for tanh(kt/2) = .95: {2 * math.atanh(.95):.3f}; .9: {2 * math.atanh(.9):.3f}"]
    w = read("ch09", "working_capacity_n2_with_heat")
    for d in DS:
        k = rate(d)[0]
        lines.append(f"d {1e3 * d:.1f} mm k {k:.3f}: " + "; ".join(
            f"t {t}: kt {k * t:.2f} f {swing_ldf(k * t):.3f} M {n_dot * t / w / swing_ldf(k * t):.2f}" for t in (30, 3, .3))
            + f"; floor {2 * n_dot / w / k:.2f} kg")
    lines += [f"x {x}: LDF {swing_ldf(15 * x):.4f} exact {swing_exact(x):.4f} factor for k"
              f" {2 * math.atanh(swing_exact(x)) / 15 / x:.2f}" for x in (.001, .003, .01, .03, .1, .3)]
    for d in DS:
        x = [.3 * 4 * d_apparent() / d / d, 3 * 4 * d_apparent() / d / d]
        lines.append(f"d {1e3 * d:.1f}: exact, no film, .3 s {swing_exact(x[0]):.3f}, 3 s {swing_exact(x[1]):.3f}")
    for d in (DS[0], DS[2]):
        lines.append(f"d {1e3 * d:.1f}, zeolite from the exact sphere: " + "; ".join(
            f"t {t}: M {n_dot * t / w / swing_exact(t * 4 * d_apparent() / d / d):.2f}, with film"
            f" {n_dot * t / w / swing_film(d, t):.2f} kg" for t in (30, 3, .3)))
    lines.append(f"ten terms at x .01: {swing_exact(.01, 10):.3f}; 1000 terms {swing_exact(.01, 1000):.3f}")
    save("g_cycle", lines)

    lines = [f"K' {KP:.3f}; v {U / EPS_B:.4f} m/s; front speed {U / EPS_B / (1 + KP):.4f} m/s; K'/(1+K')^2 {KP / (1 + KP)**2:.4f}"]
    for d in (.1e-3, .2e-3, *DS):
        k = rate(d)[0]
        lines.append(f"d {1e3 * d:.1f} mm: k {k:.2f} Dax {dispersion(d):.2e} lag {lag_dispersion(k):.2e}"
                     f" share of Dax {100 * dispersion(d) / (dispersion(d) + lag_dispersion(k)):.1f} %"
                     f"; molecular part {100 * GAMMA * d_molecular(P_FEED) / dispersion(d):.1f} %")
        if d >= .5e-3:
            lines.append("   " + "; ".join(f"t {t}: spread/L {spread(d, t):.3f} sqrt(2/kt) {math.sqrt(2 / k / t):.3f}" for t in (30, 3, .3)))
    for d in DS:
        k = rate(d)[0]
        for name, vel in (("interstitial", U / EPS_B), ("superficial", U)):
            ds = dispersion_small(d, velocity=vel)
            both = ds + lag_dispersion(k)
            v = U / EPS_B
            lines.append(f"small pellets, sun2023, {name} velocity, d {1e3 * d:.1f} mm: Dax {ds:.2e},"
                         f" over lag {ds / lag_dispersion(k):.2f}; spread/L 3 s {math.sqrt(2 * both * (1 + KP) / 3) / v:.3f}")
    lines.append(f"0.5 mm: Pe {3.35 * .025:.4f}; d/Pe {.5 / (3.35 * .025):.1f} mm; front path w t in 30 s {U / EPS_B / (1 + KP) * 30:.2f} m")
    save("h_dispersion", lines)

    rise = Q_N2 * DQ / CS
    lines = [f"k gas {conductivity():.4f} W/mK; Pr {heat_film(1e-3)[2]:.3f}; full rise {rise:.1f} K"]
    for d in DS:
        nu, h, _ = heat_film(d)
        lines.append(f"d {1e3 * d:.1f} mm: Nu {nu:.2f} h {h:.0f}; heat time {heat_time(d):.3f} s; 1/k {1 / rate(d)[0]:.3f} s;"
                     f" h R/(5 ks) {h * d / 10 / constant('lilsx_pellet_conductivity'):.3f};"
                     f" pellet - gas, {w} mol/kg in 3 s: {Q_N2 * RHO_P * d / 6 / h * w / 3:.2f} K, in 1/k: {Q_N2 * RHO_P * d / 6 / h * w * rate(d)[0]:.1f} K")
    s_t = math.sqrt(2 * 3 / rate(.5e-3)[0])
    peak = w / s_t / math.sqrt(2 * math.pi)
    lines.append(f"front passes a 0.5 mm pellet with s.d. {s_t:.2f} s: peak rate {peak:.3f} mol/(kg s), pellet - gas"
                 f" {Q_N2 * RHO_P * .5e-3 / 6 / heat_film(.5e-3)[1] * peak:.2f} K; mean rate {w / 3:.3f}")
    gas = EPS_B * air_density(P_FEED) * 1005
    lines.append(f"heat capacity per m3 of bed: gas {gas:.0f}, pellets {RHO_B * CS:.0f}, ratio {RHO_B * CS / gas:.0f}")
    save("i_heat", lines)

    lines = [f"weight of the bed {BED_WEIGHT / 1000:.2f} kPa/m"]
    for d in DS:
        lines.append(f"d {1e3 * d:.1f} mm: k {rate(d)[0]:.2f} dP/L {ergun(d) / 1000:.2f} kPa/m, lifts at u {lift_velocity(d):.3f} m/s; "
                     + "; ".join(f"t {t}: L {bed_length(t, w):.3f} m dP {ergun(d) * bed_length(t, w) / 1000:.2f} kPa kt {rate(d)[0] * t:.1f}"
                                 for t in (30, 3, .3)))
    for t in (30, 3, .3):
        lines.append(f"t {t} s: largest pellet for kt=3.66 {1e3 * largest_pellet(t, 3.66):.2f} mm; kt=50 {1e3 * largest_pellet(t, 50):.2f} mm;"
                     f" kt=20 {1e3 * largest_pellet(t, 20):.2f} mm")
    lines.append("shortest step for kt=50: " + "; ".join(
        f"{1e3 * d:.1f} mm {shortest_step(d):.2f} s, with film {50 / rate(d)[0]:.2f} s" for d in DS))
    m = ergun(.5e-3)
    lines.append(f"Ergun 0.5 mm parts: viscous {150 * viscosity() * (1 - EPS_B)**2 * U / EPS_B**3 / 2.5e-7:.0f} of {m:.0f} Pa/m")
    lines.append(f"0.5 mm at its lift velocity: k {rate(.5e-3, u=lift_velocity(.5e-3))[0]:.2f}")
    save("j_choice", lines)

    # numbers of examples and exercises
    b1, h_lam = 1.5e-3, 10.0
    da = d_effective(1.0) / h_lam
    a_ = (1 / 2.3 - 1 / 8.0) / (1.2**2 - .6**2)
    b_ = 1 / 8.0 - a_ * .36
    dk2 = d_knudsen(radius=.5e-6)
    x5 = .5 * 4 * d_apparent() / 1e-6
    k1 = rate(1e-3)[0]
    save("x_examples", [
        f"example 1: 1.5 mm, 1 atm, Lambda 10: Dapp {da:.3e}; k {60 * da / b1**2:.3f}; t90 {X90 * b1**2 / 4 / da:.3f} s;"
        f" t90 LDF {math.log(10) * b1**2 / 60 / da:.3f}; kt 8 s {8 * 60 * da / b1**2:.1f}",
        f"example 2: a {a_:.4f} s/mm2; b {b_:.4f} s; 0.3 mm: 1/k {a_ * .09 + b_:.4f}, k {1 / (a_ * .09 + b_):.1f};"
        f" d^-2 rule from 0.6 mm {8.0 * 4:.0f}; limit 1/b {1 / b_:.0f}",
        f"example 3: 10 s, kt 32: d {1e3 * largest_pellet(10, 32):.2f} mm; with film at 1.0 mm kt {10 * k1:.1f},"
        f" spread {math.sqrt(2 / (10 * k1)):.3f}",
        f"1: 5 cm at 1 atm {.0025 / 2 / d_molecular():.0f} s",
        f"2: DK r 0.5 um {dk2:.3e}; both at 1 atm {1 / (1 / dk2 + 1 / d_molecular()):.3e}; ratio"
        f" {1 / (1 / dk2 + 1 / d_molecular()) / (3 * d_effective(1.0) / EPS_P):.2f}",
        f"3: pressure x 2: De {d_effective(2 * P_FEED):.3e} ratio {d_effective(2 * P_FEED) / d_effective(P_FEED):.3f}",
        f"5: 1 mm 0.5 s: x {x5:.4f} F {uptake(x5):.3f} LDF {1 - math.exp(-15 * x5):.3f}",
        f"6: B/A {2 / 1.6**2:.3f}; kA {60 * d_apparent() / 1e-6:.2f} kB {2 / 1.6**2 * 60 * d_apparent() / 1e-6:.2f};"
        f" kt 30 s {30 * 2 / 1.6**2 * 60 * d_apparent() / 1e-6:.0f}; dP/L {ergun(1e-3):.0f} {ergun(1.6e-3):.0f}",
        f"7: 1 mm 1 s: f {swing_ldf(k1):.3f}; M {n_dot / w / swing_ldf(k1):.2f}; without kinetics {n_dot / w:.2f}",
        f"8: 0.2 mm: Dax {dispersion(.2e-3):.3e} lag {lag_dispersion(rate(.2e-3)[0]):.3e}",
        f"9: 1 mm in 1 s {Q_N2 * RHO_P * 1e-3 / 6 / heat_film(1e-3)[1] * w:.1f} K",
        f"feed 4.44 mol/s: {4.44 / conc(P_FEED):.4f} m3/s; area at 0.15 {4.44 / conc(P_FEED) / .15:.3f}, at 0.070"
        f" {4.44 / conc(P_FEED) / lift_velocity(.5e-3):.3f} m2",
        f"Knudsen x 9/13 in De at feed: {d_effective(P_FEED, radius=R_PORE * 9 / 13):.3e}",
        f"measured/estimated range on k: 0.8 at tau 3.3 and 9/13:"
        f" {d_effective(P_FEED, radius=R_PORE * 9 / 13, tau=3.3) / d_effective(P_FEED):.2f}",
        f"no adsorption: 0.5 mm t90 {X90 * .0674:.4f} s; crossover pressure {d_molecular() / d_knudsen():.2f} atm",
    ])

    # plots
    xs = [i * .0025 for i in range(0, 161)]
    table("ch11-uptake.csv", ("x", "exact", "early", "ldf"), [
        (x, uptake(x), min(uptake_early(x), 1.2), 1 - math.exp(-15 * x)) for x in xs])
    ts = np.geomspace(.01, 30, 150)
    table("ch11-time.csv", ("t", "d05", "d10", "d20"), [
        (t, *(uptake(t * 4 * d_apparent() / d / d) for d in DS)) for t in ts])
    rs = np.linspace(-1, 1, 101)

    def profile(r, x):
        n = np.arange(1, 200)
        rr = max(abs(r), 1e-9)
        return 1 + 2 / math.pi / rr * float(np.sum((-1.0) ** n / n * np.sin(n * math.pi * rr) * np.exp(-(n * math.pi) ** 2 * x)))
    table("ch11-profiles.csv", ("r", "a", "b", "c", "d"), [(r, *(profile(r, x) for x in (.005, .03, .1, .2))) for r in rs])
    table("ch11-pores.csv", ("P", "dm", "dk", "both"), [
        (P, 1e6 * d_molecular(P), 1e6 * d_knudsen(), 1e6 / (1 / d_molecular(P) + 1 / d_knudsen())) for P in np.geomspace(.3, 12, 80)])
    table("ch11-cycle.csv", ("x", "ldf", "exact"), [(x, swing_ldf(15 * x), swing_exact(x)) for x in np.geomspace(.001, 1, 100)])
    rng = np.random.default_rng(7)                       # one molecule: 160 free flights
    ang, fl = rng.uniform(0, 2 * math.pi, 160), rng.exponential(1.0, 160)
    path = np.vstack([[0, 0], np.cumsum(np.c_[fl * np.cos(ang), fl * np.sin(ang)], axis=0)])
    table("ch11-walk.csv", ("x", "y"), path)
    print("walk:", path.min(0), path.max(0), path[-1], "length", fl.sum())
    table("ch11-spread.csv", ("d", "lag", "dax", "small"), [
        (1e3 * d, 1e4 * lag_dispersion(rate(d)[0]), 1e4 * dispersion(d), 1e4 * dispersion_small(d)) for d in np.geomspace(.05e-3, 2e-3, 80)])
    table("ch11-size.csv", ("t", "swing", "zone"), [
        (t, 1e3 * largest_pellet(t, 3.66), 1e3 * largest_pellet(t, 50)) for t in np.geomspace(.3, 60, 40)])

    def rec(value, unit, note):
        return {"value": float(f"{value:.4g}"), "unit": unit, "tag": "computed", "retrieved": TODAY,
                "note": note, "source": "companion/ch11/kinetics.py"}
    case = "N2, LiLSX pellet, step 0.8 to 5 atm N2, 23 C, 6.40 atm air"
    publish("ch11", {
        "effective_pore_diffusivity_feed": rec(d_effective(P_FEED), "m2/s", "per area of pellet, eps_p D/tau; " + case),
        "effective_pore_diffusivity_1atm": rec(d_effective(1.0), "m2/s", "same pellet, 1 atm"),
        "pellet_storage_ratio": rec(LAM, "", "Lambda = eps_p + rho_p dq/dc over the step; " + case),
        "ldf_n2_pellet_0p5mm": rec(rate(.5e-3)[0], "1/s", "pore and film in series, u 0.15 m/s; " + case),
        "ldf_n2_pellet_1mm": rec(rate(1e-3)[0], "1/s", "pore and film in series, u 0.15 m/s; " + case),
        "ldf_n2_pellet_2mm": rec(rate(2e-3)[0], "1/s", "pore and film in series, u 0.15 m/s; " + case),
        "axial_dispersion_1mm": rec(dispersion(1e-3), "m2/s", "(0.45 + 0.55 eps_b) Dm + v d/2, u 0.15 m/s, uniform packing (lower bound for small pellets); "
                                    + case)})


if __name__ == "__main__":
    main()
