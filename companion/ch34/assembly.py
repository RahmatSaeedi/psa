"""Chapter 34: every number of assembly, cleaning, drying, filling and purging.

    python companion/ch34/assembly.py

SI units inside the functions; the vessel is the example vessel of chapter 36.
"""
from __future__ import annotations

import csv
import io
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output  # noqa: E402
from design import process as proc, vessel  # noqa: E402

R, G0 = constant("gas_constant"), 9.80665
M_W = 0.01801528                       # kg/mol, water
RHO_AIR, CP_AIR, NU_AIR = 1.19, 1006.0, 1.55e-5   # air near 20 C, 1 atm, rounded
L_V = 2.45e6                           # J/kg, heat of vaporization near 20 C, rounded
RHO_S, C_S = 7850.0, 450.0             # steel, rounded (as in chapter 3)


# ---- lesson a: order of work ------------------------------------------------
# [start: plan]
def schedule(tasks):
    """tasks: {name: (hours, [predecessors])} in a possible order of work.
    Returns {name: (earliest start, latest start, float)} and the total time."""
    es, after = {}, {k: [] for k in tasks}
    for k, (d, before) in tasks.items():
        es[k] = max((es[b] + tasks[b][0] for b in before), default=0.0)
        for b in before:
            after[b].append(k)
    total = max(es[k] + tasks[k][0] for k in tasks)
    ls = {}
    for k in reversed(list(tasks)):
        ls[k] = min((ls[a] for a in after[k]), default=total) - tasks[k][0]
    return {k: (es[k], ls[k], ls[k] - es[k]) for k in tasks}, total
# [end: plan]


def followers(tasks, start):
    """Every task that depends on `start`, directly or through others."""
    hit = {start}
    for k, (_, before) in tasks.items():
        if hit & set(before):
            hit.add(k)
    return [k for k in tasks if k in hit]


TASKS = {
    "weld": (48.0, []), "hydro": (8.0, ["weld"]), "clean": (16.0, ["hydro"]),
    "dry": (6.0, ["clean"]), "inspect": (4.0, ["dry"]),
    "internals": (24.0, []), "sample": (30.0, []),
    "mount": (8.0, ["inspect", "internals"]), "fill": (10.0, ["mount", "sample"]),
    "close": (8.0, ["fill"]), "purge": (3.0, ["close"])}


# ---- lesson b: contamination level --------------------------------------------
def shell_area(D, V):
    """Cylinder with two 2:1 ellipsoidal heads: (area, straight length)."""
    length = (V - math.pi * D**3 / 12) / (math.pi * D**2 / 4)
    e = math.sqrt(3) / 2
    head = math.pi * D**2 / 4 * (1 + 0.25 / e * math.log((1 + e) / (1 - e)) / 2)
    return math.pi * D * length + 2 * head, length


def level(m_used, m_clean, solvent, sample, area, capture=1.0):
    """mg/m2 from two residues in mg (used and clean solvent) of equal samples."""
    return (m_used - m_clean) * solvent / sample / (area * capture)


def level_error(u_balance, solvent, sample, area, capture=1.0):
    return math.sqrt(2) * u_balance * solvent / sample / (area * capture)


def level_error_all(m_a, u_balance_a, capture, u_capture):
    """Balance and capture fraction together; relative parts add as squares."""
    return m_a * math.hypot(u_balance_a / m_a, u_capture / capture)


def mesh_factor(wire, pitch):
    """Wire surface per plan area of a square mesh."""
    return 2 * math.pi * wire / pitch


# ---- lesson c: rinsing -----------------------------------------------------------
def film(z, t, mu=1.0e-3, rho=1000.0):
    """Thickness of a draining film at depth z below its top, m."""
    return math.sqrt(mu * z / (rho * G0 * t))


# [start: rinse]
def after_rinses(c0, v_left, v_rinse, n, c_water=0.0):
    """Concentration in the liquid that stays behind after n well-mixed rinses."""
    c = c0
    for _ in range(n):
        c = (c * v_left + c_water * v_rinse) / (v_left + v_rinse)
    return c
# [end: rinse]


# ---- lesson d: drying --------------------------------------------------------------
def p_sat(t):
    """Pa, Magnus relation of chapter 5, over liquid water; t in C."""
    return 610.94 * math.exp(17.625 * t / (t + 243.04))


def vapour(t_dew, t_gas=None):
    """Water vapour density in kg/m3 for a dew point, gas at t_gas."""
    t = t_dew if t_gas is None else t_gas
    return p_sat(t_dew) * M_W / (R * (t + 273.15))


def rho_air(t):
    """kg/m3 at 1 atm: the rounded value of 20 C carried to t by the gas law."""
    return RHO_AIR * 293.15 / (t + 273.15)


def wet_bulb(t_air, t_dew):
    """Temperature of a wet surface fed with heat only by the air (Lewis number 1).
    The vapour that the gas brings is counted at the temperature of the surface."""
    lo, hi = t_dew, t_air
    for _ in range(80):
        m = (lo + hi) / 2
        heat = rho_air(t_air) * CP_AIR * (t_air - m)
        lo, hi = (m, hi) if heat > L_V * (vapour(m) - vapour(t_dew, m)) else (lo, m)
    return (lo + hi) / 2


def dry_time(water, flow, t_surface, t_dew):
    """Hours, if the gas leaves saturated at the temperature of the wet surface."""
    return water / (flow * (vapour(t_surface) - vapour(t_dew, t_surface)))


def hidden(rate, flow, volume, stop):
    """A slow pocket gives `rate` kg/h of vapour to a mixed vessel. Excess of the vapour
    density over the inlet, kg/m3: while the gas flows, and after a stop of `stop` h."""
    return rate / flow, rate / flow + rate * stop / volume


# ---- lesson e: moisture on the adsorbent ----------------------------------------------
def d_water(t):
    """m2/s at 1 atm, t in C."""
    return constant("diffusion_air_water_a") * (t + 273.15) ** constant("diffusion_air_water_s") * 1e-4


def k_plate(u, length, t=25.0):
    """Mass transfer coefficient of a flat surface, laminar, m/s."""
    d = d_water(t)
    return 0.664 * math.sqrt(u * length / NU_AIR) * (NU_AIR / d) ** (1 / 3) * d / length


# ---- lesson f: filling -------------------------------------------------------------------
def drag(re):
    """Drag coefficient of a sphere (Schiller-Naumann, recalled)."""
    return 24 / re * (1 + 0.15 * re**0.687)


def terminal(d, rho_p):
    v = 1.0
    for _ in range(200):
        v = math.sqrt(4 * rho_p * G0 * d / (3 * drag(v * d / NU_AIR) * RHO_AIR))
    return v


def fall(z, v_t):
    """Speed after a fall of z metres with drag proportional to v squared."""
    return v_t * math.sqrt(1 - math.exp(-2 * G0 * z / v_t**2))


def quiet_time(flux, d, rho_p):
    """Mean time between two pellets on a spot of one pellet width, s."""
    return math.pi / 6 * rho_p * d / flux


# ---- lesson g: settling ---------------------------------------------------------------------
def sink(height, rho0, rho1):
    return height * (1 - rho0 / rho1)


def hold_force(drop, mass, area):
    """Least force of the hold-down plate, N."""
    return drop * area - mass * G0


def bed_length(mass, density, area):
    """Height that a mass of pellets fills, m."""
    return mass / (density * area)


def ball_mass(rho, D, layer):
    """Mass and volume of the inert balls: two 2:1 heads and a layer in the shell."""
    volume = 2 * math.pi * D**3 / 24 + math.pi * D**2 / 4 * layer
    return rho * volume, volume


def free_above(D, height):
    """Volume of a 2:1 head above a level `height` over the tangent line, m3:
    slices (pi D^2/4)(1 - (z/b)^2) dz from `height` to the crown b = D/4."""
    x = 4 * height / D
    return math.pi * D**3 / 16 * (2 / 3 - x + x**3 / 3)


def strainer_ratio(phi, d_out, wall, length):
    """Open area of the side of a strainer over the bore of its tube (end closed)."""
    return phi * 4 * d_out * length / (d_out - 2 * wall)**2


def compaction(n, f0=0.575, f_end=0.630, b=0.6, n0=5.0):
    """Solid fraction after n taps: inverse logarithmic law, illustrative constants."""
    return f_end - (f_end - f0) / (1 + b * math.log(1 + n / n0))


# ---- lesson h: purging and sealing ----------------------------------------------------------
def through(ratio):
    """Vessel volumes of gas for flow purging, ratio = start / end."""
    return math.log(ratio)


def cycles(ratio, r):
    return math.ceil(math.log(ratio) / math.log(r) - 1e-9)


def d_o2_n2(t):
    """m2/s at 1 atm, oxygen in nitrogen, t in C."""
    return constant("diffusion_n2_o2_a") * (t + 273.15) ** constant("diffusion_n2_o2_s") * 1e-4


def dead_leg(length, ratio, d):
    """Seconds until the closed end of a leg has 1/ratio of its first air, by diffusion."""
    return 4 * length**2 / (math.pi**2 * d) * math.log(4 / math.pi * ratio)


def leg_cycles(hold, n_cycles=4, r=4.0, length=0.30, d_low=None, cells=150, steps=150):
    """Air left at the closed end of a dead leg after pressure cycles. Filling pushes the
    gas like a piston into the last length/r; during `hold` seconds dy/dt = D/r y'' with
    y = 0 at the mouth; venting lets the last length/r fill the leg again."""
    d_low = d_o2_n2(20) if d_low is None else d_low
    dx, y = length / cells, [1.0] * cells                    # cell 0 is at the closed end

    def stretch(old, k):
        """Move the gas at x to x/k; the pushed-in or lost gas is free of air."""
        s, cum = 0.0, [0.0]
        for v in old:
            s += v
            cum.append(s)
        def at(q):
            q = min(q, cells)
            j = min(int(q), cells - 1)
            return cum[j] + (q - j) * old[j]
        return [(at((i + 1) * k) - at(i * k)) / k for i in range(cells)]

    for _ in range(n_cycles):
        y = stretch(y, r)
        if hold > 0:
            a = d_low / r * hold / steps / dx**2
            dia = [1 + a] + [1 + 2 * a] * (cells - 2) + [1 + 3 * a]
            for _ in range(steps):                           # implicit step, Thomas algorithm
                cp, dp = [0.0] * cells, [0.0] * cells
                cp[0], dp[0] = -a / dia[0], y[0] / dia[0]
                for i in range(1, cells):
                    m = dia[i] + a * cp[i - 1]
                    cp[i], dp[i] = -a / m, (y[i] + a * dp[i - 1]) / m
                y[-1] = dp[-1]
                for i in range(cells - 2, -1, -1):
                    y[i] = dp[i] - cp[i] * y[i + 1]
        y = stretch(y, 1 / r)
    return y[0]


BESSEL = (2.404826, 5.520078, 8.653728, 11.791534, 14.930918, 18.071064, 21.211637, 24.352472)


def cooling(hours, radius, alpha):
    """Mean of (T - T_wall)/(T_0 - T_wall) in a long cylinder with a cold wall."""
    fo = alpha * hours * 3600 / radius**2
    tail = max(0.0, 1 - sum(4 / z**2 for z in BESSEL)) if fo == 0 else 0.0
    return tail + sum(4 / z**2 * math.exp(-z**2 * fo) for z in BESSEL)


# [start: sealed]
def n2_loading(p, t):
    """mol/kg of nitrogen on the zeolite of chapter 9; p in Pa, t in C."""
    b = constant("lilsx_n2_b0") * 1e-3 * math.exp(constant("lilsx_n2_heat") / (R * (t + 273.15)))
    return constant("lilsx_saturation") * b * p / (1 + b * p)


def sealed_pressure(p1, t1, t2, gas, mass):
    """Absolute pressure at t2 of a tight vessel closed at p1, t1.
    gas: volume open to gas, m3; mass: zeolite, kg."""
    def moles(p, t):
        return p * gas / (R * (t + 273.15)) + mass * n2_loading(p, t)
    lo, hi, n = 0.0, 20 * p1, moles(p1, t1)
    for _ in range(100):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if moles(m, t2) < n else (lo, m)
    return (lo + hi) / 2
# [end: sealed]


def save_csv(name, head, rows):
    path = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data", name)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(head)
    w.writerows([[f"{x:.6g}" for x in r] for r in rows])
    if os.path.exists(path) and open(path, encoding="utf-8").read() == buf.getvalue():
        return                                         # unchanged: the figure stays up to date
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(buf.getvalue())


def main():
    def out(name, lines):
        write_output(__file__, name, [w for s in lines for w in textwrap.wrap(s, 78, subsequent_indent="    ")])

    c = constant
    D, V, tw = c("fat_vessel_diameter") / 1e3, c("fat_vessel_volume"), c("fat_vessel_wall") / 1e3
    A, H = math.pi * D**2 / 4, c("asm_bed_height")
    lim = c("asm_oil_limit")

    # a ---------------------------------------------------------------------------------
    s, total = schedule(TASKS)
    late = dict(TASKS); late["inspect"] = (14.0, TASKS["inspect"][1])
    late2 = dict(TASKS); late2["sample"] = (40.0, [])
    late3 = dict(TASKS); late3["sample"] = (90.0, [])
    redo = followers(TASKS, "clean")
    out("a_order", [f"{k:10s} d {TASKS[k][0]:4.0f}  ES {v[0]:5.0f}  LS {v[1]:5.0f}  float {v[2]:4.0f}" for k, v in s.items()]
        + [f"total {total:.0f} h; cleanliness inspector 10 h late: {schedule(late)[1]:.0f} h;"
           f" sample 10 h late: {schedule(late2)[1]:.0f} h; sample 60 h late: {schedule(late3)[1]:.0f} h",
           f"repeat from cleaning: {', '.join(redo)}: {sum(TASKS[k][0] for k in redo):.0f} h;"
           f" weld repair after filling, from hydro: "
           f"{sum(TASKS[k][0] for k in followers(TASKS, 'hydro')):.0f} h"])

    # b ---------------------------------------------------------------------------------
    area, length = shell_area(D, V)
    y_p, p_f, p_t = (read("design", k) for k in ("product_purity", "feed_pressure", "oxygen_tank_stop"))
    m1 = level(14.2, 0.4, 200, 100, 0.25, 0.8)
    out("b_level", [
        f"inner surface {area:.2f} m2, straight length {length:.3f} m; cylinder {math.pi * D * length:.2f}",
        f"oil at the limit on the whole vessel: {lim * area / 1000:.2f} g",
        f"patch 0.25 m2: {m1:.1f} mg/m2 (capture 0.8); without capture {level(14.2, .4, 200, 100, .25):.1f}",
        f"2u with balance 0.3 mg: {2 * level_error(.3, 200, 100, .25, .8):.1f} mg/m2;"
        f" patch 0.01 m2: {2 * level_error(.3, 200, 100, .01, .8):.0f} mg/m2",
        f"with u(capture) 0.08: 2u = {2 * level_error_all(m1, level_error(.3, 200, 100, .25, .8), .8, .08):.0f};"
        f" upper end {m1 + 2 * level_error_all(m1, level_error(.3, 200, 100, .25, .8), .8, .08):.0f} mg/m2",
        f"mean of 8.7 m2 at 60 and 0.02 m2 at 3000: {(8.70 * 60 + .02 * 3000) / 8.72:.1f} mg/m2",
        f"mesh wire 0.5 pitch 1.0 mm: {mesh_factor(.5, 1.0):.2f} m2 per m2; two sheets on {A:.3f} m2:"
        f" {2 * A * mesh_factor(.5, 1.0):.2f} m2",
        f"mesh wire 0.4 pitch 1.1: {mesh_factor(.4, 1.1):.3f}",
        f"oxygen partial pressure: product {y_p} x {p_f:g} = {y_p * p_f:.2f}; air"
        f" {c('air_oxygen'):.4f} x {p_f:g} = {c('air_oxygen') * p_f:.2f} bar; delivery tank {y_p} x {p_t:g} = {y_p * p_t:.2f} bar",
    ])

    # c ---------------------------------------------------------------------------------
    d60 = film(length, 60)
    mean = 2 / 3 * d60
    c0, vf = 2000.0, 1.0            # mg/L in the liquid left after washing, L left after draining
    rows = [f"film at the foot of {length:.2f} m after 60 s: {d60 * 1e6:.0f} um, mean {mean * 1e6:.0f} um,"
            f" on {area:.2f} m2: {mean * area * 1000:.2f} L; film speed Re {1000 * G0 * d60**2 / 3e-3 * d60 / 1e-6:.1f}"]
    for n in (1, 2, 3, 4, 6):
        x = after_rinses(c0, vf, 60 / n, n)
        rows.append(f"60 L in {n}: factor {(1 + 60 / n):.1f}^{n}; c = {x:.4g} mg/L, level {x * vf / area:.3g} mg/m2")
    rows += [f"start level {c0 * vf / area:.0f} mg/m2",
             f"limit of many small rinses exp(-60) = {math.exp(-60):.1e}",
             f"one rinse for a factor 1000: {999 * vf:.0f} L; three: {3 * 9 * vf:.0f} L",
             f"rinse water 300 mg/L: residue {300 * vf / area:.0f} mg/m2; three rinses give c"
             f" {after_rinses(c0, vf, 20, 3, 300):.1f} mg/L; demineralised 5 mg/L: {5 * vf / area:.2f} mg/m2",
             f"exercise: left 0.5 L, 30 L in 2: {after_rinses(1000, .5, 15, 2):.3f} mg/L;"
             f" in 1: {after_rinses(1000, .5, 30, 1):.2f}",
             f"pocket 0.05 L never mixed at 2000 mg/L = {2000 * .05:.0f} mg"]
    out("c_rinse", rows)
    save_csv("ch34-rinse.csv", ["n", "factor"], [(n, 1 / (1 + 60 / n) ** n) for n in range(1, 7)])

    # d ---------------------------------------------------------------------------------
    q, mw, dew = c("asm_dry_air_flow"), c("asm_water_left"), c("asm_dry_dew_point")
    tb = wet_bulb(20, dew)
    G_HID = 6.6e-3                       # kg/h of vapour from a hidden corner, chosen for teaching
    steel = area * tw * RHO_S
    t_hot = wet_bulb(60, dew)
    a30 = vapour(dew, 20)
    out("d_dry", [
        f"vapour density at 20 C saturated {vapour(20) * 1e3:.2f} g/m3; dew point -40: {a30 * 1e3:.3f} g/m3",
        f"wet bulb of 20 C air, dew point -40: {tb:.1f} C, saturated {vapour(tb) * 1e3:.2f} g/m3",
        f"dry time, 1 kg, 60 m3/h: at 20 C {dry_time(mw, q, 20, dew):.2f} h; at the wet bulb"
        f" {dry_time(mw, q, tb, dew):.2f} h",
        f"heat for 1 kg {L_V * mw / 1e6:.2f} MJ; steel {steel:.0f} kg, {steel * C_S / 1e3:.0f} kJ/K:"
        f" cools {L_V * mw / (steel * C_S):.1f} K if it gives all the heat",
        f"check of the wet bulb: gas gives {RHO_AIR * CP_AIR * (20 - tb) / 1e3:.2f} kJ/m3, vapour takes"
        f" {L_V * (vapour(tb) - vapour(dew, tb)) / 1e3:.2f} kJ/m3",
        f"gas density at 60 C {rho_air(60):.3f} kg/m3",
        f"air 60 C: wet bulb {t_hot:.1f} C, {vapour(t_hot) * 1e3:.1f} g/m3, {dry_time(mw, q, t_hot, dew):.2f} h",
        f"gas change time V/q = {V / q * 60:.2f} min; vapour ratio {vapour(20) / a30:.0f},"
        f" ln = {math.log(vapour(20) / a30):.2f}, time to twice the inlet"
        f" {V / q * 60 * math.log(vapour(20) / a30 - 1):.1f} min",
        f"water in the gas of a saturated vessel at 20 C: {vapour(20) * V * 1000:.0f} g",
        f"dew point -30 C: {vapour(-30, 20) * 1e3:.3f} g/m3, {vapour(-30, 20) * V * 1000:.2f} g in the vessel;"
        f" time from saturated {V / q * 60 * math.log((vapour(20) - a30) / (vapour(-30, 20) - a30)):.1f} min",
        f"zeolite that 1 kg of water puts out of work: 0.12 per 1 % -> {0.12 * 100 * mw:.0f} kg;"
        f" if concentrated at 26.5 %: {mw / c('zeolite13x_water_capacity'):.1f} kg",
        f"hidden pocket {G_HID * 1e3:.1f} g/h: excess while flowing {hidden(G_HID, q, V, .25)[0] * 1e3:.3f} g/m3,"
        f" reading {(a30 + hidden(G_HID, q, V, .25)[0]) * 1e3:.2f}; after a stop of 15 min reading"
        f" {(a30 + hidden(G_HID, q, V, .25)[1]) * 1e3:.2f} g/m3; gain 1 + q t/V = {1 + q * .25 / V:.1f}",
        f"exercise 2.5 kg, 100 m3/h, wet bulb: {dry_time(2.5, 100, tb, dew):.2f} h",
        f"example 0.6 m3, 0.4 kg, 25 m3/h, wet bulb {dry_time(.4, 25, tb, dew):.2f} h; V/q {0.6 / 25 * 60:.2f} min",
    ])
    rows = []
    t1, tau, stop, go = dry_time(mw, q, tb, dew) * 60, V / q * 60, 200, 215     # minutes
    low, high = hidden(G_HID, q, V, (go - stop) / 60)
    for x in range(0, 241):
        good = vapour(tb) if x <= t1 else a30 + (vapour(tb) - a30) * math.exp(-(min(x, stop) - t1) / tau)
        if x > go:
            good = a30 + (good - a30) * math.exp(-(x - go) / tau)
        if x <= t1:
            wet = vapour(tb)
        elif x <= stop:
            wet = a30 + low + (vapour(tb) - a30 - low) * math.exp(-(x - t1) / tau)
        elif x <= go:
            wet = a30 + low + G_HID * (x - stop) / 60 / V
        else:
            wet = a30 + low + (high - low) * math.exp(-(x - go) / tau)
        rows.append((x, good * 1e3, wet * 1e3))
    save_csv("ch34-dry.csv", ["t", "good", "pocket"], rows)

    # e ---------------------------------------------------------------------------------
    rv = 0.5 * vapour(25)
    cap = c("zeolite13x_water_capacity")
    k_still, k_wind = d_water(25) / 0.30, k_plate(1.0, 1.0)
    M1 = c("asm_bags_ordered") * c("asm_bag_mass")
    rho1 = M1 / (A * H)
    dw, cz = 0.001, 1000 * c("lilsx_heat_capacity")
    out("e_moisture", [
        f"air 25 C, 50 %: {rv * 1e3:.2f} g/m3; D {d_water(25) * 1e6:.1f} mm2/s; Sc {NU_AIR / d_water(25):.2f}",
        f"calm, 0.30 m of still air: k {k_still:.3e} m/s, {k_still * rv * A * 3.6e6:.2f} g/h;"
        f" for {dw * M1:.2f} kg {dw * M1 / (k_still * rv * A) / 86400:.1f} days",
        f"wind 1 m/s, 1 m: Re {1 / NU_AIR:.0f}, k {k_wind:.3e} m/s, {k_wind * rv * A * 3.6e6:.0f} g/h;"
        f" {dw * M1 / (k_wind * rv * A) / 3600:.1f} h; ratio {k_wind / k_still:.0f}",
        f"wet layer in the wind {k_wind * rv * 3600 / (rho1 * cap) * 1000:.2f} mm/h (capacity {cap})",
        f"humid air that holds {dw * M1:.2f} kg: {dw * M1 / rv:.0f} m3; vessel gas {V:.1f} m3 holds"
        f" {rv * V * 1000:.0f} g",
        f"capacity lost by 0.1 %: {0.12 * 0.1 * 100:.1f} %; delivered 1 % max: 12 %",
        f"0.75 kg concentrated at the capacity spoils {dw * M1 / cap:.1f} kg = {dw / cap * 100:.2f} % of the bed",
        f"heat: 3.6 % water, no loss: {0.036 * L_V / cz:.0f} K; full 26.5 %: {cap * L_V / cz:.0f} K",
        f"bag 25 kg open 0.12 m2 wind: {0.001 * 25 / (k_plate(1, .35) * rv * .12) / 60:.0f} min to 0.1 %;"
        f" k {k_plate(1, .35):.2e}",
        f"rainy air 25 C, 90 %: {0.9 * vapour(25) * 1e3:.1f} g/m3",
    ])
    save_csv("ch34-open.csv", ["t", "calm", "wind", "rain"], [
        (t, k_still * rv * A * t * 3600 / M1 * 100, k_wind * rv * A * t * 3600 / M1 * 100,
         k_wind * 1.8 * rv * A * t * 3600 / M1 * 100) for t in [x * .1 for x in range(0, 81)]])

    # f ---------------------------------------------------------------------------------
    M0 = c("asm_bags_loaded") * c("asm_bag_mass")
    rho0, rp, d = M0 / (A * H), c("asm_pellet_density"), c("asm_pellet_diameter")
    vt = terminal(d, rp)
    settle = math.sqrt(2 * d / G0)
    out("f_fill", [
        f"section {A:.4f} m2, chamber {A * H:.4f} m3",
        f"28 bags: {M0:.0f} kg, {rho0:.1f} kg/m3, solid {rho0 / rp:.4f}, void {1 - rho0 / rp:.3f}",
        f"30 bags: {M1:.0f} kg, {rho1:.1f} kg/m3, solid {rho1 / rp:.4f}, void {1 - rho1 / rp:.3f}",
        f"loose limit {c('packing_loose') * rp:.0f}, close limit {c('packing_close') * rp:.0f} kg/m3"
        f" -> {c('packing_loose') * rp * A * H:.0f} to {c('packing_close') * rp * A * H:.0f} kg",
        f"pellet mass {math.pi / 6 * d**3 * rp * 1e6:.2f} mg; terminal speed {vt:.2f} m/s,"
        f" Re {vt * d / NU_AIR:.0f}, Cd {drag(vt * d / NU_AIR):.2f}",
        *[f"fall {z} m: {fall(z, vt):.2f} m/s with drag, {math.sqrt(2 * G0 * z):.2f} without" for z in (.25, .5, 1., 2., 3.)],
        f"time to fall one diameter {settle * 1000:.1f} ms",
        f"sock 0.10 m, 0.5 kg/s: flux {0.5 / (math.pi * .01 / 4):.0f} kg/m2/s, quiet"
        f" {quiet_time(0.5 / (math.pi * .01 / 4), d, rp) * 1000:.1f} ms",
        f"spread on the section, 0.5 kg/s: flux {0.5 / A:.3f}, quiet {quiet_time(0.5 / A, d, rp):.2f} s;"
        f" 750 kg in {750 / .5 / 60:.0f} min; surface rises {0.5 / A / rho1 * 1000:.2f} mm/s",
        f"flux at which both times are equal: {math.pi / 6 * rp * d / settle:.0f} kg/m2/s",
        f"share of the bed within 2 d of the wall {8 * d / D * 100:.1f} %",
        f"Ergun viscous factor (1-e)^2/e^3, loose over dense: "
        f"{((rho0 / rp)**2 / (1 - rho0 / rp)**3) / ((rho1 / rp)**2 / (1 - rho1 / rp)**3):.2f}",
    ])

    # g ---------------------------------------------------------------------------------
    gap = sink(H, rho0, rho1)
    F0, x0 = c("asm_spring_load"), c("asm_plate_stroke")
    ks = F0 / x0
    need = hold_force(c("asm_blowdown_drop"), M1, A)
    need0 = hold_force(c("asm_blowdown_drop"), M0, A)
    ok = (F0 - need) / ks
    ok0 = (F0 - need0) / ks
    out("g_settle", [
        f"sink {gap * 1000:.1f} mm = 1.5 (1 - {rho0:.1f}/{rho1:.1f}); empty space {gap * A * 1000:.0f} L;"
        f" missing mass {rho1 * A * gap:.1f} kg",
        f"gap left when the springs end: {(gap - x0) * 1000:.0f} mm",
        f"spring rate {ks / 1000:.0f} N/mm",
        f"bed weight per area {M1 * G0 / A:.0f} Pa = {M1 * G0 / A / 1e5:.4f} bar; 700 kg: {M0 * G0 / A:.0f} Pa",
        f"upward force {c('asm_blowdown_drop') * A:.0f} N, weight {M1 * G0:.0f} N; need {need:.0f} N;"
        f" with 700 kg {need0:.0f} N",
        f"allowed sink, 750 kg: {ok * 1000:.1f} mm = {ok / H * 100:.2f} % of the height"
        f"; 700 kg: {ok0 * 1000:.1f} mm",
        f"from {rho1 / rp:.4f} to close packing: {sink(H, rho1 / rp, .64) * 1000:.0f} mm;"
        f" from 28 bags: {sink(H, rho0 / rp, .64) * 1000:.0f} mm",
        *[f"taps {n:7.0f}: solid {compaction(n):.4f}, sink {sink(H, .575, compaction(n)) * 1000:.1f} mm"
          for n in (0, 1, 10, 100, 1e3, 1e4, 1e5)],
        f"example: 0.6 m bed, 1.2 m, 610 to 655: {sink(1.2, 610, 655) * 1000:.0f} mm",
    ])
    save_csv("ch34-taps.csv", ["n", "sink"], [
        (10 ** (k / 20), sink(H, .575, compaction(10 ** (k / 20))) * 1000) for k in range(0, 101)])

    # h ---------------------------------------------------------------------------------
    gas = V - M1 / rp * (1 - 0.33)
    r = 4.0
    ratio = 100.0
    rows = [
        f"factor {ratio:.0f}: flow purge {through(ratio):.2f} volumes = {through(ratio) * V:.1f} m3,"
        f" {through(ratio) * V / q * 60:.1f} min",
        f"pressure purge r = 4: n = {math.log(ratio) / math.log(r):.2f} -> {cycles(ratio, r)};"
        f" gas {cycles(ratio, r) * (r - 1) * V:.1f} m3 at P_L",
        *[f"r {x}: (r-1)/ln r = {(x - 1) / math.log(x):.3f}" for x in (1.5, 2, 4, 7)],
        f"dead end 0.30 m, oxygen in nitrogen: t = {dead_leg(.30, ratio, d_o2_n2(20)):.0f} s ="
        f" {dead_leg(.30, ratio, d_o2_n2(20)) / 3600:.2f} h (D {d_o2_n2(20) * 1e6:.2f} mm2/s)",
        f"dead end by pressure, ideal mixing, 4 cycles 1/{r**4:.0f}",
        "dead end by pressure, piston and diffusion, 4 cycles 1 to 4 bar: " + ", ".join(
            f"hold {m} min {leg_cycles(m * 60) * 100:.1f} %" for m in (0, 1, 10, 30, 50)),
        f"time scale (l/r)^2/(D/r) = {.09 / (r * d_o2_n2(20)) / 60:.0f} min",
        f"gas volume with the bed in: {gas:.3f} m3 (pellet pores counted)",
    ]
    kb, rb = c("asm_bed_conductivity"), D / 2
    al = kb / (rho1 * c("lilsx_heat_capacity") * 1000)
    rows += [f"bed diffusivity {al:.2e} m2/s; R^2/alpha {rb**2 / al / 86400:.1f} days;"
             f" depth sqrt(pi alpha t) after 12 h {math.sqrt(math.pi * al * 43200):.2f} m",
             "bed of 25 C, wall at 0 C, mean temperature: " + ", ".join(
                 f"{h / 24:g} d {25 * cooling(h, rb, al):.1f} C" for h in (12, 24, 48, 120, 240)),
             f"same after 5 d with k = 0.13 and 0.30: {25 * cooling(120, rb, al * .65):.1f},"
             f" {25 * cooling(120, rb, al * 1.5):.1f} C; after 12 h {25 * cooling(12, rb, al * .65):.0f},"
             f" {25 * cooling(12, rb, al * 1.5):.0f} C",
             f"time until 5 % of the difference is left: {rb**2 / (5.783 * al) * math.log(.692 / .05) / 86400:.1f} days"]
    for p in (1.5e5, 2.0e5, 2.5e5):
        rows.append(f"sealed at {p / 1e5:.1f} bar abs, 25 C: " + ", ".join(
            f"{t} C {sealed_pressure(p, 25, t, gas, M1) / 1e5:.3f}" for t in (0, -10, 40))
            + f"; empty vessel at 0 C {p / 1e5 * 273.15 / 298.15:.3f}, -10 C {p / 1e5 * 263.15 / 298.15:.3f}")
    p1 = 1.5e5
    p0 = sealed_pressure(p1, 25, 0, gas, M1)
    rows += [f"25 C, 1.5 bar: gas {p1 * gas / (R * 298.15):.0f} mol, loading {n2_loading(p1, 25):.3f} mol/kg,"
             f" {M1 * n2_loading(p1, 25):.0f} mol on the zeolite",
             f"0 C, {p0 / 1e5:.3f} bar: gas {p0 * gas / (R * 273.15):.0f} mol, loading {n2_loading(p0, 0):.3f},"
             f" {M1 * n2_loading(p0, 0):.0f} mol",
             f"exercise factor 50: flow {through(50):.2f}; r = 5: {math.log(50) / math.log(5):.2f}"]
    pp = 1.013e5
    cold, hot = read("design", "site_herat_temperature_cold"), read("design", "site_herat_temperature_hot")
    lo, hi = 1e5, 6e5
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if sealed_pressure(m, 25, cold, gas, M1) < 1.1e5 else (lo, m)
    dq = n2_loading(4e5, 25) - n2_loading(1e5, 25)
    rows += [f"one pressure cycle 1 to 4 bar abs with the bed in, 25 C: gas {3e5 * gas / (R * 298.15):.0f} mol,"
             f" zeolite {M1 * dq:.0f} mol; empty vessel {3e5 * V / (R * 298.15):.0f} mol",
             f"first filling with nitrogen to 1.5 bar, no heat loss: {n2_loading(1.5e5, 25):.2f} x {c('lilsx_n2_heat') / 1000:.1f} / {cz / 1000:.3f} ="
             f" {n2_loading(1.5e5, 25) * c('lilsx_n2_heat') / cz:.0f} K (upper estimate)"]
    b_of = lambda t: n2_loading(1.0, t) / c("lilsx_saturation") * 1e5              # noqa: E731
    rows.append(f"b of nitrogen: 25 C {b_of(25):.3f}, 0 C {b_of(0):.3f} 1/bar; loadings at 25 C:"
                f" 1 bar {n2_loading(1e5, 25):.2f}, 4 bar {n2_loading(4e5, 25):.2f} mol/kg")
    rows.append(f"seal at 25 C so that {cold:.0f} C keeps 1.10 bar: {hi / 1e5:.2f} bar abs"
                f" = {(hi - pp) / 1e5:.2f} gauge; at {hot:.0f} C {sealed_pressure(hi, 25, hot, gas, M1) / 1e5:.2f};"
                f" loading at closing {n2_loading(hi, 25):.2f} mol/kg, heats by at most"
                f" {n2_loading(hi, 25) * c('lilsx_n2_heat') / cz:.0f} K")
    out("h_purge", rows)
    save_csv("ch34-sealed.csv", ["t", "bed", "empty"], [
        (t, sealed_pressure(1.5e5, 25, t, gas, M1) / 1e5, 1.5 * (t + 273.15) / 298.15) for t in range(-15, 43)])
    save_csv("ch34-purge.csv", ["v", "flow"], [(x * .1, math.exp(-x * .1)) for x in range(0, 91)])
    save_csv("ch34-cycles.csv", ["v", "left"], [(n * 3, 4.0**-n) for n in range(0, 4)])

    # i ---------------------------------------------------------------------------------
    u_bag, u_h, u_d = 0.05, 0.005, 0.002
    um, uh, ud = u_bag * math.sqrt(30) / M1, u_h / H, 2 * u_d / D
    ur = math.sqrt(um**2 + uh**2 + ud**2)
    ur0 = math.sqrt((u_bag * math.sqrt(28) / M0)**2 + uh**2 + ud**2)
    out("i_release", [
        f"relative u: mass {um * 100:.4f} %, height {uh * 100:.3f} %, diameter {ud * 100:.2f} %; sum {ur * 100:.3f} %",
        f"density {rho1:.1f} +- {2 * ur * rho1:.1f}; first filling {rho0:.1f} +- {2 * ur0 * rho0:.1f} (k = 2)",
        f"one bag missing changes the density by {25 / 750 * 100:.1f} %; height 50 mm",
        f"scale of bags off by 1 %: 7.5 kg = {0.01 * H * 1000:.0f} mm",
    ])

    # the vessel of the project, by name -----------------------------------------------
    d_ = lambda k: read("design", k)                                               # noqa: E731
    Dp, Vp, Hp = d_("vessel_inner_diameter"), d_("vessel_volume"), d_("bed_height")
    Mp, rhop, Ap = d_("bed_zeolite_mass"), d_("bed_bulk_density"), d_("bed_area")
    ap = shell_area(Dp, Vp)[0]
    rpp = rhop / (1 - c("lilsx_bed_void_fraction"))                # pellet density of the project bed
    rho_ball, loose = c("internals_ball_density"), c("packing_loose") * rpp
    m_ball, v_ball = ball_mass(rho_ball, Dp, d_("bed_balls_height"))
    space = d_("vessel_shell_length") - d_("bed_guard_height")
    dp_up = d_("bed_pressure_drop_max") * 1e5
    l_top = d_("vessel_strainer_length_top")
    level_top = Dp / 4 - l_top / 1000                              # end of the strainer above the tangent line
    v_free, v_head = free_above(Dp, level_top), math.pi * Dp**3 / 24
    d_t, t_t = vessel.STRAINER_OD, vessel.STRAINER_T               # mm
    open_ = vessel.s.open_plate(vessel.HOLE, vessel.PITCH), vessel.s.open_screen(vessel.MESH, vessel.WIRE)
    phi, a_t = math.prod(open_), math.pi * (d_t - 2 * t_t)**2 / 4e6
    v_sink = sink(Hp, rho0, rhop) * Ap
    cap, half = d_("train_capacity"), d_("cycle_half_time")
    n_more = v_sink * proc.recovery_estimate()["drop"] / (R * proc.BASE.T_feed)
    n_prod = cap * proc.MOL_PER_NM3 / 3600 * half
    lost = proc.TOP_LOST * n_more / n_prod
    s_good = sink(Hp, rhop, c("packing_close") * rpp)              # bed filled to the design density, then close packing
    lost_good = lost * s_good * Ap / v_sink
    out("j_project", [
        f"diameter {Dp} m, zeolite {Hp} m, {Mp:.1f} kg, {rhop:.1f} kg/m3, section {Ap:.4f} m2",
        f"inner surface {ap:.2f} m2; oil at the limit {lim * ap / 1000:.2f} g",
        f"mass at the loose density {rho0:.1f}: {rho0 * Ap * Hp:.1f} kg, missing {Mp - rho0 * Ap * Hp:.1f} kg",
        f"sink from {rho0:.1f} to {rhop:.1f}: {sink(Hp, rho0, rhop) * 1000:.0f} mm;"
        f" from {rhop:.1f} to close packing {sink(Hp, rhop, c('packing_close') * rpp) * 1000:.0f} mm",
        f"open in a wind of 1 m/s along the diameter {Dp} m until 0.1 % water: k {k_plate(1.0, Dp):.2e} m/s,"
        f" {dw * Mp / (k_plate(1.0, Dp) * rv * Ap) / 3600:.1f} h",
        f"balls: density {rho_ball:.0f} kg/m3, volume {v_ball:.4f} m3, {m_ball:.1f} kg; alumina"
        f" {d_('bed_guard_height') * 1000:.0f} mm, {d_('bed_guard_mass'):.1f} kg",
        f"space for the zeolite {space * 1000:.0f} mm; {Mp:.1f} kg fill {bed_length(Mp, rho0, Ap) * 1000:.0f} mm at"
        f" {rho0:.1f} kg/m3 and {bed_length(Mp, loose, Ap) * 1000:.0f} mm at the loose limit {loose:.0f} kg/m3"
        f" (pellet {rpp:.0f} kg/m3)",
        f"upper head: strainer {l_top:.0f} mm, balls level {level_top * 1000:.0f} mm above the tangent line, free"
        f" {v_free * 1000:.2f} L of {v_head * 1000:.1f} L; balls poured {rho_ball * (v_ball - v_free):.1f} kg:"
        f" below {rho_ball * v_head:.1f}, on top {rho_ball * (v_ball - v_head - v_free):.1f} kg;"
        f" 10 mm of level {rho_ball * Ap * .01:.1f} kg",
        f"strainer: phi {phi:.4f}, side of N2 over bore {strainer_ratio(phi, d_t, t_t, l_top):.2f}; gas in the tube"
        f" {d_('bed_velocity_down_max')} x {Ap:.4f} / {a_t:.6f} = {d_('bed_velocity_down_max') * Ap / a_t:.1f} m/s",
        f"after a sink of {sink(Hp, rho0, rhop) * 1000:.0f} mm: {v_sink * 1000:.1f} L more, free"
        f" {(v_free + v_sink) * 1000:.0f} L; gas lost per half cycle {n_more:.2f} mol, product lost"
        f" {proc.TOP_LOST * n_more:.2f} of {n_prod:.2f} mol = {100 * lost:.1f} %; train {cap:g} ->"
        f" {cap * (1 - lost):.1f} Nm3/h, design peak {d_('demand_design_peak')}",
        f"after a sink of {s_good * 1000:.1f} mm, bed filled to the design density: {s_good * Ap * 1000:.1f} L more;"
        f" product lost {lost_good * n_prod:.2f} mol = {100 * lost_good:.1f} %; train {cap:g} ->"
        f" {cap * (1 - lost_good):.1f} Nm3/h",
        f"largest upward pressure loss {dp_up:.0f} Pa: force {dp_up * Ap:.0f} N, weight of the zeolite"
        f" {Mp * G0:.0f} N, hold-down force needed {hold_force(dp_up, Mp, Ap):.0f} N",
    ])

    # examples --------------------------------------------------------------------------
    Ae = math.pi * .6**2 / 4
    r0, r1e = 168 / (Ae * 1.0), 178 / (Ae * 1.0)
    p5 = 0.4
    out("m_examples", [
        f"D 0.6, H 1.0: section {Ae:.4f}; 168 kg {r0:.1f}, 178 kg {r1e:.1f} kg/m3; sink"
        f" {sink(1.0, r0, r1e) * 1000:.1f} mm; void {1 - r0 / rp:.3f}, {1 - r1e / rp:.3f}",
        f"weight/area {178 * G0 / Ae:.0f} Pa; dp 0.10 bar: need {hold_force(1e4, 178, Ae):.0f} N;"
        f" 178 kg to close packing {sink(1.0, r1e / rp, .64) * 1000:.0f} mm",
        f"rinse 0.4 L left, 1500 mg/L, 3.2 m2: start {1500 * p5 / 3.2:.0f} mg/m2;"
        f" one 12 L: {after_rinses(1500, p5, 12, 1) * p5 / 3.2:.2f}; 2 x 6: {after_rinses(1500, p5, 6, 2) * p5 / 3.2:.3f};"
        f" 3 x 4: {after_rinses(1500, p5, 4, 3) * p5 / 3.2:.4f}",
        f"one rinse to 1 mg/m2: {p5 * (1500 * p5 / 3.2 - 1):.0f} L;"
        f" three: {3 * p5 * ((1500 * p5 / 3.2) ** (1 / 3) - 1):.1f} L",
        f"purge 0.35 m3 r 6 factor 400: flow {through(400):.2f} vol = {through(400) * .35:.2f} m3; n"
        f" {math.log(400) / math.log(6):.2f} -> {cycles(400, 6)}; gas {cycles(400, 6) * 5 * .35:.2f} m3",
    ])
    k5, need168 = 1500 / 25, hold_force(1e4, 168, Ae)
    both = dict(TASKS); both["inspect"] = (14.0, TASKS["inspect"][1]); both["sample"] = (95.0, [])
    inner = dict(TASKS); inner["internals"] = (90.0, [])
    d6 = hold_force(c("asm_blowdown_drop"), M1, A)
    s6 = round(sink(H, rho1 / rp, .64) * 1000)
    out("z_exercises", [
        f"example 1: need with 168 kg {need168:.0f} N; spring 1500 N, 25 mm, {k5:.0f} N/mm: allowed sink"
        f" {(1500 - need168) / k5:.1f} mm",
        f"self-test a3: internals 90 h: end {schedule(inner)[1]:.0f} h",
        f"self-test c3: half the retained liquid: factor {((1 + 40) / (1 + 20))**3:.1f}",
        f"self-test d3: dew point -60: {vapour(-60, 20) * 1e3:.3f} g/m3; time"
        f" {(1 - dry_time(1, q, wet_bulb(20, -60), -60) / dry_time(1, q, tb, dew)) * 100:.1f} % shorter",
        f"self-test e3: rain {dw * M1 / (k_wind * 1.8 * rv * A) / 3600:.1f} h",
        f"self-test g3: {sink(2.0, 620, 645) * 1000:.0f} mm",
        f"self-test i3: 1.5 bar, 0 C, tight: {1.5 * 273.15 / 298.15:.2f} bar",
        f"self-test j3: {M1 / (A * 1.46):.0f} kg/m3, solid {M1 / (A * 1.46) / rp:.3f}; 40 mm hold"
        f" {M1 / 1.46 * .04:.0f} kg",
        f"1: inspector 10 h late and sample test 95 h: end {schedule(both)[1]:.0f} h",
        f"2: pipe 50 mm, 12 m: {math.pi * .05 * 12:.2f} m2, {math.pi * .05 * 12 * lim:.0f} mg",
        f"3: {level(6.1, .5, 150, 50, .10, .75):.0f} +- {2 * level_error(.3, 150, 50, .10, .75):.0f} mg/m2",
        f"5: 2.5 kg spoils at most {12 * 2.5:.0f} kg of zeolite",
        f"6: k 1.5 m of still air {d_water(25) / 1.5:.2e}: {k_still * .3 / 1.5 * rv * A * 3.6e6:.2f} g/h",
        f"8: spring 50 N/mm, sink {s6} mm: F0 = {d6 + 50 * s6:.0f} N, pressed by {(d6 + 50 * s6) / 50:.0f} mm",
        f"10: 2.9 bar at 25 C, at 10 C: with zeolite {sealed_pressure(2.9e5, 25, 10, V - M1 / rp * .67, M1) / 1e5:.2f}"
        f" bar, empty {2.9 * 283.15 / 298.15:.2f} bar",
        f"9: dead end 0.15 m: {dead_leg(.15, ratio, d_o2_n2(20)) / 3600:.2f} h",
    ])
    src = "companion/ch34/assembly.py"
    rec = lambda v, u, n: {"value": round(v, 5), "unit": u, "note": n, "tag": "computed",     # noqa: E731
                           "source": src, "retrieved": "2026-12-25"}
    publish("ch34", {"example_bed_sink": rec(gap, "m", "sink of the badly filled example bed, 700 to 750 kg"),
                     "example_bed_density": rec(rho1, "kg/m3", "bulk density of the well filled example bed"),
                     "example_seal_pressure": rec(hi / 1e5, "bar", "absolute nitrogen pressure at 25 C that keeps"
                                                  " 1.1 bar at the cold design temperature of Herat, example vessel with bed")})


if __name__ == "__main__":
    main()
