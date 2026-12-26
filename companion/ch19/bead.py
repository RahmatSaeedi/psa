"""Chapter 19: loads on one bead, impact, breakage, dust, water during handling.

    python companion/ch19/bead.py              # seconds

Every function is one formula of the text, in SI units.
"""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, write_output  # noqa: E402
from scipy.optimize import fsolve  # noqa: E402

G = constant("standard_gravity")
R = constant("gas_constant")
RHO_P = constant("psa_pellet_density")            # kg/m3
EPS = constant("psa_bed_porosity")
D_P = constant("psa_pellet_diameter")             # m
RHO_AIR, MU_AIR = 1.18, 1.85e-5                   # 25 C, 1 atm
E_BEAD = 2.0e9                                    # Pa, assumed, see U- entry
CRUSH = 4.448                                     # N, 1.0 lbf, patent 2010
WATER = constant("molar_mass_water") / 1000       # kg/mol
D_VAP = 2.5e-5                                    # m2/s, water in air, 25 C
Q_WATER = 12.9                                    # mol/kg, chapter 13, 5A


# [start: load]
def janssen(z, D, load, mu_w=0.35, K=0.4):
    """Vertical stress (Pa) at depth z when weight and gas add `load`
    (Pa/m) and the wall carries part of it by friction."""
    k = 4 * mu_w * K / D
    return load / k * (1 - math.exp(-k * z))


def bead_force(stress, d, eps=EPS):
    """Mean force (N) carried by a bead that a horizontal plane cuts."""
    return stress * math.pi * d**2 / (6 * (1 - eps))
# [end: load]


# [start: fall]
def drag(Re):
    """Schiller and Naumann, sphere, Re below about 1000."""
    return 24 / Re * (1 + 0.15 * Re**0.687)


def terminal(d):
    """Final speed of a falling bead (m/s)."""
    v = 1.0
    for _ in range(200):
        v = math.sqrt(4 * d * G * RHO_P
                      / (3 * drag(RHO_AIR * v * d / MU_AIR) * RHO_AIR))
    return v


def speed(h, d):
    v = terminal(d)
    return v * math.sqrt(1 - math.exp(-2 * G * h / v**2))


def impact(v, d, E=E_BEAD):
    """Largest force (N) when a bead hits a hard floor: Hertz contact."""
    mass = RHO_P * math.pi * d**3 / 6
    return ((4 / 3 * E * math.sqrt(d / 2))**0.4
            * (1.25 * mass * v**2)**0.6)
# [end: fall]


def broken(F, mean, m):
    """Share of beads that break below the force F: Weibull."""
    return 1 - math.exp(-(F * math.gamma(1 + 1 / m) / mean)**m)


def scatter(m):
    """Standard deviation over mean."""
    a, b = math.gamma(1 + 1 / m), math.gamma(1 + 2 / m)
    return math.sqrt(b / a**2 - 1)


# [start: dust]
def worn_share(k, F, slip, d, H):
    """Archard: volume rubbed off one bead over its volume."""
    return 6 * k * F * slip / (math.pi * d**3 * H)


def ergun(u, d, eps, rho, mu):
    return (150 * mu * (1 - eps)**2 * u / (eps**3 * d**2)
            + 1.75 * rho * (1 - eps) * u**2 / (eps**3 * d))


def with_fines(x, d_f, d=D_P, eps=EPS):
    """A layer whose voids hold fines, volume x per volume of beads:
    new void fraction and mean diameter by surface."""
    eps2 = eps - x * (1 - eps)
    return eps2, (1 + x) / (1 / d + x / d_f)
# [end: dust]


# [start: drum]
def vapour(t, phi):
    """Water in air, mol/m3."""
    p = 610.94 * math.exp(17.625 * t / (t + 243.04))
    return phi * p / (R * (t + 273.15))


def bead_time(w, c_w, d, v):
    """Seconds for one bead in fresh air to take up the mass share w."""
    Re, Sc = RHO_AIR * v * d / MU_AIR, MU_AIR / RHO_AIR / D_VAP
    kf = (2 + 1.1 * Sc**(1 / 3) * Re**0.6) * D_VAP / d
    return w / WATER * RHO_P * d / (6 * kf * c_w), kf
# [end: drum]


def fold(rows):
    """No printed line over 78 columns."""
    out = []
    for r in rows:
        out += (textwrap.wrap(r, 78, subsequent_indent="    ")
                if len(r) > 78 else [r])
    return out


def table(name, rows):
    write_output(__file__, name, fold(rows))


def csv_out(name, rows):
    path = os.path.join(ROOT, "diagrams", "data", "ch19-" + name + ".csv")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")


def lesson_load():
    with open(os.path.join(HERE, "expected", "loads.json")) as fh:
        cases = json.load(fh)
    run = cases[0]                                # 20 cells, step 0.002 s
    own = run["own"]
    stress, step, slope, t = run["stress"]
    gas = stress - own * 1.2
    rows = [f"own weight {own:.0f} Pa/m; 1.2 m: {own * 1.2:.0f} Pa",
            f"simulator, base case: worst in step {step} at {t:.1f} s:"
            f" gas {gas:.0f} Pa",
            f"  sum {stress:.0f} Pa; steepest gradient {slope:.0f} Pa/m",
            "largest upward gradient over the weight, from Ergun with the"
            " local velocity | from the pressures of two cells:"]
    for c in cases:
        rows.append(f"  {c['cells']} cells, step {c['dt']} s: {c['drag'][1]}"
                    f" {c['drag'][0] / own:.2f} | {c['lift'][1]}"
                    f" {c['lift'][0] / own:.2f}; Ergun, equalise"
                    f" {c['top'] / own:.2f}; stress {c['stress'][0]:.0f} Pa")
    mean = stress / 1.2
    F = bead_force(stress, D_P)
    n = 1000 / (RHO_P * math.pi * D_P**3 / 6)
    rows += [f"force per bead without wall {F:.4f} N, crush strength"
             f" {CRUSH:.2f} N: ratio {CRUSH / F:.0f}",
             f"beads in 1000 kg {n:.3e}, ln {math.log(n):.1f}; largest of"
             f" them {F * math.log(n):.2f} N"]
    weak = 6 * (F * math.gamma(1 + 1 / 3) / CRUSH)**3
    rows.append(f"  share broken, exponential forces, m = 3: {weak:.2e}")
    rows.append(f"    = {weak * n:.0f} beads, {weak * 1e6:.1f} g in 1000 kg")
    for D in (0.5, 1.0, 2.0):
        s = janssen(1.2, D, mean)
        rows.append(f"D {D} m: at the bottom {s:.0f} Pa ="
                    f" {s / stress:.2f} of the value without wall")
    table("e_load", rows)
    csv_out("janssen", ["z,free,wide,narrow"] + [
        f"{z / 20:.2f},{mean * z / 20 / 1e3:.4f},"
        f"{janssen(z / 20, 1.0, mean) / 1e3:.4f},"
        f"{janssen(z / 20, 0.5, mean) / 1e3:.4f}" for z in range(0, 61)])
    return F


def lesson_fall(F0):
    v = terminal(D_P)
    K1 = 4 / 3 * E_BEAD * math.sqrt(D_P / 2)
    rows = [f"contact stiffness {K1:.3e} N/m^1.5; F0 at mean {CRUSH} N: "
            + ", ".join(f"m {m}: {CRUSH / math.gamma(1 + 1 / m):.3f} N"
                        f" (Gamma {math.gamma(1 + 1 / m):.4f})"
                        for m in (3, 6)),
            f"bead {1e6 * RHO_P * math.pi * D_P**3 / 6:.2f} mg; final speed"
            f" {v:.2f} m/s, Re {RHO_AIR * v * D_P / MU_AIR:.0f},"
            f" drag {drag(RHO_AIR * v * D_P / MU_AIR):.3f}",
            "   h m    v m/s     F N  F/static  broken, m = 3, %   m = 6, %"]
    for h in (0.1, 0.5, 1.0, 2.0, 3.0, 5.0):
        F = impact(speed(h, D_P), D_P)
        rows.append(f"{h:4.1f} {speed(h, D_P):8.2f} {F:7.2f} {F / F0:8.0f}"
                    f" {100 * broken(F, CRUSH, 3):18.1f}"
                    f" {100 * broken(F, CRUSH, 6):16.1f}")
    for E in (0.5e9, 2e9, 10e9):
        rows.append(f"E {E / 1e9:4.1f} GPa: F at 1 m"
                    f" {impact(speed(1, D_P), D_P, E):.2f} N")
    F1 = impact(speed(1, D_P), D_P)
    for mean in (CRUSH, 25):
        rows.append(f"fall of 1 m, mean {mean} N, m 3: broken"
                    f" {100 * broken(F1, mean, 3):.2f} %")
    rows.append(f"E / (1 - 0.25^2) instead of E: force x"
                f" {(1 / (1 - 0.25**2))**0.4:.3f}")
    for d in (0.8, 1.6, 2.5):
        x = d / 1000
        rows.append(f"d {d} mm: F/d2 at 1 m, in vacuum"
                    f" {impact(math.sqrt(2 * G), x) / x**2 / 1e6:.3f} MPa,"
                    f" in air {impact(speed(1, x), x) / x**2 / 1e6:.3f} MPa")
    rows.append("scatter: " + ", ".join(
        f"m {m}: {scatter(m):.3f}" for m in (2, 3, 4, 6, 10)))
    for mean in (10, 25):
        rows.append(f"mean {mean} N, below 4 N: " + ", ".join(
            f"m {m}: {100 * broken(4, mean, m):.3f} %" for m in (2, 3, 6)))
    table("f_fall", rows)
    csv_out("impact", ["h,F,low,high"] + [
        f"{h / 20:.2f},{impact(speed(h / 20, D_P), D_P):.4f},"
        f"{impact(speed(h / 20, D_P), D_P, 0.5e9):.4f},"
        f"{impact(speed(h / 20, D_P), D_P, 10e9):.4f}"
        for h in range(0, 101)])
    csv_out("weibull", ["F,m3,m6"] + [
        f"{f / 10},{100 * broken(f / 10, CRUSH, 3):.3f},"
        f"{100 * broken(f / 10, CRUSH, 6):.3f}" for f in range(0, 101)])


def lesson_dust(F0):
    rows = [f"settling 1.2 m from 0.40 to 0.38:"
            f" {1000 * 1.2 * 0.02 / 0.62:.1f} mm; to 0.39:"
            f" {1000 * 1.2 * 0.01 / 0.61:.1f} mm"]
    cycles = 8000 * 3600 / 86 * 10
    k, H, slip = 1e-4, 2e7, 1e-5
    x = worn_share(k, F0, slip * cycles, D_P, H)
    rows += [f"cycles in ten years of 8000 h, 86 s: {cycles:.3e}",
             f"k 1e-4, H 20 MPa, F {F0:.4f} N, slip 0.01 mm: path"
             f" {slip * cycles:.1f} m",
             f"  worn {100 * x:.3f} %; slip 0.1 mm {1000 * x:.2f} %;"
             f" slip 1 mm {10000 * x:.1f} %"]
    u, rho, mu = 0.24, 6e5 * 0.02896 / (R * 298.15), MU_AIR
    base = ergun(u, D_P, EPS, rho, mu)
    rows.append(f"gradient at {u} m/s, 6 bar: clean {base:.0f} Pa/m")
    out = ["x,r50,r200"]
    for i in range(0, 21):
        x = i / 100
        r = []
        for df in (5e-5, 2e-4):
            e2, d2 = with_fines(x, df)
            r.append(ergun(u, d2, e2, rho, mu) / base)
        out.append(f"{100 * x},{r[0]:.4f},{r[1]:.4f}")
        if i in (1, 2, 5, 10):
            e2, d2 = with_fines(x, 5e-5)
            rows.append(f"fines {100 * x:.0f} %, 50 um: void {e2:.4f},"
                        f" d {1000 * d2:.3f} mm, x {r[0]:.2f};"
                        f" 200 um: x {r[1]:.2f}")
    csv_out("fines", out)
    table("g_dust", rows)


def lesson_water():
    c = vapour(25, 0.6)
    mass, rho_b = 135.0, 630.0
    rows = [f"air 25 C, 60 %: {c:.3f} mol/m3 = {c * WATER * 1e3:.1f} g/m3"]
    for v in (0.0, 0.2, 5.0):
        t, kf = bead_time(0.01, c, D_P, v)
        rows.append(f"bead in air at {v} m/s: k_f {kf:.4f} m/s, 1 % after"
                    f" {t:.2f} s")
    a = 0.01 / (c * WATER)
    rows.append(f"air that holds the water for 1 %: {a:.2f} m3 per kg,"
                f" {a * 135:.0f} m3 per drum")
    vb = 1 / rho_b
    rows.append(f"poured bed, void gas {EPS * vb * 1000:.2f} L/kg brings"
                f" {100 * EPS * vb * c * WATER:.6f} % water")
    # breathing: air taken up by a drum between a warm day and a cool night
    sys.path.insert(0, os.path.dirname(HERE))
    from ch19.sorbents import Y_N, Y_O, lithium
    z = lithium()
    P = 0.897                                     # atm, Herat, 920 m
    warm, cool = (sum(z.q(Y_N * P, Y_O * P, 273.15 + t)) for t in (35, 15))
    n = mass * (cool - warm)
    vol = n * R * 298.15 / (P * 101325)
    empty = 0.216 * EPS * 20 / 298            # gas between the grains only
    water = n * c * R * 298.15 / (P * 101325) * WATER
    rows += [f"breathing 35 to 15 C, {P} atm: {warm:.3f} -> {cool:.3f} mol/kg;"
             f" {n:.1f} mol = {1000 * vol:.0f} L",
             f"  the same drum full of sand: {1000 * empty:.1f} L",
             f"  water {1000 * water:.1f} g a day; 1 % of 135 kg after"
             f" {1350 / (1000 * water):.0f} days"]
    depth = math.sqrt(0.15 / (rho_b * 1172) * 86400 / math.pi)
    rows.append(f"  daily swing goes {1000 * depth:.0f} mm into the grains:"
                f" {100 * (1 - (1 - depth / 0.285)**2):.0f} % of the drum")
    pN, pO = Y_N * P, Y_O * P
    rows.append(f"  p_N {pN:.3f} p_O {pO:.3f} atm; b_N, b_O at 35 C:"
                f" {z.b(0, 308.15):.3f} {z.b(1, 308.15):.4f}; at 15 C:"
                f" {z.b(0, 288.15):.3f} {z.b(1, 288.15):.4f} 1/atm")
    y_w = c * R * 298.15 / (P * 101325)
    rows.append(f"  y_w {y_w:.4f}")

    def held(t):                                  # kg of dry air, whole drum
        a, b = z.q(pN, pO, 273.15 + t)
        return mass * (a * 0.028013 + b * 0.031999)
    per_K = (held(24) - held(26)) / 2
    least = 2 * math.sqrt(2) * 0.1
    rows += [f"  mass of the air taken up, 35 to 15 C:"
             f" {held(15) - held(35):.2f} kg; {per_K:.3f} kg per K at 25 C;"
             f" {least:.3f} kg after {least / per_K:.1f} K",
             f"  air on 1 kg at 25 C: {1000 * held(25) / mass:.0f} g"]
    void = 0.216 * EPS
    n25 = [mass * q + x * void / 8.2057e-5 / 298.15
           for q, x in zip(z.q(pN, pO, 298.15), (pN, pO))]
    for t in (35, 45):                            # tight drum closed at 25 C
        T = 273.15 + t

        def off(x):
            q = z.q(*x, T)
            return [mass * q[i] + x[i] * void / 8.2057e-5 / T - n25[i]
                    for i in (0, 1)]
        x = fsolve(off, [pN, pO])
        rows.append(f"  tight drum closed at 25 C, now {t} C: pressure x"
                    f" {sum(x) / (pN + pO):.2f}")

    # drum that takes in air but loses no gas by diffusion
    def filled(v):
        n, x = v
        q = z.q(x, (Y_N + Y_O) * P - x, 288.15)
        y0 = z.q(pN, pO, 308.15)
        out = []
        for i, (p, p0, y) in enumerate(((x, pN, Y_N),
                                        ((Y_N + Y_O) * P - x, pO, Y_O))):
            out.append(mass * (q[i] - y0[i])
                       + void / 8.2057e-5 * (p / 288.15 - p0 / 308.15)
                       - n * y / (Y_N + Y_O))
        return out
    n2, x2 = fsolve(filled, [30.0, 0.6])
    rows.append(f"  no gas diffuses out: {n2:.0f} mol a night, N2 at the"
                f" zeolite {x2:.2f} atm")
    # nitrogen set free by water
    qN = z.q(Y_N * P, Y_O * P, 298.15)[0]
    V = 1000 * qN * R * 298.15 / (P * 101325)
    rows += [f"N2 on dry LiLSX in air, 25 C, {P} atm: {qN:.3f}"
             f" mol/kg", f"  1000 kg: {V:.1f} m3; 857 kg: {.857 * V:.1f} m3",
             f"  room in which 857 kg take O2 from 20.95 to 19.5 %:"
             f" {.857 * V / math.log(0.2095 / 0.195):.0f} m3"]
    dT = Q_WATER * 45000 / 1172
    rows.append(f"heat of {Q_WATER} mol/kg water, 45 kJ/mol, no loss:"
                f" {dT:.0f} K")
    table("h_water", rows)


def main():
    F0 = lesson_load()
    lesson_fall(F0)
    lesson_dust(F0)
    lesson_water()


if __name__ == "__main__":
    main()
