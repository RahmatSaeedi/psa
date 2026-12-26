"""Appendix D: every number of the weld documents.

    python companion/app_d/weld_docs.py

The vessel is the project vessel: its sizes, weld marks and weld lengths come from
companion/design/vessel.py, the certificate of the plate and the hardness curve from
companion/ch33/welding.py, the fatigue curve from companion/ch31/vessel31.py. When they change, run this program again and correct the
numbers in appendices/D/.
Units: mm, MPa, kJ/mm, mm/min, s, Celsius; pressure in bar gauge.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402
from ch31 import vessel31 as v31  # noqa: E402
from ch33 import welding as w33  # noqa: E402
from design import vessel as d31  # noqa: E402

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")


D, WALL = 1000 * read("design", "vessel_inner_diameter"), read("design", "vessel_wall")
PS = read("design", "vessel_design_pressure")
CA = read("design", "vessel_corrosion_allowance")
E = read("design", "vessel_joint_efficiency")
S = read("design", "vessel_allowable_stress")
YIELD, TENSILE = read("design", "vessel_yield"), read("design", "vessel_tensile")
SEAMS = {w[0]: w[4] for w in d31.welds()}                          # mark: length, mm
WPS01 = ("L1", "C1", "P1")                                         # back side can be reached
CERTIFICATE = {k.capitalize(): x for k, x in w33.STEEL.items()}    # invented, chapter 33
MOST = dict(C=.25, Mn=1.20)                                        # ssab516, plate order
RHO = 7850.0                                                       # kg/m3
ETA = 0.8                                                          # manual metal arc
# OK 48.00 data sheet: diameter -> (A min, A max, V, efficiency, kg/h at 90 % of A max)
ELECTRODE = {2.5: (70, 110, 24, .67, .96), 3.2: (90, 140, 23, .70, 1.24)}
# pass: electrode, current, speed mm/min
PASSES = [("1", 2.5, 90, 150), ("2", 3.2, 120, 150), ("3", 3.2, 120, 150), ("4", 3.2, 120, 140)]
GROOVE = dict(gap=d31.GAP, land=d31.FACE, angle=d31.ANGLE, cap=1.5, gouge_w=6.0, gouge_d=3.0)
T0, T_PASS = 20.0, 110.0           # plate before pass 1; interpass limit of WPS-01, C
F_BUTT = w33.F_BUTT                # 0.9, groove in a butt joint, as in chapter 33
F_COVER = 1.0                      # covering pass, thin plate; used for the interpass limit
T85_MAX = constant("weld_t85_max") # s, chapter 33
PIECE = 3                          # mm, test plate of the workshop (opening scene), one pass
BURN = {350: 68.0, 450: 85.0}      # OK 48.00 data sheet, 3.2 mm: length mm -> burning time s
I_BURN = 126.0                     # A, current of that row, 90 % of 140 A
STRIP = 25                         # mm, width of the tensile strip
FORMER = 4 * WALL                  # mm, bend former, four thicknesses
GAP_W, GAP_H = .02, 2              # mm, opening and height of the example flaw
CLASS_BOTH, CLASS_ONE, CLASS_OPEN = 90, 71, 36   # butt weld from both sides; from one side, root fused; root not fused


# ---- lesson a: stress and thickness
def hoop(p_bar, D, t):
    return p_bar / 10 * D / (2 * t)


def axial(p_bar, D, t):
    return p_bar / 10 * D / (4 * t)


def allowable(re, rm):
    """Smaller of 2/3 of the yield and 1/3.5 of the tensile strength (American form)."""
    return min(2 / 3 * re, rm / 3.5)


def wall(p_bar, D, f, z, factor=0.6):
    """P R/(S E - factor P); 0.5 follows from the mean diameter, 0.6 is the code."""
    p = p_bar / 10
    return p * D / 2 / (f * z - factor * p)


def near_head(p_bar, x, r, t):
    """Bending stress beside a 2:1 head, 3 P/(b t)^2 exp(-b x) sin(b x); chapter 31."""
    b = (3 * (1 - .3 ** 2)) ** .25 / math.sqrt(r * t)
    return 3 * p_bar / 10 / (b * t) ** 2 * math.exp(-b * x) * math.sin(b * x), 1 / b


def seam_life(cls, wider=1.0):
    """(range MPa, allowed cycles, years) of a girth seam of fatigue class `cls`, process cycles only.
    `wider`: pressure range over the one at sea level; the stress range grows by the same factor."""
    stress = wider * d31.fatigue()["girth seams"][1]
    cycles = v31.life(stress, cls)
    return stress, cycles, cycles / d31.cycles_per_year()


def herat():
    """Upper bound of the pressure range in Herat over the range at sea level."""
    return read("design", "vessel_pressure_range_herat") / read("design", "vessel_pressure_range")


# ---- lesson b: groove and bead
def groove_area(t, gap, land, angle):
    return gap * t + (t - land) ** 2 * math.tan(math.radians(angle / 2))


def groove_width(t, gap, land, angle):
    return gap + 2 * (t - land) * math.tan(math.radians(angle / 2))


def cap_area(w, h):
    return 2 / 3 * w * h


def melt_rate(dia, current):
    """kg/h, proportional to the current, through the data-sheet point."""
    _, imax, _, _, rate = ELECTRODE[dia]
    return rate * current / (.9 * imax)


def bead_area(dia, current, speed):
    return melt_rate(dia, current) / 60 / RHO * 1e9 / speed


# [start: heat]
def arc_energy(volt, amp, speed):
    """kJ/mm; speed in mm/min."""
    return 60 * volt * amp / (1000 * speed)


def t85(Q, d, T0=20.0, F2=F_BUTT, F3=F_BUTT):
    """Cooling time 800 -> 500 C (s): the larger of the two results.
    Q: heat input, kJ/mm; d: thickness, mm; T0: plate temperature, C.
    F2 = F3 = 0.9 for a groove in a butt joint."""
    a, b = 1 / (500 - T0), 1 / (800 - T0)
    thick = (6700 - 5 * T0) * Q * (a - b) * F3
    thin = (4300 - 4.3 * T0) * 1e5 * (Q / d) ** 2 * (a**2 - b**2) * F2
    return max(thick, thin)
# [end: heat]


def transition(Q, T0=20.0):
    a = 1 / (500 - T0) - 1 / (800 - T0)
    b = 1 / (500 - T0) ** 2 - 1 / (800 - T0) ** 2
    return math.sqrt((4300 - 4.3 * T0) * 1e5 / (6700 - 5 * T0) * Q * b / a)


def interpass_limit(Q, d, limit=T85_MAX, factor=F_COVER):
    """Plate temperature (C) at which the cooling time reaches the limit; t85 rises with T0."""
    low, high = 0.0, 400.0
    while high - low > 1e-6:
        mid = (low + high) / 2
        low, high = (mid, high) if t85(Q, d, mid, factor, factor) < limit else (low, mid)
    return low


def t85_full(Q, d, T0=20.0, factor=F_BUTT):
    """Same model solved for a plate of finite thickness (mirror sources), chapter 33."""
    return factor * w33.t85_plate(Q, d, T0)


def conductivity(T):                     # W/(m K), 20 to 800 C, Eurocode 3 part 1-2
    return 54 - 0.0333 * T


def heat_capacity(T):                    # J/(kg K), 600 to 735 C, Eurocode 3 part 1-2
    return 666 + 13002 / (738 - T)


def physical_constants(T=650.0):
    """Constants of the two cooling formulas from handbook properties at T."""
    lam = conductivity(T)
    return 1e6 / (2 * math.pi * lam), 1e18 / (4 * math.pi * lam * RHO * heat_capacity(T)) / 1e5


def carbon_equivalent(c):
    x = {k: c.get(k, 0) for k in ("C", "Mn", "Cr", "Mo", "V", "Ni", "Cu")}
    return x["C"] + x["Mn"] / 6 + (x["Cr"] + x["Mo"] + x["V"]) / 5 + (x["Ni"] + x["Cu"]) / 15


# ---- lesson f
def bend_strain(t, former):
    return t / (former + t)


def thickness_range(T, passes):
    """navsea248, table VI, plate below 19 mm: min(T, 3.2) to 2T; one pass: to 1.1 T."""
    return min(T, 3.2), (2.0 if passes > 1 else 1.1) * T


# ---- lesson g
def pool(gamma=1.8, rho=7000.0):
    """Largest w h (mm2) that surface tension holds overhead: 2 gamma/(rho g)."""
    return 2 * gamma / (rho * d31.G0) * 1e6


# ---- lesson h
def skip(t, depth, angle):
    """Surface distance from probe to flaw after one reflection at the far face."""
    return (2 * t - depth) * math.tan(math.radians(angle))


def flaw_path(width, height, tilt):
    """Length of the beam inside a thin flat gap tilted by `tilt` degrees to the beam."""
    s, c = math.sin(math.radians(tilt)), math.cos(math.radians(tilt))
    return min(width / s if s > 0 else math.inf, height / c if c > 0 else math.inf)


def unsharpness(focus, flaw_to_film, source_to_flaw):
    return focus * flaw_to_film / source_to_flaw


# ---- lesson i
def excavation(depth, bottom, wall_angle):
    """(area, opening) of a groove with side walls at wall_angle from the normal."""
    k = math.tan(math.radians(wall_angle))
    return bottom * depth + k * depth ** 2, bottom + 2 * k * depth


def save(name, header, rows):
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{x:.5g}" for x in r] for r in rows])


def heat(p):
    """Heat input (kJ/mm) of one row of PASSES."""
    _, dia, amp, v = p
    return ETA * arc_energy(ELECTRODE[dia][2], amp, v)


def design_volume():
    return 1000 * read("design", "vessel_volume")                  # litre


def main():
    t = WALL
    r, seam = D / 2 + CA, sum(SEAMS[k] for k in WPS01) / 1000
    bend, decay = near_head(PS, d31.FLANGE_EDGE, (D + t) / 2, t)
    volume = design_volume()
    out = [f"hoop {hoop(PS, D, t):.2f} MPa, axial {axial(PS, D, t):.2f} MPa",
           f"with the mean diameter: {hoop(PS, D + t, t):.2f} and {axial(PS, D + t, t):.2f} MPa",
           f"beside the head, x = {d31.FLANGE_EDGE:.0f} mm: decay length {decay:.1f} mm, bending {bend:.1f},",
           f"   outer face {bend + axial(PS, D + t, t):.1f} MPa",
           f"S from strengths: min({2 / 3 * YIELD:.1f}, {TENSILE / 3.5:.1f}); used {S:.0f} MPa"]
    out += [f"E = {z}: wall {wall(PS, 2 * r, S, z):.2f}, +1: {wall(PS, 2 * r, S, z) + CA:.2f} mm;"
            f" with 0.5 P {wall(PS, 2 * r, S, z, .5):.3f}" for z in (1, .85, .7)]
    names = [f"{k} {x:.0f}" for k, x in SEAMS.items()]
    out += ["lengths, mm: " + ", ".join(names[:6]), "   " + ", ".join(names[6:]),
            f"WPS-01, {' + '.join(WPS01)}: {seam:.3f} m",
            f"line load: L1 {hoop(PS, D, t) * t:.0f} N/mm, C1 {axial(PS, D, t) * t:.0f} N/mm",
            f"whole seam: L1 {hoop(PS, D, t) * t * SEAMS['L1'] / 1000:.0f} kN,"
            f" C1 {axial(PS, D, t) * t * SEAMS['C1'] / 1000:.0f} kN",
            f"P V = {PS:.0f} x {volume:.0f} = {PS * volume:.0f} bar litre",
            f"example D 800, t 6, 8 bar: hoop {hoop(8, 800, 6):.2f}, axial {axial(8, 800, 6):.2f} MPa"]
    out.append(f"{d31.cycles_per_year():.0f} cycles a year; girth seams: range {seam_life(90)[0]:.1f} MPa")
    for cls, name in ((CLASS_BOTH, "C1, both sides"), (CLASS_ONE, "C2, root fused"), (CLASS_OPEN, "C2, root not fused")):
        _, cycles, years = seam_life(cls)
        out.append(f"  class {cls}, {name}: design class {cls / 1.35:.1f} MPa, {cycles / 1e6:.2f} million, {years:.1f} years")
    out.append(f"  design, with the rare loads: C2 {read('design', 'vessel_life_closing'):.0f} years;"
               f" class ratio ^5: {(CLASS_ONE / CLASS_BOTH) ** 5:.3f}")
    out.append(f"  Herat, pressure range x {herat():.3f}: C2 {seam_life(CLASS_ONE, herat())[2]:.1f} years,"
               f" root not fused {seam_life(CLASS_OPEN, herat())[2]:.1f}")
    write_output(__file__, "a_map", out)

    g = GROOVE
    a = groove_area(t, g["gap"], g["land"], g["angle"])
    w = groove_width(t, g["gap"], g["land"], g["angle"])
    face, back = a + cap_area(w, g["cap"]), cap_area(g["gouge_w"], g["gouge_d"]) + cap_area(g["gouge_w"], g["cap"])
    out = [f"groove {a:.1f} mm2, width {w:.2f} mm, cap {cap_area(w, g['cap']):.1f}, face {face:.1f} mm2",
           f"back gouge {back:.1f} mm2"]
    total = minutes = rods = 0.0
    for n, dia, amp, sp in PASSES:
        b = bead_area(dia, amp, sp)
        E = arc_energy(ELECTRODE[dia][2], amp, sp)
        total += b
        minutes += 1000 / sp
        rods += b * RHO * 1e-6 / ELECTRODE[dia][3]
        out.append(f"pass {n}: d {dia} mm, {amp} A, {ELECTRODE[dia][2]} V, {sp} mm/min: {melt_rate(dia, amp):.3f} kg/h,"
                   f" bead {b:.1f} mm2,")
        out.append(f"   E {E:.3f}, Q {ETA * E:.3f} kJ/mm, t85 {t85(ETA * E, t):.1f} s at 20 C,"
                   f" {t85(ETA * E, t, T_PASS):.1f} s at {T_PASS:.0f} C")
    front = sum(bead_area(d, i, s) for _, d, i, s in PASSES[:3])
    out += [f"three front beads {front:.1f} mm2; all four {total:.1f} mm2",
            f"mean front bead {front / 3:.1f} mm2; passes {face / (front / 3):.2f}",
            f"deposited {total * RHO * 1e-6:.3f} kg/m, electrodes {rods:.3f} kg/m, arc time {minutes:.1f} min/m",
            f"for {seam:.2f} m: {total * RHO * 1e-6 * seam:.1f} kg, {rods * seam:.1f} kg of electrodes,"
            f" {minutes * seam / 60:.1f} h of arc"]
    for ang in (50, 60, 70):
        thin, thick = (groove_area(x, g["gap"], g["land"], ang) for x in (t, 2 * t))
        out.append(f"angle {ang}: groove {thin:.1f} mm2;  t {2 * t:.0f}: {thick:.1f} mm2")
    write_output(__file__, "b_groove", out)

    Q = heat(PASSES[0])
    k3, k2 = physical_constants()
    out = [f"root pass Q = {Q:.4f} kJ/mm"]
    for d in (PIECE, t, 2 * t):
        out.append(f"d {d:.0f} mm: t85 {t85(Q, d):.1f} s")
    out += [f"ratio {PIECE} to {t:.0f} mm {t85(Q, PIECE) / t85(Q, t):.2f}; ({t:.0f}/{PIECE})^2 = {(t / PIECE) ** 2:.2f}",
            f"transition thickness {transition(Q):.1f} mm (Q {Q:.3f}); {transition(heat(PASSES[1])):.1f} mm"
            f" (Q {heat(PASSES[1]):.3f})",
            f"thick-plate result for Q: {F_BUTT * 6600 * Q * (1 / 480 - 1 / 780):.1f} s",
            *[f"hardness, steel of chapter 33, {x:.0f} mm: {w33.hardness(t85(Q, x))[0]:.0f} HV" for x in (PIECE, t)],
            *[f"finite plate, {x:.0f} mm: t85 {t85_full(Q, x):.1f} s, {w33.hardness(t85_full(Q, x))[0]:.0f} HV" for x in (PIECE, t)],
            "largest error of the rule: finite plate {:.2f} of it, at {:.1f} mm".format(
                *min((t85_full(Q, x / 10) / t85(Q, x / 10), x / 10) for x in range(30, 201))),
            f"T0 200: {t:.0f} mm {t85(Q, t, 200):.1f} s, ratio {t85(Q, t, 200) / t85(Q, t):.2f}",
            f"T0 100: {t:.0f} mm {t85(Q, t, 100):.1f} s, ratio {t85(Q, t, 100) / t85(Q, t):.2f}",
            f"at 650 C: lambda {conductivity(650):.1f}, c {heat_capacity(650):.0f};"
            f" constants {k3:.0f} (fit 6700), {k2:.0f} (fit 4300)",
            f"example 12 mm, 140 A, 23 V, 130 mm/min: Q {ETA * arc_energy(23, 140, 130):.3f},"
            f" t85 {t85(ETA * arc_energy(23, 140, 130), 12):.1f}, dt {transition(ETA * arc_energy(23, 140, 130)):.1f}",
            f"  at 100 C: t85 {t85(ETA * arc_energy(23, 140, 130), 12, 100):.1f},"
            f" dt {transition(ETA * arc_energy(23, 140, 130), 100):.1f}",
            "  finite plate: {:.1f} s at 20 C, {:.1f} s at 100 C".format(
                *[t85_full(ETA * arc_energy(23, 140, 130), 12, x) for x in (20, 100)]),
            f"exercise 20 mm, Q 1.0: t85 {t85(1.0, 20):.1f}, dt {transition(1.0):.1f}"]
    write_output(__file__, "c_cooling", out)
    save("app-d-transition.csv", ["d", "q069", "q088"],
         [(d / 4, t85(Q, d / 4), t85(heat(PASSES[1]), d / 4)) for d in range(12, 101)])

    # temperature on the weld line of a thin plate, constants of the fitted formula
    k = F_BUTT * 4300 * 1e5 * (1 - T0 / 1000)

    def temp(time, d):
        return T0 + math.sqrt(k / time) * Q / d
    for d in (PIECE, round(t)):
        first = k * (Q / d) ** 2 / (1400 - T0) ** 2
        save(f"app-d-curve{d}.csv", ["t", "T"],
             [(s, temp(s, d)) for s in [first * (90 / first) ** (i / 120) for i in range(121)]])
    marks = [[k * (Q / d) ** 2 / (T - T0) ** 2 for T in (800, 500)] for d in (PIECE, round(t))]
    ce, ce2 = carbon_equivalent(MOST), carbon_equivalent(CERTIFICATE)
    write_output(__file__, "d_cracking", [
        *[f"d {d}: 800 C at {m[0]:.1f} s, 500 C at {m[1]:.1f} s, difference {m[1] - m[0]:.1f} s"
          for d, m in zip((PIECE, round(t)), marks)],
        f"CE from the largest C and Mn alone {ce:.3f}; of the example certificate {ce2:.3f}",
        "diffusion time ratio 16 mm to 8 mm: 4"])

    qmax = heat(PASSES[3])
    vmin = lambda amp: ETA * 60 * 23 * amp / (1000 * qmax)                    # noqa: E731
    qmin = heat(PASSES[1]) * .8
    vmax = lambda amp: ETA * 60 * 23 * amp / (1000 * qmin)                    # noqa: E731
    burn = BURN[350]
    write_output(__file__, "e_window", [
        f"Q max {qmax:.3f}, lower working limit {qmin:.3f} kJ/mm",
        *[f"{i} A: speed {vmin(i):.0f} to {vmax(i):.0f} mm/min" for i in (90, 100, 110, 120, 130, 140)],
        f"corner 130 A, 120 mm/min: Q {ETA * arc_energy(23, 130, 120):.3f};"
        f" {ETA * arc_energy(23, 130, 120) / qmax:.2f} of the maximum",
        f"one 3.2 mm electrode: {burn:.0f} s at {I_BURN:.0f} A, at 120 A {burn * I_BURN / 120:.1f} s,"
        f" {burn * I_BURN / 120 / 60 * 150:.0f} mm at 150 mm/min",
        *[f"  shortest bead of one electrode at {i} A: {burn * I_BURN / i / 60 * vmin(i):.1f} mm" for i in (90, 120, 140)],
        f"the same, electrode of 450 mm ({BURN[450]:.0f} s): {BURN[450] * I_BURN / 120 / 60 * vmin(120):.0f} mm",
        f"plate temperature for {T85_MAX:.0f} s at Q {qmax:.3f}: {interpass_limit(qmax, t):.0f} C (cover),"
        f" {interpass_limit(qmax, t, factor=F_BUTT):.0f} C (0.9)",
        f"exercise: Q 0.883, plate at 170 C: {t85(heat(PASSES[1]), t, 170):.1f} s",
        "covering pass: t85 at {:.0f} C {:.1f} s; at 200 C {:.1f} s".format(
            T_PASS, *[t85(qmax, t, x, F_COVER, F_COVER) for x in (T_PASS, 200)])])
    save("app-d-window.csv", ["i", "vmin", "vmax"], [(i, vmin(i), vmax(i)) for i in range(90, 141, 5)])

    write_output(__file__, "f_record", [
        f"bend strain {t:.0f} mm, former {FORMER:.0f}: {100 * bend_strain(t, FORMER):.1f} %;"
        f" former {3 * t:.0f}: {100 * bend_strain(t, 3 * t):.1f} %",
        f"former for 14 % at {t:.0f} mm: {t / .14 - t:.1f} mm",
        f"tensile {STRIP} x {t:.0f} mm: least force {TENSILE * STRIP * t / 1000:.0f} kN; 84.6 kN -> {84.6e3 / STRIP / t:.0f} MPa",
        *["{:.0f} mm, {} pass(es): {:.1f} to {:.1f} mm".format(T, n, *thickness_range(T, n))
          for T, n in ((PIECE, 1), (t, len(PASSES)), (12, 5))],
        f"overhead pool {pool():.0f} mm2",
        f"example 12 x 25: least {TENSILE * .3:.1f} kN; 156 kN -> {156e3 / 300:.0f} MPa; former 48 -> {100 * bend_strain(12, 48):.0f} %"])

    out = [f"tilt {a:2d} deg: path {flaw_path(GAP_W, GAP_H, a):.3f} mm, {100 * flaw_path(GAP_W, GAP_H, a) / t:.2f} % of {t:.0f} mm"
           for a in (0, 2, 5, 7, 10, 30, 90)]
    out += [f"limit tilt for {.02 * t:.2f} mm: {math.degrees(math.asin(GAP_W / (.02 * t))):.1f} deg",
            f"unsharpness 3, 10, 700: {unsharpness(3, 10, 700):.3f} mm; a 300: {unsharpness(3, 10, 300):.3f}",
            f"source distance for 0.1 mm with b 10: {3 * 10 / .1:.0f} mm",
            f"probe 60 deg, flaw 4 mm deep, after one reflection: {skip(t, 4, 90 - GROOVE['angle'] / 2):.1f} mm",
            f"exercise X groove 50 deg: tilt 25: path {flaw_path(.03, 2, 25):.3f} mm"]
    write_output(__file__, "h_nde", out)
    save("app-d-path.csv", ["tilt", "path"], [(a / 2, flaw_path(GAP_W, GAP_H, a / 2)) for a in range(0, 91)])

    out = []
    bead = bead_area(3.2, 120, 150)
    for h in (3, 7):
        area, op = excavation(h, 4, 30)
        out.append(f"depth {h}: area {area:.1f} mm2, opening {op:.1f} mm, beads {area / bead:.2f}")
    out += [f"ratio of areas {excavation(7, 4, 30)[0] / excavation(3, 4, 30)[0]:.2f}, of depths {7 / 3:.2f}",
            f"example 12 mm: depth 5: {excavation(5, 4, 30)[0]:.1f}; depth 9: {excavation(9, 4, 30)[0]:.1f}",
            f"exercise wall 45 deg, depth 3: {excavation(3, 4, 45)[0]:.1f}, opening {excavation(3, 4, 45)[1]:.0f}",
            f"remaining wall 5 mm: hoop {hoop(PS, D, 5):.0f} MPa; 1 mm: {hoop(PS, D, 1):.0f} MPa"]
    write_output(__file__, "i_repair", out)


if __name__ == "__main__":
    main()
