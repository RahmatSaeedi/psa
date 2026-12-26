"""Chapter 31: every number of the chapter, and the CSV files of its figures.

    python companion/ch31/report31.py

Vessel: 0.60 m adsorber of the running project. Diameter, shell length, cycle time and cycle pressures are read from
companion/design, as are the chosen walls (a test compares them with the results of this file); design pressure,
material and the first proposal of 5 mm are constants vessel31_* and FIRST.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output  # noqa: E402
from ch31 import vessel31 as v  # noqa: E402

PRE = "vessel31_"
c = lambda k: constant(PRE + k)                                              # noqa: E731


D, LEN = 1000 * read("design", "vessel_inner_diameter"), 1000 * read("design", "vessel_shell_length")
CYCLE = read("design", "cycle_time")
PER_YEAR = 8760 * 3600 / CYCLE
YEARS = c("life_years")
N_LIFE = PER_YEAR * YEARS
DP = (read("design", "cycle_pressure_high") - read("design", "cycle_pressure_low")) / 10     # MPa
PD, CA, E = c("design_pressure"), c("corrosion_allowance"), c("joint_efficiency")
RE, RM = c("yield"), c("tensile")
S = c("allowable_stress")
SE = S * E
R, RC = D / 2, D / 2 + CA                                # inside radius, new and corroded
FIRST, CHOSEN, INSERT = 5.0, float(read("design", "vessel_wall")), float(read("design", "vessel_insert_wall"))
HALF_INSERT = read("design", "vessel_insert_size") / 2
BOLTS, CIRCLE = int(read("design", "vessel_anchor_bolts")), .7       # circle of 700 mm: note of vessel_anchor_bolts
K_SHELL, K_CROWN = v.hole_hoop(1, .5, 1), v.hole_hoop(1, 1, 1)
OVAL = c("ovality")
OFFSET = 1.0                                             # mm, two equal edges; as OFFSET of companion/design/vessel.py
CAT_CLOSING = 71.0                                       # closing seam C2, recalled (A-220)
DP_HERAT = read("design", "vessel_pressure_range_herat") / 10     # MPa, upper bound P_F - P_atm


def mean_range(t, dp=DP):
    """Hoop range of the corroded wall on the mean diameter."""
    tc = t - CA
    return v.hoop(dp, D + 2 * CA + tc, tc)


def allowed_range(cat=90.0, gamma=1.35):
    """Stress range for the cycles of the design life, first part of the curve."""
    return cat / gamma * (2e6 / N_LIFE) ** (1 / 3)


def years(ds, cat=90.0):
    return v.life(ds, cat) / PER_YEAR


def table(name, head, rows):
    """Write the CSV of a figure, only when it changed (else the figure would look stale)."""
    text = "\n".join([",".join(head)] + [",".join(f"{x:.6g}" for x in r) for r in rows]) + "\n"
    path = os.path.join(ROOT, "diagrams", "data", name)
    if not os.path.exists(path) or open(path, encoding="utf-8").read() != text:
        open(path, "w", encoding="utf-8", newline="\n").write(text)


def static():
    out = [f"D {D:.0f} mm, shell {LEN:.0f} mm, cycle {CYCLE:.0f} s, {PER_YEAR:.0f} cycles/y,"
           f" {N_LIFE / 1e6:.3f}e6 in {YEARS:.0f} y",
           f"pressure range {DP:.4f} MPa; design {PD} MPa; SE {SE:.2f} MPa",
           f"first look, 5 mm new: hoop {v.hoop(PD, D, 5):.2f}, axial {v.axial(PD, D, 5):.2f} MPa",
           f"force on half a ring per mm {PD * D:.0f} N; on a head {PD * math.pi * D * D / 4 / 1000:.1f} kN"]
    a, b = D / 2, D / 4
    for r in (0, .4 * a, .6 * a, .8 * a, math.sqrt(2 / 3) * a, .9 * a, a):
        s1, s2 = v.head_stress(PD, r, a, b, 5)
        r1, r2 = v.ellipse_radii(r, a, b)
        out.append(f"head r/a {r / a:.4f}: r1 {r1:.1f} r2 {r2:.1f} mm; meridional {s1:.2f} hoop {s2:.2f} MPa"
                   f"; over PR/t {s1 / (PD * a / 5):.3f} {s2 / (PD * a / 5):.3f}")
    beta = (3 * .91) ** .25 / math.sqrt(300 * 5)
    xs = np.linspace(0, 100, 10001)
    ax = max((v.junction(x, 300., 5.)[1], x) for x in xs)
    ho = max((v.junction(x, 300., 5.)[0], x) for x in np.linspace(0, 200, 20001))
    out.append(f"junction R 300 t 5: beta {beta:.4f}/mm, 1/beta {1 / beta:.1f} mm; greatest axial {ax[0]:.3f} PR/t at"
               f" {ax[1]:.1f} mm; greatest hoop {ho[0]:.3f} at {ho[1]:.1f} mm; hoop at 0 {v.junction(0, 300., 5.)[0]:.2f}")
    out.append(f"flat plate at the 60 MPa of the 5 mm shell: {v.flat_plate(PD, R, 60):.1f} mm")
    return out


def thickness():
    x = PD / SE
    out = [f"allowable: 2/3 Re {2 * RE / 3:.1f}, 5/12 Rm {5 * RM / 12:.1f}, Rm/3.5 {RM / 3.5:.1f}; used {S}",
           f"x = P/SE {x:.5f}; new wall R 300: thin {v.t_thin(PD, R, SE):.4f} Lame {v.t_lame(PD, R, SE):.4f}"
           f" code {v.t_shell(PD, R, SE):.4f}; mean diameter {PD * R / (SE - PD / 2):.4f}",
           f"corroded R {RC:.0f}: shell {v.t_shell(PD, RC, SE):.4f}, head {v.t_head(PD, 2 * RC, SE):.4f},"
           f" shell with allowance {v.t_shell(PD, RC, SE) + CA:.3f}",
           f"axial (E on a girth seam): {v.t_shell(PD, RC, 2 * SE + PD * .0):.3f} mm about"]
    for t in (FIRST, 6., CHOSEN, INSERT):
        out.append(f"nominal {t:.0f}: corroded {t - CA:.0f}; MAWP shell {10 * v.mawp_shell(t - CA, RC, SE):.2f} bar, head"
                   f" {10 * v.mawp_head(t - CA, 2 * RC, SE):.2f} bar; new hoop at Pd {v.hoop(PD, D + t, t):.1f}")
    for y in (.01, .1, .2, .3, .385):
        out.append(f"P/SE {y}: thin {y:.4f} Lame {v.t_lame(y, 1, 1):.4f} code {v.t_shell(y, 1, 1):.4f}")
    a, b = .3, .45
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if v.t_shell(m, 1, 1) > v.t_lame(m, 1, 1) else (a, m)
    out.append(f"code = Lame at P/SE {a:.4f}, t/R {v.t_lame(a, 1, 1):.4f}")
    lam = v.lame(PD, RC, RC + 4, RC)[1], v.lame(PD, RC, RC + 4, RC + 4)[1]
    out.append(f"Lame hoop in the 4 mm wall: inside {lam[0]:.2f}, outside {lam[1]:.2f}, thin {PD * RC / 4:.2f}")
    pt = max(1.43 * PD, 1.25 * PD)
    out += [f"test {10 * pt:.1f} bar; stress in new 5 mm {v.hoop(pt, D + 5, 5):.1f}, new 8 mm {v.hoop(pt, D + 8, 8):.1f}"
            f" of Re {RE}"]
    table("ch31-thick.csv", ["x", "thin", "lame", "code"],
          [(y, y, v.t_lame(y, 1, 1), v.t_shell(y, 1, 1)) for y in np.linspace(.001, .6, 120)])
    return out


def openings():
    out = [f"hole: K shell {K_SHELL}, crown {K_CROWN}; share carried within one diameter of the centre"
           f" {v.carried(2, .5):.3f} (shell), {v.carried(2, 1):.3f} (crown); at k = 2 stress {v.hole_hoop(1, .5, 2):.3f}"]
    do, tn, sn = c("port_outer_diameter"), c("port_wall"), c("pipe_allowable_stress")
    for t in (FIRST, CHOSEN, INSERT):
        r = v.reinforcement(PD, R, S, t, do, tn, sn, CA)
        out.append(f"port DN150 in {t:.0f} mm: " + ", ".join(f"{k} {x:.4g}" for k, x in r.items()))
    r = v.reinforcement(PD, R, S, FIRST, do, c("port_wall_thin"), sn, CA)
    out.append("  same, thin pipe wall in 5 mm: " + ", ".join(f"{k} {x:.4g}" for k, x in r.items()))
    out.append(f"  shell limit 1/beta for 4 mm: {math.sqrt(301 * 4) / 1.285:.1f} mm")
    # crown: sphere of radius a^2/b = D, handed over as the cylinder that has the same t_r
    t_r = v.t_sphere(PD, 2 * RC, S)
    r = v.reinforcement(PD, t_r * (S - .6 * PD) / PD - CA, S, CHOSEN, read("design", "vessel_nozzle_outer_diameter"),
                        read("design", "vessel_nozzle_wall"), sn, CA)
    out.append("crown nozzle DN100 in 8 mm: " + ", ".join(f"{k} {x:.4g}" for k, x in r.items()))
    ks = np.linspace(1, 5, 161)
    table("ch31-hole.csv", ["k", "shell", "crown", "single"],
          [(k, v.hole_hoop(1, .5, k), v.hole_hoop(1, 1, k), v.hole_hoop(1, 0, k)) for k in ks])
    return out


def fatigue():
    cd = 90 / 1.35
    knee, cut = cd * .4 ** (1 / 3), cd * .4 ** (1 / 3) * .05 ** .2
    need = allowed_range()
    out = [f"design curve class 90: {cd:.2f} at 2e6, {knee:.2f} at 5e6, {cut:.2f} at 1e8; range for {YEARS:.0f} y"
           f" {need:.2f} MPa"]
    for t in (FIRST, 6., CHOSEN, 10., INSERT):
        s = mean_range(t)
        ov = v.oval_factor(DP, D + 2 * CA + t - CA, t - CA, OVAL)
        out.append(f"wall {t:.0f}: hoop range {s:.2f}; port {K_SHELL * s:.2f} MPa -> {v.life(K_SHELL * s) / 1e6:.3f}e6 ="
                   f" {years(K_SHELL * s):.2f} y; crown {K_CROWN * s:.2f} -> {v.life(K_CROWN * s) / 1e6:.3f}e6 ="
                   f" {years(K_CROWN * s):.2f} y;")
        out.append(f"   seam oval factor {ov:.3f}, {ov * s:.2f} -> {v.life(ov * s) / 1e6:.3g}e6 = {years(ov * s):.4g} y;"
                   f" unfused root, class 36: {years(ov * s, 36):.3g} y; allowed K {need / s:.2f}")
    s5 = mean_range(FIRST) * K_SHELL
    out.append(f"5 mm port: class 71 {years(s5, 71):.2f} y; gamma 1 {v.life(s5, gamma=1) / PER_YEAR:.2f} y;"
               f" pressure range x 0.8 {years(.8 * s5):.2f} y; cycle x 2 {2 * years(s5):.2f} y")
    f8 = K_SHELL * mean_range(CHOSEN) / DP
    hist = [(PER_YEAR, DP), (c("upsets_per_year"), PD), (1, 1.43 * PD)]
    for t in (FIRST, CHOSEN, INSERT):
        f = K_SHELL * mean_range(t) / DP
        parts = [v.damage([h], f) for h in hist]
        out.append(f"Miner per year, port in {t:.0f} mm, {f:.1f} MPa per MPa: " + ", ".join(f"{p:.3e}" for p in parts)
                   + f"; sum {sum(parts):.4f}, life {1 / sum(parts):.2f} y; ranges "
                   + ", ".join(f"{f * h[1]:.1f}" for h in hist)
                   + "; N " + ", ".join(f"{v.life(f * h[1]):.4g}" for h in hist))
    g = [K_CROWN * mean_range(CHOSEN) / DP, f8]
    out.append(f"8 mm crown with the same history {1 / v.damage(hist, g[0]):.2f} y")
    rows = []
    for t in np.linspace(3.5, 14, 211):
        s = mean_range(t)
        rows.append((t, *[min(years(k * s), 1000) for k in (K_SHELL, K_CROWN)]))
    table("ch31-lives.csv", ["t", "port", "crown"], rows)
    for dp in (.50, DP_HERAT):
        s = K_CROWN * mean_range(CHOSEN, dp)
        h = [(PER_YEAR, dp)] + hist[1:]
        out.append(f"8 mm crown at a range of {10 * dp:.2f} bar: {s:.1f} MPa, {years(s):.1f} y;"
                   f" with the rare loads {1 / v.damage(h, s / dp):.1f} y")
    # the welds marked in the two figures: proposal of 5 mm, crown of the final wall, port in the thick plate
    marks = [(t, k * mean_range(t)) for t, k in ((FIRST, K_SHELL), (CHOSEN, K_CROWN), (INSERT, K_SHELL))]
    table("ch31-marks.csv", ["final", "t", "range", "n", "years"],
          [(int(i > 0), t, s, v.life(s), years(s)) for i, (t, s) in enumerate(marks)])
    n = np.logspace(4, 9, 101)
    curve = lambda x, k: (k * (2e6 / x) ** (1 / 3) if x <= 5e6 else k * .4 ** (1 / 3) *          # noqa: E731
                          (5e6 / min(x, 1e8)) ** .2)
    table("ch31-sn.csv", ["n", "test", "design"], [(x, curve(x, 90), curve(x, cd)) for x in n])
    return out, need


def build():
    """Lesson i: what the shape of the welds costs. 8 mm wall, all rare loads of the table of damage."""
    s, tc = mean_range(CHOSEN), CHOSEN - CA
    dm = D + 2 * CA + tc
    hist = [(PER_YEAR, DP), (c("upsets_per_year"), PD), (1, 1.43 * PD)]
    # lives with all loads
    span = lambda k, cat=90.0: 1 / v.damage(hist, k * s / DP, cat=cat)                                # noqa: E731
    out = [f"chi {DP * .91 / 2 / 210000 * (dm / tc) ** 3:.3f}, mean diameter {dm:.0f}, seam in the 8 mm wall:"]
    for name, o, e, w in (("round", 0, 0, 0), ("oval 3", OVAL, 0, 0), ("+ offset 1", OVAL, OFFSET, 0),
                          ("+ peak 0.2", OVAL, OFFSET, .2), ("+ peak 0.8", OVAL, OFFSET, .8),
                          ("exercise 9", OVAL, .5, .4), ("+ peak 0.82", OVAL, OFFSET, .825)):
        k = v.seam_factor(DP, dm, tc, o, e, w)
        out.append(f"   {name}: K {k:.3f}, range {k * s:.1f} MPa, N {v.life(k * s):.3g}, life {span(k):.1f} y")
    k0 = v.seam_factor(DP, dm, tc, OVAL, OFFSET, 0)
    out.append(f"   peak for K = 2: {(2 - k0) * tc / 6:.2f} mm; for ten years (K {allowed_range() / s:.2f}):"
               f" {(allowed_range() / s - k0) * tc / 6:.2f} mm")
    radius = c("port_outer_diameter") / 2 - (c("port_wall") - CA)
    hole = v.hole_hoop(1, .5, HALF_INSERT / radius)
    edge = v.offset_factor(2, tc, INSERT - CA)
    out.append(f"edge of the 12 mm plate: hole at {HALF_INSERT / radius:.3f} radii {hole:.3f}, step {edge:.3f}, K {hole * edge:.3f},"
               f" range {hole * edge * s:.1f}, life {span(hole * edge):.1f} y")
    jun = max(v.junction(x / 2, RC, tc)[1] for x in range(300))
    g = jun + .5 * (v.offset_factor(OFFSET, tc) - 1)
    out.append(f"girth seam: junction {jun:.3f}, with offset 1 mm {g:.3f}, range {g * s:.1f} MPa; class 90 {span(g):.0f} y,"
               f" 71 {span(g, CAT_CLOSING):.0f} y, 36 {span(g, 36):.1f} y")
    rho = 7850e-9
    m = [math.pi * (D + t) * LEN * t * rho + 2 * v.head_area(D + t) * t * rho for t in (FIRST, CHOSEN)]
    dmean = D + CHOSEN
    out.append(f"steel of shell and heads: 5 mm {m[0]:.1f}, 8 mm {m[1]:.1f}, difference {m[1] - m[0]:.1f} kg; by hand"
               f" {rho * 3 * (math.pi * dmean * LEN + 2 * v.head_area(dmean)):.1f}; head area {v.head_area(1):.4f} D^2"
               f" = {v.head_area(1) * 4 / math.pi:.3f} circles; m2 {math.pi * dmean * LEN / 1e6:.3f}"
               f" {2 * v.head_area(dmean) / 1e6:.3f}")
    return out


def loads():
    tc = CHOSEN - CA
    dm, rho, g = D + 2 * CA + tc, 7850., constant("standard_gravity")
    shell = math.pi * (D + CHOSEN) * LEN * CHOSEN * 1e-9 * rho
    head = 2 * v.head_area(D + CHOSEN) * CHOSEN * 1e-9 * rho
    water = 1000 * read("design", "vessel_volume")
    m, height = read("design", "vessel_mass_operating"), read("design", "vessel_centre_height") / 1000
    M = m * c("quake_acceleration") * g * height
    s = v.shell_axial(DP, m * g, M * 1000, dm, tc)
    s0 = v.shell_axial(0, m * g, M * 1000, dm, tc)
    out = [f"mass: shell {shell:.1f}, heads {head:.1f}, whole vessel in work {m:.1f} kg; water {water:.0f}",
           f"W {m * g:.0f} N; M {M:.0f} N m; W/(pi D t) {m * g / math.pi / dm / tc:.3f}, bending"
           f" {4000 * M / math.pi / dm ** 2 / tc:.3f}, pressure {v.axial(DP, dm, tc):.2f} MPa",
           f"axial with pressure {s[0]:.2f}, {s[1]:.2f}; empty of pressure {s0[0]:.2f}, {s0[1]:.2f} MPa"]
    for a in (c("quake_acceleration"), c("ss_herat")):
        Ma = m * a * g * height
        out.append(f"quake {a} g: M {Ma:.0f} N m, bending {4000 * Ma / math.pi / dm ** 2 / tc:.2f} MPa, 4 M/D {4000 * Ma / dm:.0f}"
                   f" N, pull of one of 8 bolts {v.anchor_pull(Ma, m * g, BOLTS, CIRCLE):.0f} N")
    for city in ("herat", "kabul"):
        ss, fa = c("ss_" + city), c("soil_" + city)
        for name, rp in (("deep", 2.5), ("short", 1.25)):
            a = v.quake_ratio(ss, fa, rp)
            Ma = m * a * g * height
            lam = .9 - .2 * 2 / 3 * fa * ss
            out.append(f"design force {city}, {name} anchor: SDS {2 / 3 * fa * ss:.3f}, a/g {a:.3f}, M {Ma:.0f} N m,"
                       f" pull {v.anchor_pull(Ma, m * g, BOLTS, CIRCLE):.0f} N (with {lam:.3f} W"
                       f" {v.anchor_pull(Ma, lam * m * g, BOLTS, CIRCLE):.0f} N), bending"
                       f" {4000 * Ma / math.pi / dm ** 2 / tc:.2f} MPa")
    flow = read("design", "compressor_delivery_cold")
    mdot = flow * 101325 / 8.314462618 / 273.15 * constant("molar_mass_dry_air") / 3600
    P1 = 1.1 * PD * 1e6 + c("site_pressure")
    A = v.relief_area(mdot, P1, c("relief_temperature"), c("relief_coefficient"))
    out += [f"relief: {flow:.0f} Nm3/h = {mdot:.4f} kg/s at {P1 / 1e5:.2f} bar abs, area {A * 1e6:.1f} mm2,"
            f" bore {1000 * math.sqrt(4 * A / math.pi):.1f} mm; flux factor {mdot / A / c('relief_coefficient'):.1f} kg/(m2 s)"]
    plate = read("design", "compressor_suction_flow")
    p_in = read("design", "site_herat_pressure_standard") - 100 * read("design", "compressor_intake_drop")
    t_in = 273.15 + read("design", "site_herat_temperature_cold")
    hot, t_hot = plate / read("design", "site_herat_free_air_hot"), 273.15 + read("design", "bed_air_temperature_hot")
    A_hot = v.relief_area(mdot * hot / flow, P1, t_hot, c("relief_coefficient"))
    out += [f"cold day by hand: {plate:.0f} m3/h at {p_in:.2f} kPa and {t_in:.2f} K ="
            f" {plate * p_in / 101.325 * 273.15 / t_in:.1f} Nm3/h; hot day {hot:.0f} Nm3/h of dry air at {t_hot:.1f} K:"
            f" {A_hot * 1e6:.1f} mm2"]
    for s in (K_SHELL * mean_range(FIRST) + 0, K_CROWN * mean_range(CHOSEN)):
        a = (constant_kc() / s) ** 2 / math.pi
        out.append(f"critical crack at {s:.1f} MPa: {1000 * a:.0f} mm")
    return out


def constant_kc():
    return c("toughness")


def second_vessel():
    """Worked examples and exercises: other vessels."""
    ex = []
    # example 1: air receiver 800 mm, 11 bar, S 138, E 0.85, CA 1
    t = v.t_shell(1.1, 401, SE)
    ex.append(f"receiver D 800, 1.1 MPa: shell {t:.3f}, head {v.t_head(1.1, 802, SE):.3f}, +1 {t + 1:.2f}; MAWP of 6 mm"
              f" {10 * v.mawp_shell(5, 401, SE):.2f} shell, {10 * v.mawp_head(5, 802, SE):.2f} head bar")
    # example 2: opening in it
    r = v.reinforcement(1.1, 400, S, 6, 114.3, 6.02, 118, 1)
    ex.append("receiver, 114.3 x 6.02 pipe: " + ", ".join(f"{k} {x:.4g}" for k, x in r.items()))
    r = v.reinforcement(1.1, 400, S, 6, 219.1, 8.18, 118, 1)
    ex.append("receiver, 219.1 x 8.18 pipe: " + ", ".join(f"{k} {x:.4g}" for k, x in r.items()))
    # example 3: fatigue of the receiver, 0.15 MPa range every 5 min
    s = v.hoop(.15, 807, 5)
    n = 8760 * 12
    ex.append(f"receiver 0.15 MPa every 5 min: hoop {s:.2f}, port {2.5 * s:.2f}, N {v.life(2.5 * s):.4g}, n {n}/y;"
              f" full range 0.9 MPa {2.5 * v.hoop(.9, 807, 5):.1f} MPa, N {v.life(2.5 * v.hoop(.9, 807, 5)):.4g}, 50/y"
              f" damage {50 / v.life(2.5 * v.hoop(.9, 807, 5)):.3e}; {n / v.life(2.5 * s):.3e}; life"
              f" {1 / (n / v.life(2.5 * s) + 50 / v.life(2.5 * v.hoop(.9, 807, 5))):.1f} y")
    left = 300 + CHOSEN - 5.2
    ex.append(f"8 mm wall measured at 5.2: MAWP {10 * v.mawp_shell(5.2, left, SE):.2f} bar; hoop range"
              f" {v.hoop(DP, 2 * left + 5.2, 5.2):.2f}, crown {years(2 * v.hoop(DP, 2 * left + 5.2, 5.2)):.1f} y")
    want = 90 / 1.35 * .4 ** (1 / 3) * (5e6 / (2 * N_LIFE)) ** .2
    tc = (D + 2 * CA) / (2 * want / (K_SHELL * DP) - 1)
    ex.append(f"side port without insert, 20 y: range {want:.2f} MPa, corroded {tc:.2f} mm")
    ex.append(f"one-sided test of the exponent: (1.25)^3 {1.25 ** 3:.3f}; cycles per day {86400 / CYCLE:.0f}")
    for a in (1.0, 1.5, 2.0, 3.0):
        k = (2 - a * a)
        ex.append(f"head a/b {a}: crown {a / 2:.3f}, rim hoop {k / 2:.3f}, rim meridional 0.5 (over PR/t... x1)")
    ex.append(f"sphere 900 mm, 2 MPa: code {v.t_sphere(2, 450, SE):.3f}, cylinder {v.t_shell(2, 450, SE):.3f}")
    ex.append(f"thick: P/SE 0.3, R 50: thin {15:.2f}, Lame {v.t_lame(.3, 50, 1):.2f}, code {v.t_shell(.3, 50, 1):.2f};"
              f" Lame outside/inside {v.lame(.3, 50, 50 + v.t_lame(.3, 50, 1), 50 + v.t_lame(.3, 50, 1))[1]:.3f}")
    ex.append(f"VPSA: range 0.5 to 1.5 bar abs, 40 s, 1200 mm, 8 mm, port: {2.5 * v.hoop(.1, 1209, 7):.2f} MPa,"
              f" N {v.life(2.5 * v.hoop(.1, 1209, 7)):.4g}")
    ex.append(f"port at 0.25 more: K 3.5 on 8 mm {years(3.5 * mean_range(8)):.2f} y, on insert"
              f" {years(3.5 * mean_range(12)):.1f} y")
    ex.append(f"cycle 60 s instead: 8 mm crown {v.life(2 * mean_range(8)) / (8760 * 60):.1f} y")
    ex.append(f"full feed 7.5 bar gauge range 0.75 MPa on 8 mm crown: {2 * mean_range(8, .75):.1f} MPa,"
              f" {years(2 * mean_range(8, .75)):.2f} y")
    return ex


def main():
    out = ["[static]"] + static() + ["[thickness]"] + thickness() + ["[openings]"] + openings()
    f, need = fatigue()
    out += ["[fatigue]"] + f + ["[build]"] + build() + ["[loads]"] + loads() + ["[others]"] + second_vessel()
    lines = []
    for s in out:
        while len(s) > 78:
            k = s.rfind(" ", 0, 78)
            lines.append(s[:k])
            s = "    " + s[k + 1:]
        lines.append(s)
    write_output(__file__, "vessel31", lines)
    a, b = D / 2, D / 4
    table("ch31-head.csv", ["r", "meridional", "hoop"],
          [(x, *[s / (PD * a / 5) for s in v.head_stress(PD, x * a, a, b, 5)]) for x in np.linspace(0, 1, 101)])
    table("ch31-junction.csv", ["x", "hoop", "axial"], [(x, *v.junction(x, 300., 5.)) for x in np.linspace(0, 150, 151)])
    rec = lambda val, unit, note: dict(value=round(val, 4), unit=unit, note=note, tag="computed",        # noqa: E731
                                       source="companion/ch31/report31.py", retrieved="2026-12-25")
    publish("ch31", {
        "wall_required_by_pressure": rec(v.t_shell(PD, RC, SE), "mm", "shell, corroded, P R/(S E - 0.6 P)"),
        "wall_chosen": rec(CHOSEN, "mm", "shell and heads, nominal, chosen for fatigue"),
        "side_port_plate": rec(INSERT, "mm", "thicker shell plate around the side port, nominal"),
        "mawp_shell": rec(10 * v.mawp_shell(CHOSEN - CA, RC, SE), "bar", "gauge, corroded shell; the nameplate says 10"),
        "stress_range_hoop": rec(mean_range(CHOSEN), "MPa", "mean hoop stress range of one cycle, corroded wall"),
        "allowed_stress_range": rec(need, "MPa", "class 90, factor 1.35, cycles of the design life")})


if __name__ == "__main__":
    main()
