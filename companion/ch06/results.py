"""Prints every number of chapter 6 and writes the plot data.

    python companion/ch06/results.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, write_output  # noqa: E402
from ch06 import gasflow as g  # noqa: E402
from ch09 import equilibrium as eq  # noqa: E402

BAR = 1e5
N, P1 = constant("example_flow_feed"), constant("example_flow_pressure") * BAR
MASS, ROUGH = constant("example_flow_bed_mass"), constant("steel_pipe_roughness")
MARGIN = constant("fluidization_margin")
D0, PIPE, LEN, EQUIV, KSUM = 0.60, 0.050, 20.0, 6 * 30 + 10, 1.5
KV, XT = 40.0, 0.70


def table(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", f"ch06-{name}.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", break_on_hyphens=False)])


def a_laminar():
    mu, rho = g.viscosity(), g.density(1.013e5)
    Q, L, D = 0.5e-3 / 60, 3.0, 0.002
    v = Q / g.area(D)
    dp = g.laminar_drop(Q, L, D, mu)
    lam, vbar, r15, mu15 = 6.6328e-8, 458.94, 1.2250, g.viscosity(288.15)
    save("a_laminar", [
        f"1 mm bore, outlet at 1.013 bar: drop / inlet pressure {16 * dp / (101325 + 16 * dp):.3f}",
        f"air 300 K: viscosity {mu:.4e} Pa s; at 288.15 K {mu15:.4e}; at 320 K {g.viscosity(320):.4e}",
        f"kinetic estimate rho v lambda/3 = {r15 * vbar * lam / 3:.3e} Pa s; ratio {mu15 / (r15 * vbar * lam / 3):.2f}",
        f"sample line 2 mm, 3 m, 0.5 L/min: Q {Q:.4e} m3/s  v {v:.3f} m/s",
        f"  drop {dp:.1f} Pa = {dp / 100:.2f} mbar; 1 mm bore: {16 * dp / 100:.1f} mbar",
        f"  wall shear {dp * D / 4 / L:.4f} Pa; density {rho:.4f}; Re {rho * v * D / mu:.0f}",
    ])
    table("parabola", ["r", "u"], [(x / 20, 2 * (1 - (x / 20) ** 2)) for x in range(-20, 21)])


def b_friction():
    l1 = g.line(N, P1, PIPE, LEN, EQUIV, KSUM, ROUGH)
    rows = [[(re := 10 ** (3.6 + 0.1 * k))] + [g.friction(re, r) for r in (0, 9e-4, 5e-3, 3e-2)]
            for k in range(0, 45)]
    table("moody", ["re", "s", "m", "r", "x"], rows)
    table("moodylam", ["re", "f"], [(re, 64 / re) for re in (600, 800, 1000, 1300, 1600, 2000)])
    save("b_friction", [
        f"feed line: volume flow {N * g.R * g.T / P1:.5f} m3/s, density {g.density(P1):.4f} kg/m3",
        f"  mass flow {N * g.M:.5f} kg/s = {N * g.M * 3600:.1f} kg/h; normal flow {N * 0.0224140 * 3600:.0f} Nm3/h",
        f"  bore {PIPE * 1000:.0f} mm area {g.area(PIPE):.6f} m2 v {l1['v']:.3f} m/s Re {l1['Re']:.0f}",
        f"  relative roughness {ROUGH / PIPE:.2e}; f Colebrook {l1['f']:.5f}; Haaland {g.haaland(l1['Re'], ROUGH / PIPE):.5f}",
        f"  1/sqrt f {1 / math.sqrt(l1['f']):.4f}",
        *[f"  iteration from f=0.02: 1/sqrt f = {x:.4f}, f = {1 / x**2:.5f}" for x in
          [-2 * math.log10(ROUGH / PIPE / 3.7 + 2.51 / math.sqrt(.02) / l1['Re'])]],
        f"  rho v^2/2 {l1['q']:.1f} Pa; straight pipe 20 m {l1['straight']:.0f} Pa",
        f"  if laminar were true: f = {64 / l1['Re']:.2e}, drop {64 / l1['Re'] * LEN / PIPE * l1['q']:.0f} Pa",
        f"  smooth pipe f {g.friction(l1['Re'], 0):.5f}; roughness 0.15 mm f {g.friction(l1['Re'], 1.5e-4 / PIPE):.5f}",
        f"  rough limit f {(-2 * math.log10(ROUGH / PIPE / 3.7)) ** -2:.5f}",
        f"  v at 2 x flow: drop ratio {g.line(2 * N, P1, PIPE, LEN, 0, 0, ROUGH)['dp'] / l1['straight']:.3f}",
    ])
    return l1


def c_line():
    l1 = g.line(N, P1, PIPE, LEN, EQUIV, KSUM, ROUGH)
    f, q = l1["f"], l1["q"]
    parts = [("straight 20 m", f * 400), ("six elbows", f * 180), ("open gate valve", f * 10),
             ("entrance", 0.5), ("exit", 1.0)]
    out = [f"dynamic pressure {q:.1f} Pa"]
    out += [f"  {n:16s} coefficient {c:6.3f}  drop {c * q / 100:6.1f} mbar" for n, c in parts]
    out += [f"  total coefficient {l1['total']:.3f}  drop {l1['dp']:.0f} Pa = {l1['dp'] / BAR:.4f} bar",
            f"  one elbow K {30 * f:.3f}; entrance from contraction 0.6: {(1 / .6 - 1) ** 2:.3f}",
            f"  gate 25 % open: coefficient {900 * f:.2f}, drop {900 * f * q / 100:.0f} mbar"]
    for D in (0.050, 0.065, 0.080):
        x = g.line(N, P1, D, LEN, EQUIV, KSUM, ROUGH)
        out.append(f"  bore {D * 1000:.0f} mm: v {x['v']:.2f} f {x['f']:.5f} drop {x['dp'] / 100:.1f} mbar"
                   f" straight {x['straight'] / 100:.1f}")
    save("c_line", out)
    return l1


def d_gas():
    out, rows = [], []
    for D in (0.050, 0.040, 0.032, 0.025):
        x = g.line(N, P1, D, LEN, EQUIV, KSUM, ROUGH)
        P2 = g.isothermal(N, P1, D, x["total"])
        G = N * g.M / g.area(D)
        quad = P1**2 * (1 - 2 * x["dp"] / P1)
        out.append(f"bore {D * 1000:.0f} mm: v1 {x['v']:.1f} G {G:.1f} f {x['f']:.5f} total {x['total']:.2f}"
                   f" simple {x['dp'] / BAR:.3f} bar")
        if P2:
            simple2 = math.sqrt(quad)
            out.append(f"    isothermal drop {(P1 - P2) / BAR:.3f} bar, P2 {P2 / BAR:.3f}, without log"
                       f" {(P1 - simple2) / BAR:.3f}; error {100 * (1 - x['dp'] / (P1 - P2)):.1f} %;"
                       f" v2 {x['v'] * P1 / P2:.1f}")
        else:
            out.append("    impossible: this flow cannot leave the pipe")
    x = g.line(N, P1, 0.032, LEN, EQUIV, KSUM, ROUGH)
    for k in range(0, 51):
        s = k / 50
        P = g.isothermal(N, P1, 0.032, x["total"] * s) if s else P1
        rows.append((s, P / BAR, (P1 - x["dp"] * s) / BAR, x["v"] * P1 / P))
    table("expand", ["s", "p", "lin", "v"], rows)
    # largest flow through the 25 mm line
    lo, hi = 1.0, 10.0
    for _ in range(60):
        n = (lo + hi) / 2
        t = g.line(n, P1, 0.025, LEN, EQUIV, KSUM, ROUGH)["total"]
        lo, hi = (n, hi) if g.isothermal(n, P1, 0.025, t) else (lo, n)
    out.append(f"largest flow of the 25 mm line at 6 bar: {lo:.2f} mol/s")
    t25 = g.line(N, P1, 0.025, LEN, EQUIV, KSUM, ROUGH)
    need = t25["total"] * (N * g.M / g.area(.025)) ** 2 * g.R * g.T / g.M
    r = 5.0
    for _ in range(60):
        r = math.sqrt(1 + t25["total"] + 2 * math.log(r))
    G = P1 / r / math.sqrt(g.R * g.T / g.M)
    out.append(f"25 mm: P1^2 needed without outlet pressure {need:.3e}, available {P1**2:.2e}; bound"
               f" {N * math.sqrt(P1**2 / need):.2f} mol/s; at the limit P1/P2 {r:.3f} P2 {P1 / r / BAR:.3f} bar"
               f" G {G:.0f} flow {G * g.area(.025) / g.M:.2f} mol/s")
    out.append(f"cooling of the gas in the 32 mm line without heat from the room: {(84.7**2 - 51.7**2) / 2 / 1005:.2f} K")
    save("d_gas", out)


def e_choked():
    a = g.sound_speed()
    rc = g.critical_ratio()
    fl = g.nozzle(P1, 0)
    c = math.sqrt(g.GAM) * (2 / (g.GAM + 1)) ** ((g.GAM + 1) / 2 / (g.GAM - 1))
    save("e_choked", [
        f"speed of sound 300 K {a:.1f} m/s; 288.15 K {g.sound_speed(288.15):.2f} (standard atmosphere 340.29)",
        f"isothermal formula at 288.15 K: {math.sqrt(g.R * 288.15 / g.M):.1f} m/s",
        f"critical ratio {rc:.4f}; choked flow constant {c:.4f}",
        f"outlet must be below {rc * 6:.2f} bar for 6 bar; upstream above {1 / rc:.2f} bar for 1 bar outside",
        f"mass flux at 6 bar 300 K {fl:.1f} kg/m2/s; = {fl / g.M:.0f} mol/m2/s",
        f"throat for 10 mol/s: {N * g.M / fl * 1e6:.1f} mm2, diameter {math.sqrt(N * g.M / fl * 4 / math.pi) * 1000:.2f} mm",
        f"throat temperature {g.T * 2 / (g.GAM + 1):.1f} K, speed {g.sound_speed(g.T * 2 / (g.GAM + 1)):.1f} m/s",
        f"hole 1 mm, coefficient 0.6: {0.6 * fl * g.area(.001) * 1000:.3f} g/s"
        f" = {0.6 * fl / g.M * g.area(.001) * 0.022414 * 3600:.2f} Nm3/h",
        f"  same hole, coefficient 1: {fl / g.M * g.area(.001) * 0.022414 * 3600:.2f} Nm3/h",
        f"flux at P2 = 4 bar / choked: {g.nozzle(P1, 4 * BAR) / fl:.3f}; 5 bar {g.nozzle(P1, 5 * BAR) / fl:.3f}",
        f"5.8 bar {g.nozzle(P1, 5.8 * BAR) / fl:.3f}",
        f"isentropic flux from sqrt(2 rho dP) at 5.8 bar: {math.sqrt(2 * g.density(P1) * .2e5) / g.nozzle(P1, 5.8e5):.3f}",
    ])
    table("choked", ["r", "m"], [(r, g.nozzle(P1, P1 * r) / fl) for r in
          [k / 100 for k in range(0, 98)] + [0.98, 0.985, 0.99, 0.994, 0.997, 0.999, 0.9998, 1.0]])
    table("chokedfree", ["r", "m"], [(k / 100, math.sqrt(2 * g.GAM / (g.GAM - 1) * ((k / 100) ** (2 / g.GAM)
          - (k / 100) ** ((g.GAM + 1) / g.GAM))) / c) for k in range(0, 54)])


def f_valve():
    rho = g.density(P1)
    m = N * g.M * 3600
    out = [f"feed {m:.1f} kg/h; density {rho:.4f}",
           f"Kv sqrt K of a 50 mm bore: {3600 * g.area(.05) * math.sqrt(2e5 / 1000):.2f}; K at Kv 40: "
           f"{(3600 * g.area(.05) * math.sqrt(200) / 40) ** 2:.3f}"]
    for kv in (20, 30, 40, 60):
        lo, hi = 0.0, XT
        full = g.valve_mass_flow(kv, P1, 0, XT) * 3600
        if full < m:
            out.append(f"Kv {kv}: choked at {full:.0f} kg/h")
            continue
        for _ in range(100):
            x = (lo + hi) / 2
            lo, hi = (x, hi) if g.valve_mass_flow(kv, P1, P1 * (1 - x), XT) * 3600 < m else (lo, x)
        out.append(f"Kv {kv}: x {x:.5f} Y {1 - x / 3 / XT:.4f} drop {x * 6:.3f} bar;"
                   f" water-like formula {(m / 31.6228 / kv) ** 2 / rho:.3f} bar; largest flow {full:.0f} kg/h"
                   f" = {full / 3600 / g.M:.1f} mol/s")
    kv = 40
    full = g.valve_mass_flow(kv, P1, 0, XT)
    table("valve", ["x", "gas", "liq"], [(k / 50, g.valve_mass_flow(kv, P1, P1 * (1 - k / 50), XT) / g.M,
          math.sqrt(1000 * rho * k / 50 * 6) * kv / 3600 / g.M if k <= 40 else float("nan")) for k in
          [0, .02, .08, .2, .4, .7] + list(range(1, 51))])
    exact = lambda x: g.nozzle(P1, P1 * (1 - x)) / math.sqrt(2 * rho * x * P1)     # noqa: E731
    out += [f"slope of Y, 1/(3 xT): xT 0.70 {1 / 2.1:.3f}, 0.14 {1 / .42:.2f}; choking ends at 1/(1-xT)"
            f" = {1 / (1 - XT):.2f} bar for 1 bar outside; Kv/Cv {0.2271 / math.sqrt(0.0689):.4f}"]
    out += [f"nozzle Y exact at x = .1, .2, .4: {exact(.1):.4f} {exact(.2):.4f} {exact(.4):.4f};"
            f" 1 - 3x/(4 gamma): {1 - .3 / 5.6:.4f} {1 - .6 / 5.6:.4f} {1 - 1.2 / 5.6:.4f}",
            f"constants: N8/0.865 = {94.8 / .865:.1f}; ours {math.sqrt(1000 * 1e5 * g.M / g.R):.2f} for M in kg/mol,"
            f" {math.sqrt(1000 * 1e5 * 1e-3 / g.R):.2f} for M in g/mol; N6/0.865 = {27.3 / .865:.2f}",
            f"Kv for 10 mol/s from 1 bar receiver side choked etc: Y sqrt(xT) = {2 / 3 * math.sqrt(XT):.4f}",
            f"opened on a bed at 1 bar, 6 bar upstream: x {5 / 6:.3f}, flow {full / g.M:.1f} mol/s"]
    save("f_valve", out)


def g_bed():
    b = g.bed(N, P1, D0, MASS)
    dh = 2 / 3 * g.EPS * g.DP / (1 - g.EPS)
    wall = 4 / D0 / (6 * (1 - g.EPS) / g.DP)
    save("g_bed", [
        f"bulk density {(1 - g.EPS) * g.RHO_P:.1f} kg/m3; area {g.area(D0):.4f} m2; length {b['L']:.3f} m",
        f"u {b['u']:.4f} m/s; inside {b['u'] / g.EPS:.4f}; hydraulic diameter {dh * 1000:.3f} mm",
        f"particle Reynolds {b['Rep']:.0f}; viscous {b['visc']:.0f} inertial {b['inert']:.0f} Pa/m sum {b['grad']:.0f}",
        f"drop {b['dp']:.0f} Pa = {b['dp'] / 100:.1f} mbar; grain surface {6 * (1 - g.EPS) / g.DP:.0f} m2/m3;"
        f" total {6 * MASS / g.RHO_P / g.DP:.0f} m2; wall share {100 * wall:.2f} %",
        f"72 -> 150: factor {150 / 72:.3f}; 1.75 x 4/3 = {1.75 * 4 / 3:.3f}",
        f"half bead: grad {sum(g.ergun(b['u'], g.density(P1), g.viscosity(), g.DP / 2)):.0f} ratio"
        f" {sum(g.ergun(b['u'], g.density(P1), g.viscosity(), g.DP / 2)) / b['grad']:.2f}",
        f"void 0.35: {sum(g.ergun(b['u'], g.density(P1), g.viscosity(), g.DP, .35)) / b['grad']:.3f} times",
        f"at 1 bar same moles: u {b['u'] * 6:.3f} grad {sum(g.ergun(b['u'] * 6, g.density(BAR), g.viscosity())):.0f}",
        f"inertial / viscous = 1.75/150 x {b['Rep']:.0f} = {1.75 / 150 * b['Rep']:.2f}; equal at {150 / 1.75:.0f}",
        f"D / d_p = {D0 / g.DP:.0f}",
    ])
    rows = []
    for k in range(0, 81):
        u = k * 0.005
        a, c = g.ergun(u, g.density(P1), g.viscosity())
        rows.append((u, a / 1000, (a + c) / 1000))
    table("ergun", ["u", "visc", "sum"], rows)
    return b


def h_fluid():
    w = (1 - g.EPS) * (g.RHO_P - g.density(P1)) * g.G0
    umf = g.lift_velocity(P1)
    Q = N * g.R * g.T / P1
    Dmin = math.sqrt(4 * Q / math.pi / umf)
    Dsafe = Dmin / math.sqrt(MARGIN)
    wy, Ar = g.wen_yu(P1)
    a, c = g.ergun(1, g.density(P1), g.viscosity())
    out = [f"weight of grains {w:.0f} Pa/m; coefficients a {a:.0f} b {c:.0f}",
           f"lift velocity at 6 bar {umf:.4f} m/s; Wen-Yu {wy:.4f}; Ar {Ar:.4e}",
           f"void 0.42: {g.lift_velocity(P1, eps=.42):.4f}; void 0.36: {g.lift_velocity(P1, eps=.36):.4f}",
           f"viscous limit: {w / a:.3f}; inertial limit {math.sqrt(w / c):.3f}",
           f"smallest diameter {Dmin:.4f} m; with 70 % {Dsafe:.4f} m",
           f"area ratio (0.6/0.3)^2: 4; drop ratio if inertial 64"]
    rows = []
    for D in (0.30, 0.45, round(Dmin, 3), 0.55, round(Dsafe, 3), 0.60, 0.70, 0.80):
        b = g.bed(N, P1, D, MASS)
        out.append(f"D {D:.3f}: L {b['L']:.2f} u {b['u']:.3f} grad {b['grad'] / 1000:.2f} kPa/m drop"
                   f" {b['dp'] / BAR:.4f} bar  u/umf {b['ratio']:.3f} grad/weight {b['grad'] / w:.3f}")
    for k in range(0, 56):
        D = 0.35 + 0.01 * k
        b = g.bed(N, P1, D, MASS)
        rows.append((D * 100, b["ratio"], b["dp"] / 100))
    table("diameter", ["d", "ratio", "drop"], rows)
    wy2 = math.sqrt(4 * Q / math.pi / wy)
    out.append(f"smallest diameter with Wen-Yu {wy2:.4f}, with 70 % {wy2 / math.sqrt(MARGIN):.4f}")
    x = g.bed(N, 5.69e5, D0, MASS)
    out.append(f"bed fed at 5.69 bar, D 0.60: u {x['u']:.3f} u/umf {x['ratio']:.3f}")
    worse = (-a + math.sqrt(a * a + 4 * c * w / 1.2)) / (2 * c)
    d2 = math.sqrt(4 * Q / math.pi / worse)
    out.append(f"gradient 20 % above Ergun: lift {worse:.4f}, smallest D {d2:.4f}, with 70 % {d2 / math.sqrt(MARGIN):.4f}")
    out.append(f"void 0.36: u/umf at D 0.60 = {N * g.R * g.T / P1 / g.area(D0) / g.lift_velocity(P1, eps=.36):.3f}")
    aa, cc = g.ergun(1, g.density(5.69e5), g.viscosity(), eps=.36)
    ww = .64 * (g.RHO_P - g.density(5.69e5)) * g.G0
    for k in (1, 1.2):
        um = (-aa + math.sqrt(aa * aa + 4 * cc * ww / k)) / (2 * cc)
        out.append(f"void 0.36 and 5.69 bar, gradient x {k}: u/umf at D 0.60 = {x['u'] / um:.3f}")
    out.append(f"Ergun in Re and Ar: {1.75 / g.EPS**3:.2f} Re2 + {150 * (1 - g.EPS) / g.EPS**3:.0f} Re;"
               f" 1650/49 = {1650 / 49:.2f}, 1/24.5 = {1 / 24.5:.4f}")
    for dp in (0.8e-3, 1.0e-3, 2.0e-3, 2.5e-3):
        out.append(f"bead {dp * 1000:.1f} mm: lift velocity {g.lift_velocity(P1, dp=dp):.4f}")
    save("h_fluid", out)
    return umf, Dmin, Dsafe


def i_open():
    A = g.area(D0)
    vol = MASS / ((1 - g.EPS) * g.RHO_P)

    def nmax(P):
        return MARGIN * g.lift_velocity(P) * A * P / (g.R * g.T)

    def held(P):                                  # mol in the bed: void gas + adsorbed
        atm = P / 101325
        qn, qo = eq.loadings(eq.YN * atm, eq.YO * atm, eq.T0)
        return g.EPS * vol * P / (g.R * g.T), MASS * (qn + qo)
    n1 = nmax(BAR)
    full = g.valve_mass_flow(KV, P1, 0, XT) / g.M
    kv = n1 / full * KV
    steps = 500
    t_gas = t_all = 0.0
    for k in range(steps):
        p, q = BAR + 5e5 * k / steps, BAR + 5e5 * (k + 1) / steps
        d = [y - x for x, y in zip(held(p), held(q))]
        t_gas += d[0] / nmax((p + q) / 2)
        t_all += sum(d) / nmax((p + q) / 2)
    dg, da = (y - x for x, y in zip(held(BAR), held(P1)))
    out = [f"lift velocity at 1 bar {g.lift_velocity(BAR):.4f}, at 6 bar {g.lift_velocity(P1):.4f} m/s",
           f"safe flow (70 %) at 1 bar {n1:.3f} mol/s, at 6 bar {nmax(P1):.3f} mol/s; ratio {nmax(P1) / n1:.2f}",
           f"valve Kv 40 gives {full:.2f} mol/s, {full / n1:.1f} times the safe flow; safe Kv {kv:.2f}",
           f"pure inertial ratio sqrt 6 = {math.sqrt(6):.2f}; viscous ratio 6",
           f"gas to fill: void {dg:.1f} mol, adsorbed {da:.1f} mol (chapter 9 constants, 23 C)",
           f"time at constant safe flow of 1 bar: void {dg / n1:.1f} s, all {(dg + da) / n1:.1f} s",
           f"time when the flow follows the safe limit: void {t_gas:.1f} s, all {t_all:.1f} s",
           f"bed volume {vol:.4f} m3; grad at safe flow 1 bar {sum(g.ergun(MARGIN * g.lift_velocity(BAR), g.density(BAR), g.viscosity())):.0f} Pa/m"]
    total = g.line(N, P1, PIPE, LEN, EQUIV, KSUM, ROUGH)["total"]
    ns, px = g.line_and_valve(P1, PIPE, total, KV, XT)
    b_here = g.bed(N, P1, D0, MASS)
    B = (eq.loadings(eq.YN, eq.YO, eq.T0)[0] + eq.loadings(eq.YN, eq.YO, eq.T0)[1])
    B = B / (eq.QMAX - B) / 1.01325
    out += [f"line and open valve in series: {ns:.2f} mol/s, {px / BAR:.3f} bar before the valve,"
            f" {ns / n1:.1f} times the safe flow",
            f"loading: B {B:.4f} 1/bar; q(1 bar) {held(BAR)[1] / MASS:.3f}, q(6 bar) {held(P1)[1] / MASS:.3f} mol/kg",
            f"bounds of the filling time: {(dg + da) / nmax(P1):.1f} to {(dg + da) / n1:.1f} s; open valve {(dg + da) / full:.1f} s",
            f"stress on the bottom beads, downward feed: {b_here['L'] * (b_here['grad'] + .61 * (g.RHO_P - g.density(P1)) * g.G0):.0f} Pa",
            f"safe flow at 0.816 bar (Kabul) {nmax(.805 * 101325):.2f}, at 1.013 bar {nmax(101325):.2f} mol/s;"
            f" pressure ratio at 1790 m {(1 - .0065 * 1790 / 288.15) ** (g.G0 * g.M / g.R / .0065):.4f}"]
    save("i_open", out)
    table("safe", ["p", "n"], [(1 + k / 10, nmax(BAR * (1 + k / 10))) for k in range(0, 61)])
    table("lift", ["p", "u"], [(1 + k / 10, g.lift_velocity(BAR * (1 + k / 10))) for k in range(0, 61)])


def m_examples():
    out = []
    # example 1: oxygen line 25 mm, 40 m, 5 bar abs, 293 K, 1 mol/s
    m, T2 = 0.0319988, 293.15
    mu_o2 = 2.0e-5
    rho = g.density(5e5, T2, m)
    v = 1.0 * m / rho / g.area(.025)
    Re = rho * v * .025 / mu_o2
    f = g.friction(Re, 1.5e-6 / .025)
    K = 8 * 30 * f
    dp = (f * 1600 + K) * rho * v * v / 2
    out += [f"O2 line: rho {rho:.3f} v {v:.3f} Re {Re:.0f} rel {1.5e-6 / .025:.1e} f {f:.5f} q {rho * v * v / 2:.2f}",
            f"  sum {f * 1600 + K:.2f} drop {dp:.0f} Pa = {dp / BAR:.4f} bar = {dp / 5e5 * 100:.2f} % of 5 bar",
            f"  Haaland {g.haaland(Re, 6e-5):.5f}; 32 mm: {o2(.032, rho, mu_o2):.0f} Pa,"
            f" v {v * (25 / 32) ** 2:.2f}, f {g.friction(Re * 25 / 32, 1.5e-6 / .032):.4f}"]
    # example 2: blowdown of a bed through a valve; volume with total gas space
    V, Kv = 0.200, 12.0
    k = g.valve_mass_flow(Kv, P1, 0, XT) / g.M / P1 * g.R * g.T / V
    t = math.log(6 / (1 / (1 - XT))) / k
    out += [f"empty vessel 0.2 m3, Kv 12: start {g.valve_mass_flow(Kv, P1, 0, XT) / g.M:.2f} mol/s, tau {1 / k:.3f} s",
            f"  choked until {1 / (1 - XT):.3f} bar; time {t:.3f} s; with total 1 bar out"]
    P, tt, dt = P1, 0.0, 1e-4
    while P > 1.05e5:
        P -= dt * g.valve_mass_flow(Kv, P, 1e5, XT) / g.M * g.R * g.T / V
        tt += dt
        if abs(P - 1e5 / (1 - XT)) < 60:
            t1 = tt
    out += [f"  numerical: end of choking {t1:.3f} s; 1.05 bar at {tt:.3f} s"]
    # example 3: Kabul: receiver at the same gauge pressure
    PK = 5e5 + 0.805 * 1.01325e5
    P0 = 6.01325e5
    for name, P in (("sea", P0), ("Kabul", PK)):
        Q = N * g.R * g.T / P
        um = g.lift_velocity(P)
        D = math.sqrt(4 * Q / math.pi / um / MARGIN)
        out += [f"{name}: P {P / BAR:.3f} u_mf {um:.4f} smallest D with 70 % {D:.4f}; line drop"
                f" {g.line(N, P, PIPE, LEN, EQUIV, KSUM, ROUGH)['dp'] / 100:.1f} mbar"]
    save("m_examples", out)


def o2(D, rho, mu):
    v = 0.0319988 / rho / g.area(D)
    f = g.friction(rho * v * D / mu, 1.5e-6 / D)
    return (f * (40 / D + 240)) * rho * v * v / 2


def x_exercises():
    mu = g.viscosity()
    out = [f"1 bar feed pipe 50 mm: {g.line(N, BAR * 1.01325, PIPE, LEN, EQUIV, KSUM, ROUGH)['v']:.1f} m/s",
           f"laminar limit Re 2000 in 50 mm at 6 bar: v {2000 * mu / g.density(P1) / .05:.4f} m/s,"
           f" n {2000 * mu / g.density(P1) / .05 * g.area(.05) * P1 / g.R / g.T:.4f} mol/s"]
    out += [f"sudden expansion 25 -> 50 mm: K on inlet velocity {(1 - .25) ** 2:.4f}"]
    for P in (3 * BAR,):
        b = g.bed(N, P, D0, MASS)
        out += [f"bed at 3 bar: u {b['u']:.4f} grad {b['visc']:.0f} + {b['inert']:.0f} = {b['grad']:.0f}, drop {b['dp']:.0f}"
                f" Pa, u/umf {b['ratio']:.3f}, umf {g.lift_velocity(P):.4f}, D70"
                f" {math.sqrt(4 * N * g.R * g.T / P / math.pi / g.lift_velocity(P) / MARGIN):.3f}"]
    lift3 = g.lift_velocity(3 * BAR)
    out += [f"largest safe upward flow at 3 bar: {MARGIN * lift3 * g.area(D0) * 3 * BAR / g.R / g.T:.2f} mol/s"]
    out += [f"valve constant sqrt(1000 x 1e5 / R) = {math.sqrt(1e8 / g.R):.0f}; isothermal limit"
            f" {math.sqrt(g.R * g.T / g.M):.1f} m/s; Kv for 1 s: {12 * 3.6662 * math.log(1.8):.1f}"]
    out += [f"log law slope {math.log(10) / 0.41 / math.sqrt(8):.3f}; pipe factors {2 ** .4 * 50:.1f} mm, {0.9 ** -5:.2f}"]
    out += [f"helium critical ratio (5/3): {g.critical_ratio(5 / 3):.4f}"]
    out += [f"valve Kv 40 from 6 bar: to 1 bar {g.valve_mass_flow(40, P1, BAR, XT) / g.M:.2f}, to 0.3 bar"
            f" {g.valve_mass_flow(40, P1, .3 * BAR, XT) / g.M:.2f} mol/s"]
    # needed Kv for 0.05 bar
    rho = g.density(P1)
    x = .05 / 6
    out += [f"Kv for 0.05 bar: x {x:.5f} Y {1 - x / 2.1:.4f} Kv"
            f" {N * g.M * 3600 / 31.6228 / (1 - x / 2.1) / math.sqrt(rho * .05):.1f}"]
    # bead 2.5 mm vessel
    u = g.lift_velocity(P1, dp=.0025)
    D = math.sqrt(4 * N * g.R * g.T / P1 / math.pi / u / MARGIN)
    out += [f"bead 2.5 mm: umf {u:.4f} D70 {D:.4f} L {MASS / 631.35 / g.area(D):.2f}; a, b "
            f"{g.ergun(1, rho, mu, .0025)[0]:.0f} {g.ergun(1, rho, mu, .0025)[1]:.0f}"]
    u2 = N * g.R * g.T / P1 / g.area(D)
    out += [f"   u {u2:.4f} grad {sum(g.ergun(u2, rho, mu, .0025)):.0f} drop"
            f" {sum(g.ergun(u2, rho, mu, .0025)) * MASS / 631.35 / g.area(D):.0f} Pa"]
    save("x_exercises", out)


def total_path(l1, b):
    v = 0.0
    lo, hi = 0.0, XT
    for _ in range(100):
        x = (lo + hi) / 2
        lo, hi = (x, hi) if g.valve_mass_flow(KV, P1, P1 * (1 - x), XT) < N * g.M else (lo, x)
    v = x * P1
    tot = l1["dp"] + v + b["dp"]
    save("z_path", [f"line {l1['dp'] / 100:.0f} mbar, valve {v / 100:.0f} mbar, bed {b['dp'] / 100:.0f} mbar,"
                    f" total {tot / 100:.0f} mbar; bed share {100 * b['dp'] / tot:.0f} %"])


def main():
    a_laminar()
    b_friction()
    l1 = c_line()
    d_gas()
    e_choked()
    f_valve()
    b = g_bed()
    umf, Dmin, Dsafe = h_fluid()
    i_open()
    m_examples()
    x_exercises()
    total_path(l1, b)
    rec = lambda v, u, n: dict(value=round(v, 5), unit=u, note=n, tag="computed",      # noqa: E731
                               source="companion/ch06/results.py", retrieved="2026-12-24")
    publish("ch06", {
        "example_lift_velocity": rec(umf, "m/s", "superficial velocity that lifts 1.6 mm beads, air, 6 bar abs, 300 K"),
        "example_smallest_diameter": rec(Dmin, "m", "bed diameter at which 10 mol/s of air at 6 bar lifts the beads"),
        "example_safe_diameter": rec(Dsafe, "m", "same with the velocity at 70 % of the lift velocity"),
        "critical_pressure_ratio_air": rec(g.critical_ratio(), "", "P2/P1 of choked isentropic flow, gamma 1.4"),
    })


if __name__ == "__main__":
    main()
