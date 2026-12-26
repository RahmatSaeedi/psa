"""Prints every number of chapter 25 (except sweep.py) and writes the plot data.

    python companion/ch25/results.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, read, write_output  # noqa: E402
from ch25 import valves as v  # noqa: E402
from design.equipment import PIPES  # noqa: E402
from psa.parameters import AIR, MOL_PER_NM3  # noqa: E402

R, T, M = v.R, v.T, v.M
P_E, P_B0, P_GOAL = 4.0, 2.0, 1.2          # bar: after equalising (high, low bed); goal of the blowdown
KV_SMALL = 8.0
KV_VALVE, KV_SILENCER = float(read("design", "valve_waste_kv")), float(read("design", "valve_silencer_kv"))
D_LINE, D_VENT = read("design", "line_waste_bore"), read("design", "line_vent_bore")
P_SET = float(read("design", "vessel_design_pressure"))                    # bar gauge, relief valve of a bed
N_P = read("design", "train_capacity") * MOL_PER_NM3 / 3600                # mol/s of one train
N_F = read("design", "feed_flow_molar")
K_START = read("design", "feed_valve_start_flow") / 6 / v.sonic(1.0)        # two stages of the feed valve
K_FULL = read("design", "feed_valve_full_flow") / 6 / v.sonic(1.0)
P_FULL = read("design", "feed_valve_full_at")
HALF = read("design", "cycle_half_time")
T_EQ = read("design", "cycle_equalise_time")
T_ON = HALF - T_EQ                          # feed, product and waste valve open
K_EQ = read("design", "valve_equalise_kv")
KV0 = v.kv_of_size(v.CY.C_waste)           # waste valve of the simulator
# Festo VZXA-B (NC, flow under the seat): size mm -> greatest pressure of the medium, bar gauge
SPRING = {"46 mm": {20: 12.8, 25: 8.3, 32: 4.4},
          "75 mm": {25: 23.0, 32: 13.5, 40: 9.3, 50: 5.6},
          "90 mm": {32: 25.0, 40: 16.0, 50: 10.0, 65: 5.6}}


def table(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", f"ch25-{name}.csv"), "w", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", break_on_hyphens=False)])


def a_duty():
    n_P, n_F = N_P, N_F
    b_i = [b * math.exp(q / R / T) * 1e5 for b, q in zip(v.ZEO.b0, v.ZEO.heat)]
    goal = v.held(P_E) - v.held(P_GOAL)
    down, eq = v.held(P_E) - v.held(v.P_L), v.held(v.P_H) - v.held(P_E)
    save("a_duty", [
        f"bed V {v.VOL:.4f} m3  mass {v.MASS:.2f} kg  eps_t {v.EPS_T:.4f}  B {v.B:.4f} 1/bar"
        f"  C_g {v.C_G:.3f} mol/bar  qmax {v.ZEO.qmax}",
        f"held at 6.0 {v.held(6):.1f}  4.0 {v.held(4):.1f}  2.0 {v.held(2):.1f}"
        f"  1.2 {v.held(1.2):.1f}  1.013 {v.held(v.P_L):.1f} mol; voids only at 6: {v.held(6, False):.1f}",
        f"product {n_P:.4f} mol/s = {n_P * HALF:.1f} mol per half cycle ({HALF:.0f} s)",
        f"feed {n_F:.3f} mol/s mean over the half cycle = {n_F * HALF:.1f} mol",
        "constants b: " + ", ".join(f"{g} {b:.4f}" for g, b in zip(("N2", "O2", "Ar"), b_i)) + " 1/bar; air "
        + ", ".join(f"{y:.4f}" for y in AIR) + f"; sum b y {float(np.dot(b_i, AIR)):.4f}",
        f"equalising, air estimate 6 -> 4 bar: {eq:.1f} mol; the valve Kv {K_EQ:.2f} passes at most"
        f" {6 * v.sonic(K_EQ):.2f} mol/s = {6 * v.sonic(K_EQ) * T_EQ:.1f} mol in {T_EQ:.0f} s",
        f"purge valve {6 * v.sonic(read('design', 'valve_purge_kv')):.3f} mol/s ="
        f" {6 * v.sonic(read('design', 'valve_purge_kv')) * read('design', 'cycle_adsorb_time'):.1f} mol;"
        f" waste by balance {(n_F - n_P) * HALF:.1f} mol",
        f"blowdown 4 -> 1.013 bar: {down:.1f} mol; in 7 s {down / 7:.1f} mol/s,"
        f" in 43 s {down / HALF:.2f}",
        f"blowdown 4 -> 1.2 bar: {goal:.1f} mol; in 7 s {goal / 7:.1f} mol/s; over the inlet pressure"
        f" {goal / 7 / P_E:.1f} to {goal / 7 / P_GOAL:.1f} mol/(s bar)",
        f"feed step {n_F * HALF:.1f} mol in {T_ON:.0f} s = {n_F * HALF / T_ON:.2f} mol/s",
        f"product step {n_P * HALF / T_ON:.3f} mol/s in {T_ON:.0f} s",
        f"volume flow at the valve inlet, L/s: feed {n_F * HALF / T_ON * R * T / 6e5 * 1e3:.1f},"
        f" blowdown (7 s, 1.2 bar) {down / 7 * R * T / 1.2e5 * 1e3:.0f}",
        f"simulator valves as Kv: feed {v.kv_of_size(v.CY.C_feed):.2f}  waste"
        f" {v.kv_of_size(v.CY.C_waste):.2f}  product {v.kv_of_size(v.CY.C_product):.2f}"
        f"  purge {v.kv_of_size(v.CY.C_purge):.3f}  equalise {v.kv_of_size(v.CY.C_eq):.2f}",
    ])


def b_blowdown():
    s1 = v.sonic(1.0)
    one, none = v.time_down(1, P_E, P_GOAL), v.time_down(1, P_E, P_GOAL, False)
    k = KV_SMALL
    save("b_blowdown", [
        f"sonic conductance per Kv: {s1:.5f} mol/(s bar); this valve: {k * s1:.4f}",
        f"capacity at 4.0: {v.capacity(4):.1f}  2.0: {v.capacity(2):.1f}  1.2: {v.capacity(1.2):.1f}"
        f"  1.013: {v.capacity(v.P_L):.1f} mol/bar; voids {v.C_G:.2f}",
        f"choked while P > {v.P_L / (1 - v.XT):.2f} bar",
        f"voids only, choked: {v.C_G / (k * s1) * math.log(P_E / P_GOAL):.2f} s;"
        f" with the subsonic end {none / k:.2f} s",
        f"with zeolite: choked closed form {v.time_choked(k, P_E, P_GOAL):.1f} s; full {one / k:.1f} s;"
        f" ratio to voids {one / none:.2f}",
        f"terms of the closed form: C_g ln = {v.C_G * math.log(P_E / P_GOAL):.2f} mol/bar;"
        f" m qmax B = {v.MASS * v.ZEO.qmax * v.B:.1f} mol/bar;"
        f" bracket at 4.0 {math.log(4 * v.B / (1 + v.B * 4)) + 1 / (1 + v.B * 4):.4f},"
        f" at 1.2 {math.log(1.2 * v.B / (1 + v.B * 1.2)) + 1 / (1 + v.B * 1.2):.4f}",
        f"Kv for 7 s: voids {none / 7:.2f}; with zeolite {one / 7:.1f}",
        f"valve {KV0:.2f} (base case of the simulator, bed B): "
        + "; ".join(f"{p:.2f} bar {v.time_down(KV0, 3.973, p):.1f} s" for p in (2.783, 1.8, 1.392, 1.199)),
        f"moles 4.0 -> 1.2: {v.held(4) - v.held(1.2):.1f}, of which voids {v.C_G * 2.8:.1f}",
        f"outside air 0.90 bar (Herat) instead of 1.013: Kv 8 {v.time_down(8, 4, 1.2, back=0.90):.0f} s,"
        f" Kv 40.4 {v.time_down(40.4, 4, 1.2, back=0.90):.1f} s",
        f"time 4.0 -> 2.0: {v.time_down(KV_SMALL, 4, 2):.1f} s; 2.0 -> 1.2: {v.time_down(KV_SMALL, 2, 1.2):.1f} s",
    ])
    rows = []
    for p in np.linspace(3.99, 1.03, 120):
        rows.append((v.time_down(KV_SMALL, 4, p), v.time_down(KV_SMALL, 4, p, False), p))
    table("blowdown", ["t", "tvoid", "P"], rows)
    table("capacity", ["P", "cap", "void"], [(p, v.capacity(p), v.C_G) for p in np.linspace(0.8, 6, 80)])
    table("simulator", ["t", "P"], [(t, p) for t, p in zip(
        (0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 33),
        (3.973, 2.783, 2.179, 1.800, 1.557, 1.392, 1.279, 1.199, 1.142, 1.103, 1.077, 1.060))])
    rows = [(v.time_down(KV0, 3.973, p), p) for p in np.linspace(3.97, 1.03, 100)]
    table("hand", ["t", "P"], rows)


def line(D):
    f = v.gas.friction(2e5, 0.045e-3 / D)
    total = f * (4 / D + 4 * 30) + 1.5                 # 4 m, four elbows, inlet and outlet
    return f, total, v.kv_line(D, total)


def c_series():
    out = []
    for D in (0.040, 0.050, 0.065, 0.080):
        f, tot, k = line(D)
        out.append(f"line {1000 * D:.0f} mm, 4 m, 4 elbows: f {f:.4f} total {tot:.2f} Kv {k:.1f};"
                   f" with valve {KV_VALVE} and silencer {KV_SILENCER:.0f}:"
                   f" {v.in_series(KV_VALVE, k, KV_SILENCER):.1f}")
    kl = line(D_LINE)[2]
    parts = [KV_VALVE, kl, KV_SILENCER]
    tot = v.in_series(*parts)
    out += [f"terms 1/Kv2: valve {1 / KV_VALVE**2:.3e} line {1 / kl**2:.3e} silencer"
            f" {1 / KV_SILENCER**2:.3e} sum {1 / tot**2:.3e}; total {tot:.2f}",
            f"valve of 50 mm with the 75 mm actuator, Kv 50.1: {v.in_series(50.1, kl, KV_SILENCER):.1f};"
            f" three equal parts for 67.4: {67.4 * math.sqrt(3):.0f}",
            f"valve twice as large: {v.in_series(2 * KV_VALVE, kl, KV_SILENCER):.1f}",
            f"valve of Kv 40 bought instead: {v.in_series(40, kl, KV_SILENCER):.1f}"]
    for P in (4.0, 1.4):
        a, b = v.chain(parts, P, v.P_L), v.flow(tot, P, v.P_L)
        out.append(f"{P} bar: element by element {a:.2f} mol/s, with total Kv {b:.2f}, ratio {a / b:.3f}")
    half = v.in_series(KV_VALVE, kl, KV_SILENCER / 2)
    out += [f"silencer half clogged (Kv {KV_SILENCER / 2:.0f}): {half:.1f};"
            f" 4 -> 1.2 bar in {v.time_down(half, 4, 1.2):.1f} s",
            f"4 -> 1.2 bar with total Kv: {v.time_down(tot, 4, 1.2):.1f} s; element by element"
            f" {v.time_down_chain(parts, 4, 1.2):.1f} s",
            "4 -> 1.2 bar: " + "; ".join(f"Kv {k} {v.time_down(k, 4, 1.2):.1f} s"
                                         for k in (8, 18.6, 26, 40.4, 60, 67.4)),
            f"downward velocity at 4 bar with total Kv, bed outlet:"
            f" {v.flow(tot, 4, v.P_L) * R * T / 4e5 / v.BED.area:.2f} m/s"]
    save("c_series", out)
    table("series", ["kv", "total"], [(k, v.in_series(k, kl, KV_SILENCER)) for k in range(2, 161, 2)])


def d_line():
    n_F = N_F
    sec, L = HALF, 1.0
    w = v.R * T * 3.5 * ((6.5 / 1.01325) ** (0.4 / 1.4) - 1) / v.CY.efficiency
    f = 0.02
    n = n_F * HALF / T_ON
    out = [f"compressor work {w:.0f} J/mol; feed {n:.3f} mol/s for {T_ON:.0f} s; f {f}"]
    for D in (0.015, 0.02, 0.025, 0.032, 0.04, 0.05, 0.08, 0.1):
        a, b = v.line_cost(D, L, 0, n, T_ON, P_E - v.P_L, w, v.CY.efficiency, f)
        gasv = n * R * T / 6e5 / v.gas.area(D)
        out.append(f"D {1000 * D:5.0f} mm: friction {a:8.1f} J, lost gas {b:7.1f} J, sum {a + b:8.1f};"
                   f" v {gasv:.1f} m/s; volume {1000 * v.gas.area(D):.2f} L/m")
    D = v.best_diameter(n, T_ON, P_E - v.P_L, w, v.CY.efficiency, f)
    a, b = v.line_cost(D, L, 0, n, T_ON, P_E - v.P_L, w, v.CY.efficiency, f)
    vol = v.gas.area(D_LINE) * 1.0
    lost = vol * (P_E - v.P_L) * 1e5 / (R * T)
    out += [f"best D {1000 * D:.1f} mm: friction {a:.1f} J, lost {b:.1f} J, ratio {b / a:.2f};"
            f" work of the feed {w * n * T_ON / 1000:.0f} kJ per half cycle",
            f"1 m of 65 mm pipe: {1000 * vol:.2f} L, lost {lost:.3f} mol = {100 * lost / (n * T_ON):.2f} %"
            " of the feed",
            f"loss per litre {(P_E - v.P_L) * 100 / (R * T):.4f} mol = "
            f"{100 * (P_E - v.P_L) * 100 / (R * T) / (n * T_ON):.3f} % of the feed",
            "feed valve at 6 bar: " + "; ".join(
                f"Kv {k:.1f} loses {next((6 - p for p in np.arange(6, 1, -0.001) if v.flow(k, 6, p) >= n), 9):.3f} bar"
                for k in (K_START, K_FULL, 13.3, 22.6))]
    n0 = v.flow(v.in_series(KV_VALVE, line(D_LINE)[2], KV_SILENCER), P_E, v.P_L)
    n1 = v.flow(v.in_series(KV_VALVE, line(D_LINE)[2], KV_SILENCER), P_GOAL, v.P_L)
    out += [f"first moment of the blowdown {n0:.1f} mol/s: in 65 mm {n0 * R * T / 4e5 / v.gas.area(D_LINE):.0f} m/s"
            f" at 4 bar, behind the silencer ({1000 * D_VENT:.0f} mm, 1.013 bar)"
            f" {n0 * R * T / 101325 / v.gas.area(D_VENT):.0f} m/s; at 1.2 bar {n1:.2f} mol/s,"
            f" {n1 * R * T / 1.2e5 / v.gas.area(D_LINE):.0f} m/s",
            f"0.5 m of 65 mm pipe: {0.5 * 100 * lost / (n * T_ON):.2f} % of the feed",
            f"adiabatic instead of isothermal work of friction: a x {(6 / v.P_L) ** (0.4 / 1.4):.2f},"
            f" D x {(6 / v.P_L) ** (0.4 / 1.4 / 7):.3f}"]
    for name, (bore, length, elbows, n_, p_, t_) in ((k, PIPES[k]()) for k in ("feed", "equalise", "product", "product_peak")):
        r = v.gas.line(n_, p_ * 1e5, bore, length, 30 * elbows, 1.5,
                       v.gas.constant("steel_pipe_roughness"), t_)
        out.append(f"pipe {name}: bore {1000 * bore:.1f} mm, {length} m, {elbows} elbows, {n_:.3f} mol/s,"
                   f" {p_:.2f} bar; v {r['v']:.1f} m/s, dP {r['dp'] / 1e5:.3f} bar, f {r['f']:.4f},"
                   f" zeta {r['total']:.2f}; {t_ - 273.15:.0f} C")
    save("d_line", out)
    table("line", ["D", "friction", "lost", "sum"], [(1000 * D, *v.line_cost(D, L, 0, n, T_ON, P_E - v.P_L, w,
          v.CY.efficiency, f), sum(v.line_cost(D, L, 0, n, T_ON, P_E - v.P_L, w, v.CY.efficiency, f)))
          for D in np.linspace(0.018, 0.07, 60)])


def e_force():
    out, pts = [], []
    for name, d in SPRING.items():
        F = {s: p * 1e5 * math.pi / 4 * (s / 1000) ** 2 for s, p in d.items()}
        mean = sum(F.values()) / len(F)
        out.append(f"actuator {name}: " + ", ".join(f"DN{s} {p} bar -> {F[s]:.0f} N" for s, p in d.items())
                   + f"; mean {mean:.0f} N")
        pts += [(s, p) for s, p in d.items()]
        table(f"force{name[:2]}", ["d", "p"], list(d.items()))
        table(f"curve{name[:2]}", ["d", "p"], [(s, mean / (math.pi / 4 * (s / 1000) ** 2) / 1e5)
                                               for s in np.linspace(min(d) * 0.95, max(d) * 1.05, 40)])
    Ap = math.pi / 4 * 0.075**2
    seat = math.pi / 4 * 0.040**2
    out += [f"piston 75 mm: {1e4 * Ap:.2f} cm2; at 4.6 bar {4.6e5 * Ap:.0f} N, at 5 bar {5e5 * Ap:.0f} N,"
            f" at 6 bar {6e5 * Ap:.0f} N",
            f"seat 40 mm: {1e4 * seat:.2f} cm2; 5 bar gauge {5e5 * seat:.0f} N; 9.3 bar {9.3e5 * seat:.0f} N",
            f"seat 50 mm: {math.pi / 4 * 25:.2f} cm2; 5 bar {5e5 * math.pi / 4 * 0.05**2:.0f} N;"
            f" 7 bar {7e5 * math.pi / 4 * 0.05**2:.0f} N"]
    stroke = Ap * 0.020
    per = stroke * 7.0e5 / (R * T)
    air = 10 * per + 2 * math.pi / 4 * 0.090**2 * 0.026 * 7.0e5 / (R * T)
    out += [f"actuator volume 75 mm x 20 mm: {1e6 * stroke:.0f} cm3; {per:.4f} mol per stroke at 7 bar abs",
            f"control air, 10 strokes of 75 x 20 mm and 2 of 90 x 26 mm per cycle: {air:.3f} mol per {2 * HALF:.0f} s ="
            f" {air / (2 * HALF) * 3600 / MOL_PER_NM3:.2f} Nm3/h = {100 * air / (N_F * 2 * HALF):.2f} % of the feed"]
    big = math.pi / 4 * 0.090**2                     # normally open, 90 mm: chart read at 0 and 16 bar
    p0 = 2.1
    out += [f"normally open, 90 mm: piston {1e4 * big:.1f} cm2; chart: closes without gas at {p0} bar gauge ="
            f" {p0 * 1e5 * big:.0f} N; limit at 5 bar by the relation, seat = nominal bore:"
            f" {(5 - p0) * big / (math.pi / 4 * 0.05**2):.1f} bar (chart: about 12)"]
    save("e_force", out)


def f_opening():
    vol = math.pi / 4 * 0.075**2 * 0.020
    pilot = v.sonic(0.1)
    out = ["Ergun a, b, w: " + "; ".join("{} bar {:.0f}, {:.0f}, {:.0f}".format(P, *v.ergun_terms(P))
                                         for P in (1.962, 2, 4, 5)),
           f"pilot Kv 0.1: {pilot:.5f} mol/(s bar); filling 88 cm3 by 4.6 bar from 7 bar:"
           f" {vol * 4.6e5 / (R * T) / (pilot * 7):.3f} s"]
    for P in (1.013, 2, 3, 4, 5, 6):
        out.append(f"P {P}: u_mf {v.gas.lift_velocity(P * 1e5, T):.3f} m/s; lift flow"
                   f" {v.lift_flow(P):.2f}; 70 % {v.lift_flow(P, .7):.2f} mol/s")
    small = v.lift_flow(P_B0, 0.7) / (6 * v.sonic(1.0))
    out.append(f"largest Kv that may open at once at 2 bar: {small:.2f}; at 1.013 bar"
               f" {v.lift_flow(v.P_L, 0.7) / (6 * v.sonic(1.0)):.2f}")
    out.append(f"project: first stage Kv {K_START:.2f} ({6 * v.sonic(K_START):.2f} mol/s), full"
               f" {K_FULL:.2f} ({6 * v.sonic(K_FULL):.2f} mol/s) from {P_FULL} bar")
    for K in (K_START, K_FULL, 13.3):
        out.append(f"Kv {K:.2f}: choked {6 * v.sonic(K):.2f} mol/s = {6 * v.sonic(K) / v.lift_flow(2.0):.2f} of"
                   f" the lift flow at 2 bar; linear opening needed for 70 %: {v.ramp_needed(K, 2.0, 0.7):.1f} s")
    switch = next(P for P in np.arange(2, 6, 0.005) if v.flow(K_FULL, 6, P) <= v.lift_flow(P, 0.7))
    out.append(f"full opening allowed above {switch:.2f} bar; choked while P < {6 * (1 - v.XT):.2f} bar")
    for name, K, t_o, first in (("one", K_FULL, 0.0, None), ("ramp", K_FULL, 2.0, None),
                                ("two", K_FULL, 0.0, K_START), ("only", K_START, 0.0, None)):
        a = v.filling(K, P_B0, t_o, 45, dt=0.01, first=first, switch=P_FULL)
        hit = [float(a[np.argmax(a[:, 1] >= p), 0]) for p in (3.0, P_FULL, 5.0, 5.5)]
        w = max(n / v.lift_flow(P) for _, P, n in a[::5])
        out.append(f"fill {name}: 3, {P_FULL:.1f}, 5, 5.5 bar at " + ", ".join(f"{h:.1f}" for h in hit)
                   + f" s; largest flow / lift flow {w:.2f}")
        table(f"open-{name}", ["t", "P", "n"], a[a[:, 1] < 5.93][::15])
    n2, C2 = 6 * v.sonic(K_FULL), v.capacity(2.0)
    out += [f"opening in 2 s by hand: {n2:.2f} mol in, C(2) {C2:.1f}: rise {n2 / C2:.3f} bar; lift flow"
            f" {v.lift_flow(2 + n2 / C2):.2f}; ratio {n2 / v.lift_flow(2 + n2 / C2):.3f}",
            f"at {P_FULL} bar the full valve passes {v.flow(K_FULL, 6, P_FULL):.2f} mol/s ="
            f" {v.flow(K_FULL, 6, P_FULL) / v.lift_flow(P_FULL):.3f} of the lift flow; if choked"
            f" {n2 / v.lift_flow(P_FULL):.3f}",
            f"first stage at 1.962 bar: {6 * v.sonic(K_START) / v.lift_flow(1.962):.3f} of the lift flow"]
    save("f_opening", out)
    table("liftlimit", ["P", "limit"], [(p, v.lift_flow(p, 0.7)) for p in np.linspace(1, 6, 50)])


def j_delay():
    """Pressure of the control air (bar gauge) while the actuator fills through a pilot valve of Kv 0.1."""
    out = []
    for name, d, stroke, goal in (("75", 0.075, 0.020, 4.6), ("90", 0.090, 0.026, 5.0)):
        V = math.pi / 4 * d**2 * stroke
        g = np.linspace(0, goal, 60)
        both = [v.pilot_delay(V, v.P_L + p, 0.1, 7.0) if p else (0.0, 0.0) for p in g]
        table(f"delay{name}", ["linear", "full", "p"], [(a, b, p) for (a, b), p in zip(both, g)])
        out.append(f"{name} mm x {1000 * stroke:.0f} mm, {1e6 * V:.0f} cm3, to {goal} bar gauge: choked relation"
                   f" {both[-1][0]:.3f} s, full relation {both[-1][1]:.3f} s")
    a, b = v.pilot_delay(V, v.P_L + 2.1, 0.1, 7.0)
    lost = 6 * v.sonic(K_START) * both[-1][1]
    out += [f"90 mm to 2.1 bar gauge, where the disc starts to move: {a:.2f} / {b:.2f} s",
            f"choked until {7 * (1 - v.XT):.1f} bar absolute",
            f"feed and waste valve of one bed open together for {both[-1][1]:.2f} s: at most {lost:.2f} mol ="
            f" {100 * lost / (N_F * HALF):.1f} % of the feed of a half cycle"]
    save("j_delay", out)


def g_leak():
    per = v.sonic(KV_VALVE)
    out = [f"waste valve {KV_VALVE}: sonic {per:.3f} mol/(s bar), at 6 bar {6 * per:.1f} mol/s"]
    for name, f in (("II", 5e-3), ("III", 1e-3), ("IV", 1e-4)):
        n = f * per * 6
        out.append(f"class {name}: {n:.5f} mol/s = {n * 80.69:.2f} Nm3/h"
                   f" = {100 * n / N_F:.3f} % of the feed")
    out.append(f"class VI, 2 in port, 0.45 mL/min: {0.45e-6 / 60 * 101325 / (R * 293.15):.2e} mol/s")
    n = 1e-3 * per * 5
    for z in (True, False):
        c = v.capacity(5, z)
        out.append(f"class III leak at 5 bar {n:.5f} mol/s, capacity {c:.2f} mol/bar"
                   f" ({'with' if z else 'without'} zeolite): {60 * n / c:.4f} bar/min")
    dP = 0.5
    out.append(f"measured 0.5 bar in 10 min at 5 bar: leak {v.capacity(5) * dP / 600:.4f} mol/s"
               f" = {v.capacity(5) * dP / 600 * 80.69:.2f} Nm3/h; if zeolite is forgotten"
               f" {v.C_G * dP / 600 * 80.69:.2f}")
    out.append(f"share of Kv: {v.capacity(5) * dP / 600 / (5 * per):.2e}")
    save("g_leak", out)


def h_life():
    year = 8760 * 3600 / (2 * HALF)
    s8 = [1] * 8 + [2, 2]              # two feed valves in parallel for each bed: ten valves
    N = v.replace_at(3e6, 2.0, s8, 0.05)
    out = [f"cycles per year {year:.0f}; purge and equalise {2 * year:.0f} openings",
           f"1.5 million: {1.5e6 / year:.2f} y and {1.5e6 / 2 / year:.2f} y;"
           f" 3 million: {3e6 / year:.2f} and {3e6 / 2 / year:.2f} y",
           f"sum of a^beta {sum(a**2 for a in s8)}; N for 5 % first failure: {N:.0f} cycles = {N / year:.2f} y",
           f"six valves of one opening: {v.replace_at(3e6, 2.0, [1] * 6, 0.05) / year:.2f} y;"
           f" one valve: {v.replace_at(3e6, 2.0, [1], 0.05) / year:.2f} y",
           f"beta 1: {v.replace_at(3e6, 1.0, s8, 0.05) / year:.2f} y; beta 3:"
           f" {v.replace_at(3e6, 3.0, s8, 0.05) / year:.2f} y",
           f"N10 1.5e6: {v.replace_at(1.5e6, 2.0, s8, 0.05) / year:.2f} y"]
    k = year / 3e6
    for y in (1, 1.43, 2, 3, 4):
        F1, F2 = 1 - 0.9 ** ((y * k) ** 2), 1 - 0.9 ** ((2 * y * k) ** 2)
        out.append(f"after {y} y: feed valve {100 * F1:.1f} %, equalising valve {100 * F2:.1f} %,"
                   f" at least one of ten {100 * (1 - 0.9 ** (16 * (y * k) ** 2)):.1f} %")
    save("h_life", out)
    table("life", ["y", "one", "two", "all"], [
        (y, *(100 * (1 - 0.9 ** (g * (y * k) ** 2)) for g in (1, 4, 16))) for y in np.linspace(0, 5, 60)])


def i_relief():
    """Chapter 31 sizes the relief valve of a bed for the compressor; here: a leaking or broken valve."""
    PR, Cd = 1.1 * P_SET + 1.013, 0.7
    out = [f"set {P_SET:.0f} bar gauge; relieving pressure {PR:.2f} bar absolute; Cd {Cd}",
           f"mm2 per Kv at equal pressures: {1e6 * v.relief_of_valve(1.0, 1.0, 1.0, 1.0):.1f} / Cd ="
           f" {1e6 * v.relief_of_valve(1.0, 1.0, 1.0, Cd):.1f}"]
    for name, K, P in (("cylinder bank, regulator stuck open", 0.3, 150.0),
                       ("the same, orifice of Kv 0.05 before it", 0.05, 150.0)):
        a = v.relief_of_valve(K, P, PR, Cd)
        out.append(f"{name}: Kv {K} from {P:.0f} bar: {v.sonic(K) * P:.2f} mol/s, {1e6 * a:.0f} mm2,"
                   f" d {1000 * math.sqrt(4 * a / math.pi):.1f} mm")
    a = v.relief_area(N_F, PR, 313.15, Cd)
    n_cold = read("design", "compressor_delivery_cold") * MOL_PER_NM3 / 3600
    out.append(f"feed flow {N_F:.3f} mol/s: {1e6 * a:.1f} mm2; cold day {n_cold:.2f} mol/s at 11.9 bar:"
               f" {1e6 * v.relief_area(n_cold, 11.9, 313.15, Cd):.1f} mm2 (chapter 31: 89)")
    V = read("design", "air_receiver_volume")
    out.append(f"with the air receiver, {V} m3: it takes {V * 5e5 / (R * T):.0f} mol from 6 to 11 bar; time"
               f" {v.rise_time(N_F, 6, 11, V):.0f} s, on the cold day {v.rise_time(n_cold, 6, 11, V):.0f} s")
    out.append(f"time from 6 to 11.01 bar abs, all outlets closed: bed {(v.held(11.013) - v.held(6)) / N_F:.1f} s;"
               f" without zeolite {v.C_G * 5.013 / N_F:.1f} s; moles {v.held(11.013) - v.held(6):.1f}")
    save("i_relief", out)


def main():
    a_duty(); b_blowdown(); c_series(); d_line(); e_force(); f_opening(); j_delay(); g_leak(); h_life(); i_relief()


if __name__ == "__main__":
    main()
