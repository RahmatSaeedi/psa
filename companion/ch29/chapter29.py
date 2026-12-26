"""Chapter 29: every number of the chapter, and the plot data.

    python companion/ch29/chapter29.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, read, write_output  # noqa: E402
from ch29 import power_site as p  # noqa: E402

C = 273.15
# --- the sample plant of the chapter (NOT the plant of the project) -------------------
MOTOR = dict(kw=55.0, eta=0.957, cos=0.83, amp=100.0, ks=7.8, tn=354.0, ts=3.3, tb=3.5, J=0.933, rpm=1483)  # ABB IE4
LOADS = [  # name, shaft kW, efficiency, cos phi, in use normally, in use on the generator
    ("main compressor", 55.0, 0.957, 0.83, 1, 1), ("its cooling fan", 3.0, 0.87, 0.80, 1, 1),
    ("air dryer", 2.2, 1.0, 0.75, 1, 1), ("room fan", 1.5, 0.84, 0.78, 1, 1),
    ("oxygen booster", 11.0, 0.91, 0.84, 1, 0), ("control and valves", 0.5, 1.0, 0.95, 1, 1),
    ("lights and sockets", 1.5, 1.0, 0.95, 1, 1)]
REST_COS = 0.3                       # power factor of a standing motor, ABB type test
XD, DIP = 0.17, 0.25                 # transient reactance per unit of the SAMPLE set (the project uses 0.20); allowed dip
H_KABUL, H_HERAT = constant("elevation_kabul"), constant("elevation_herat")
T_KABUL, T_HERAT = (read("design", f"site_{c}_temperature_hot") for c in ("kabul", "herat"))              # C, hot day
PW_KABUL, PW_HERAT = (1e3 * read("design", f"site_{c}_water_pressure_hot") for c in ("kabul", "herat"))    # Pa
CABLE = dict(length=60.0, x=0.08, area=35, pe=16)


def csv(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch29-{name}.csv")
    text = ",".join(head) + "\n" + "".join(
        ",".join(f"{v:.5g}" if isinstance(v, float) else str(v) for v in r) + "\n" for r in rows)
    if os.path.exists(path):
        with open(path, encoding="utf-8", newline="") as fh:
            if fh.read() == text:
                return                                            # unchanged: the figure stays up to date
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def loads(col):
    return [(row[1] / row[2], row[3], row[col]) for row in LOADS]


def main():
    def out(n, lines):
        write_output(__file__, n, [s for x in lines for s in textwrap.wrap(x, 76, subsequent_indent="    ",
                                                                           break_long_words=False)])
    # a, b, c -------------------------------------------------------------
    pin = p.input_kw(MOTOR["kw"], MOTOR["eta"])
    s = pin / MOTOR["cos"]
    allp, gen = p.load_sum(loads(4)), p.load_sum(loads(5))
    out("a_load", [f"{n:20s} shaft {kw:5.1f}  input {kw / e:6.2f} kW  cos {c:.2f}  Q {kw / e * math.tan(math.acos(c)):6.2f} kvar"
                   f"  S {kw / e / c:6.2f}" for n, kw, e, c, *_ in LOADS] + [
        f"sum of plates {sum(r[1] for r in LOADS):.1f} kW",
        f"all: P {allp[0]:.2f} kW, Q {allp[1]:.2f} kvar, S {allp[2]:.2f} kVA, cos {allp[0] / allp[2]:.3f}, I {p.line_current(allp[2]):.1f} A",
        f"without booster: P {gen[0]:.2f}, Q {gen[1]:.2f}, S {gen[2]:.2f}, cos {gen[0] / gen[2]:.3f}, I {p.line_current(gen[2]):.1f} A",
        f"sum of the single S (all) {sum(kw / e / c for _, kw, e, c, *_ in LOADS):.2f} kVA",
        f"motor heat {pin - 55:.2f} kW; annual 6000 h: {(pin - 55) * 6000:.0f} kWh; IE2 94.4 %: {(55 / .944 - pin) * 6000:.0f} kWh more",
        f"mean power, 70 % loaded, 25 % unloaded: {pin * (.7 + .3 * .25):.2f} kW"])
    q = pin * math.tan(math.acos(MOTOR["cos"]))
    n = 20000
    phi = math.acos(MOTOR["cos"])
    mean = sum(math.sin(2 * math.pi * k / n) * math.sin(2 * math.pi * k / n - phi) for k in range(n)) / n * 2
    test = [(1.0, 100.0, .84), (.755, 78.6, .81), (.507, 59.5, .72), (.259, 44.1, .51), (0.0, 35.9, .05)]
    qs = [(k, i, c, p.S3 * .4 * i * c, p.S3 * .4 * i * math.sqrt(1 - c * c)) for k, i, c in test]
    out("b_factor", [f"motor: P {pin:.2f} kW, S {s:.2f} kVA, Q {q:.2f} kvar, phi {math.degrees(phi):.1f} deg, I {p.line_current(s):.1f} A",
        f"current needed at cos 1: {p.line_current(pin):.1f} A; numerical mean of 2 sin sin(-phi): {mean:.4f}",
        "type test: load, A, cos, P kW, Q kvar", *[f"  {k:.3f} {i:6.1f} {c:.2f} {a:6.2f} {b:6.2f}" for k, i, c, a, b in qs],
        f"capacitor to 0.95 (motor): {p.capacitor_kvar(pin, .83, .95):.1f} kvar; current {p.line_current(pin / .95):.1f} A;"
        f" loss in the cable x {(.83 / .95)**2:.3f}",
        f"  C per phase in delta: {p.capacitor_kvar(pin, .83, .95) * 1000 / (3 * 2 * math.pi * 50 * 400**2) * 1e6:.0f} uF"])
    csv("test", ("load", "amp", "cos", "p", "q"), qs)
    csv("wave", ("t", "u", "i", "w", "a", "r"), [
        (t := k / 5, math.sin(math.radians(18 * t)), .8 * math.sin(math.radians(18 * t) - phi),
         math.sin(math.radians(18 * t)) * math.sin(math.radians(18 * t) - phi) * 2,
         MOTOR["cos"], 0.0) for k in range(101)])
    csv("three", ("t", "a", "b", "c", "sum"), [
        (t := k / 5, *[math.sin(math.radians(18 * t - 120 * j)) for j in range(3)], 0.0) for k in range(101)])
    out("c_three", [f"line voltage of 230 V phases: {230 * p.S3:.1f} V; peak {230 * math.sqrt(2):.0f} V",
        f"I = {pin:.2f}/(1.732 x 0.4 x 0.83) = {p.line_current(s):.2f} A, label {MOTOR['amp']} A",
        f"speed: slip {(1500 - MOTOR['rpm']) / 1500:.4f}; torque from output {55000 / (2 * math.pi * 1483 / 60):.1f} N m, label 354"])
    # d cable -------------------------------------------------------------
    r35, r50 = (p.r_hot(p.R20[a], 70) for a in (35, 50))
    c, L, x = MOTOR["cos"], CABLE["length"], CABLE["x"]
    d35 = p.drop(100, L, r35, x, c)
    st = p.drop(780, L, r35, x, REST_COS)
    out("d_cable", [f"35 mm2: r20 .524, r70 {r35:.3f} ohm/km; drop {d35:.2f} V = {d35 / 4:.2f} %; exact {p.drop_exact(100, L, r35, x, c):.2f} V",
        f"  terms {r35 * c:.4f} + {x * math.sqrt(1 - c * c):.4f}",
        f"50 mm2: r70 {r50:.3f}; drop {p.drop(100, L, r50, x, c):.2f} V",
        f"start 780 A cos .3: terms {r35 * .3:.4f} + {x * math.sqrt(1 - .09):.4f}; drop {st:.1f} V = {st / 4:.2f} %; exact {p.drop_exact(780, L, r35, x, .3):.1f}",
        f"loss in 35 mm2: {3 * 100**2 * r35 * L / 1000:.0f} W; 50 mm2 {3 * 100**2 * r50 * L / 1000:.0f} W;"
        f" saved in 6000 h {3 * 100**2 * (r35 - r50) * L / 1000 * 6:.0f} kWh",
        f"longest 35 mm2 for 3 % running: {12 / (d35 / L):.0f} m; for 25 mm2 60 m: {p.drop(100, L, p.r_hot(.727, 70), x, c):.2f} V"])
    csv("drop", ("len", "a35", "a50", "s35", "s50"), [
        (m, *[p.drop(i, m, r, x, cc) / 4 for i, cc in ((100, c), (780, .3)) for r in (r35, r50)]) for m in range(0, 201, 10)])
    # e start -------------------------------------------------------------
    nn = MOTOR["rpm"] / 1500
    curve = lambda w: p.torque_curve(w, MOTOR["ts"], MOTOR["tb"], .9, nn)  # noqa: E731
    empty, full = (lambda w: .1 + .2 * w * w), (lambda w: .3 + .7 * w)    # load torque / rated, assumed
    J, w0 = MOTOR["J"] + 1.0, 2 * math.pi * 25
    sdol = p.S3 * .4 * MOTOR["ks"] * MOTOR["amp"]
    rr, im = p.rotor_fit(100, 780, MOTOR["cos"], 17 / 1500)
    rows = []
    for name, f in (("direct", 1.0), ("star", 1 / 3), ("soft 3 In", (3 / 7.8)**2), ("star, voltage 80 %", .64 / 3)):
        rows.append(f"{name:20s} torque at rest {f * 3.3:.2f} Tn; empty {p.run_up(f, empty, J, 354, w0, curve)}; loaded {p.run_up(f, full, J, 354, w0, curve)}")
    def stall(f):
        return next((k / 1000 for k in range(1, 1000) if f * curve(k / 1000) <= full(k / 1000)), None)
    rows.append(f"loaded compressor stays at: star {stall(1 / 3)}, star with 83 % voltage {stall(.83**2 / 3)}, 80 % {stall(.64 / 3)}")
    mt = sum(curve(k / 1000) - empty(k / 1000) for k in range(950)) / 950
    ms = sum(curve(k / 1000) / 3 - empty(k / 1000) for k in range(950)) / 950
    out("e_start", [f"start: {MOTOR['ks'] * 100:.0f} A, {sdol:.0f} kVA; star {sdol / 3:.0f} kVA, {780 / 3:.0f} A; soft starter 3 In {p.S3 * .4 * 300:.0f} kVA",
        *rows, f"mean surplus torque direct {mt:.2f}, star {ms:.2f} Tn; times by formula {J * w0 * .95 / (mt * 354):.2f}, {J * w0 * .95 / (ms * 354):.2f} s",
        f"J {J:.3f}, w0 {w0:.1f}; kinetic energy {J * w0**2 / 2:.0f} J",
        f"to 95 %: mean star torque {sum(curve(k / 1000) / 3 for k in range(950)) / 950:.2f}, unloaded compressor {sum(empty(k / 1000) for k in range(950)) / 950:.2f} Tn",
        f"rotor R/X at rest {rr:.3f}, magnetising current {im:.1f} A (estimate from the plate)",
        *[f"  change-over to delta at slip {s_:.4f}: {i_:.0f} A = {i_ / 100:.1f} In, {p.S3 * .4 * i_:.0f} kVA, generator for the dip {p.set_for_dip(p.S3 * .4 * i_, XD, DIP):.0f} kVA"
          for s_ in (.05, .03, 17 / 1500) for i_ in [p.running_current(s_, 780, rr, im)]],
        f"star, unloaded: the shaft settles at {next(k / 10000 for k in range(9000, 10000) if curve(k / 10000) / 3 <= empty(k / 10000)):.3f} of the field speed",
        f"voltage 5.3 % lower: torque x {(1 - st / 400)**2:.3f}",
        f"grid 250 kVA transformer, 4 %: short-circuit {250 / .04:.0f} kVA, dip direct {100 * sdol / (sdol + 6250):.1f} %",
        f"unbalance 2 %: opposite current {2 * 7.8:.1f} % of rated"])
    csv("torque", ("w", "direct", "star", "empty", "full"), [
        (w := k / 200, curve(w), curve(w) / 3, empty(w), full(w)) for k in range(201)])
    # f altitude ----------------------------------------------------------
    pk, ph = p.air_pressure(H_KABUL), p.air_pressure(H_HERAT)
    rhos = [p.density(pk, T_KABUL), p.density(ph, T_HERAT), p.density(101325, 20)]
    mk = p.table(p.ABB_H, H_KABUL) / 100
    out("f_altitude", [f"p Herat {ph / 1000:.2f}, Kabul {pk / 1000:.2f} kPa; density {rhos[1]:.3f}, {rhos[0]:.3f}; sea 20 C {rhos[2]:.3f}",
        *[f"h {h}: ABB {v}, model fixed .2 {100 * p.motor_factor(h, .2):.1f}, .3 {100 * p.motor_factor(h, .3):.1f}, .4 {100 * p.motor_factor(h, .4):.1f};"
          f" heat {100 * (p.air_pressure(h) / p.air_pressure(1000))**.8:.1f}" for h, v in p.ABB_H],
        *[f"T {t}: ABB {v}, model .3 {100 * p.motor_factor(1000, .3, t=t):.1f}" for t, v in p.ABB_T],
        f"motor in Kabul: altitude {mk:.4f}, 35 C {p.table(p.ABB_T, 35):.1f}; 55 x altitude = {55 * mk:.1f} kW",
        f"  model, both at once .3: {p.motor_factor(H_KABUL, .3, t=35):.3f}; Herat 42 C ABB {p.table(p.ABB_T, 42):.1f}",
        f"alternator {p.alternator_factor(H_KABUL, 35):.4f}; engine {p.engine_factor(H_KABUL, 35):.4f}; engine Herat 42 {p.engine_factor(H_HERAT, 42):.4f}",
        f"soft starter {1 - (H_KABUL - 1000) / 15000:.4f}; same volume of air carries {100 * rhos[0] / rhos[1]:.1f} % of Herat"])
    csv("altitude", ("h", "abb", "low", "high"), [(h, v, 100 * p.motor_factor(h, .2), 100 * p.motor_factor(h, .4)) for h, v in p.ABB_H])
    # g generator ---------------------------------------------------------
    def need(h, t, start):
        P, Q, S = gen
        return S / p.alternator_factor(h, t), P / .8 / p.engine_factor(h, t), p.set_for_dip(start, XD, DIP)
    res = {k: need(H_KABUL, T_KABUL, v) for k, v in (("direct", sdol), ("star", sdol / 3), ("soft", p.S3 * .4 * 300))}
    he = need(H_HERAT, T_HERAT, sdol / 3)
    out("g_generator", [f"{k:7s} alternator {a:.1f}, engine {b:.1f}, start {d:.1f} kVA" for k, (a, b, d) in res.items()] + [
        f"Herat star: {he[0]:.1f}, {he[1]:.1f}, {he[2]:.1f}",
        f"75 kVA in Kabul: engine {75 * .8 * p.engine_factor(H_KABUL, 35):.1f} kW against {gen[0]:.1f}; dip star {100 * p.dip(sdol / 3, 75, XD):.0f} %, direct {100 * p.dip(sdol, 75, XD):.0f} %",
        f"150 kVA: dip star {100 * p.dip(sdol / 3, 150, XD):.1f} %, exact {100 * p.dip_exact(sdol / 3, 150, XD, .3):.1f} %, direct {100 * p.dip(sdol, 150, XD):.1f} %; torque left star {(1 - p.dip(sdol / 3, 150, XD))**2 * 1.1:.2f} Tn",
        f"150 kVA engine at Kabul {120 * p.engine_factor(H_KABUL, 35):.1f} kW, load {100 * gen[0] / (120 * p.engine_factor(H_KABUL, 35)):.0f} %",
        f"125 kVA engine at Kabul {100 * p.engine_factor(H_KABUL, 35):.1f} kW; dip star {100 * p.dip(sdol / 3, 125, XD):.1f} %",
        *[f"maker's curve of the 150 kVA set, read: {k_} kVA dip {d_:.3f} -> reactance {d_ / (1 - d_) * 150 / k_:.3f}" for k_, d_ in ((100, .118), (150, .167), (250, .25), (400, .35))],
        f"reactance .20: start limits star {p.set_for_dip(sdol / 3, .2, DIP):.0f}, direct {p.set_for_dip(sdol, .2, DIP):.0f} kVA; dip of 150 kVA star {100 * p.dip(sdol / 3, 150, .2):.1f} %; of 100 kVA star {100 * p.dip(sdol / 3, 100, .2):.1f} %",
        f"with booster: P {allp[0]:.1f}: engine limit {allp[0] / .8 / p.engine_factor(H_KABUL, 35):.0f} kVA",
        f"fuel: {198.7 * gen[0] / .92 / 850:.1f} L/h at 198.7 g/kWh, alternator .92, 850 g/L",
        f"engine power at direct start {sdol * .56 * .3:.0f} kW"])
    csv("limits", ("k", "alt", "eng", "start"), [(k, *res[n]) for k, n in enumerate(("direct", "star", "soft"))])
    # h continuity --------------------------------------------------------
    V, P1, P2, flow, T = 3.0, 6.0, 4.5, 20.0, 293.15
    t = V * (P1 - P2) * C / (1.01325 * flow * T) * 60
    out("h_continuity", [f"receiver 3 m3, 6 to 4.5 bar, 20 Nm3/h: {t:.1f} min",
        f"UPS: 0.5 kW x 0.5 h / (.9 x .8 x .8) = {.25 / (.9 * .64):.3f} kWh; bridge 20 ms at 24 V, 500 W: {2 * 500 * .02 / (24**2 - 20**2) * 1000:.0f} mF",
        f"sequence 15 + 60 + 480 s = {555 / 60:.1f} min",
        f"receiver, no heat from the wall: x {p.adiabatic_share(P1, P2):.3f} = {t * p.adiabatic_share(P1, P2):.1f} min",
        *project_restart()])
    # i earth -------------------------------------------------------------
    rl, rp = r35 * L / 1000, p.r_hot(p.R20_PE[16], 70) * L / 1000
    zs = rl + rp + .02
    In = 150e3 / (p.S3 * 400)
    first = [230 / math.hypot(rl + rp, x_ * 400**2 / 150e3) for x_ in (XD, .12)]
    out("i_earth", [f"R line {rl:.4f}, R PE {rp:.4f}, source .02: Z {zs:.4f} ohm, I {230 / zs:.0f} A, touch {230 * rp / zs:.0f} V",
        f"with PE 35: Z {2 * rl + .02:.4f}, I {230 / (2 * rl + .02):.0f}, touch {230 * rl / (2 * rl + .02):.0f} V",
        f"rod 20 ohm, source 2 ohm: I {230 / 22:.1f} A, touch {230 * 20 / 22:.0f} V; RCD 0.3 A: R below {50 / .3:.0f} ohm",
        f"generator 150 kVA: In {In:.0f} A, 2.7 In {2.7 * In:.0f} A; breaker 125 A x 10 = 1250 A; at 5 x = 625",
        f"first cycles, reactance .17: {XD * 400**2 / 150e3:.3f} ohm, {first[0]:.0f} A; mean .12 of X''d, X2, X0: {first[1]:.0f} A"])
    # j room --------------------------------------------------------------
    heat = gen[0]
    w1, w2 = (read("design", f"compressor_condensate_{k}") + read("design", f"dryer_condensate_{k}") for k in ("hot", "wet"))
    f1, f2, f3 = p.air_flow(heat, 6, ph, 42), p.air_flow(heat * .9, 20, ph, 42), p.air_flow(heat * .1, 6, ph, 42)
    out("j_room", [f"heat {heat:.1f} kW; density Herat {rhos[1]:.3f}",
        f"open room, 6 K: {f1:.1f} m3/s = {f1 * 3600:.0f} m3/h; area at 2.5 m/s {f1 / 2.5:.1f} m2",
        f"duct 90 % at 20 K: {f2:.2f} m3/s = {f2 * 3600:.0f}; rest 10 % at 6 K: {f3:.2f} m3/s; the duct flow alone: room +{heat * 100 / (rhos[1] * p.CP * f2):.1f} K",
        f"duct area at 5 m/s {f2 / 5:.2f} m2; Kabul 35 C flow x {rhos[1] / rhos[0]:.3f}: {f2 * rhos[1] / rhos[0]:.2f} m3/s",
        f"winter -15 C, mixed 5 C, hot 25 C: recirculated share {(5 + 15) / (25 + 15):.2f}",
        f"waste gas {read('design', 'balance_waste_flow'):.0f} Nm3/h, {100 * YW:.1f} % O2, {WASTE:.4f} m3/s, in 3 m3/s air at 42 C: O2 {100 * (3 * .2095 + WASTE * YW) / (3 + WASTE):.2f} %, in 0.2 m3/s {100 * (.2 * .2095 + WASTE * YW) / (.2 + WASTE):.2f} %",
        f"air for a waste leak {p.air_for_waste(read('design', 'balance_waste_flow'), YW, .2095, .195):.0f} Nm3/h (design {read('design', 'room_air_for_waste_leak'):.0f}); for a product leak {read('design', 'train_capacity') * (read('design', 'product_purity') - .235) / (.235 - .2095):.0f} (design {read('design', 'room_air_for_product_leak'):.0f})",
        f"condensing {w1:.2f} and {w2:.2f} kg/h of water gives {w1 * 2430 / 3600:.1f} and {w2 * 2430 / 3600:.1f} kW, {w1 * 2430 / 36 / heat:.0f} and {w2 * 2430 / 36 / heat:.0f} % of the heat"])
    # k noise -------------------------------------------------------------
    lw = 78 + 10 * math.log10(2 * math.pi)
    A1, A2 = p.room_absorption([(194, .03)]), p.room_absorption([(94, .03), (100, .6)])
    out("k_noise", [f"78 dB at 1 m: LW {lw:.1f}; two alike {lw + 3.01:.1f}",
        f"at 20 m {p.level_outdoor(lw, 20):.1f}, 40 m {p.level_outdoor(lw, 40):.1f}; 40 dB at {10**((lw - 40 - 10 * math.log10(2 * math.pi)) / 20):.0f} m; behind 20 dB wall {10**((lw - 60 - 7.98) / 20):.1f} m",
        f"room A {A1:.1f} m2: {lw + 10 * math.log10(4 / A1):.1f} dB; with 100 m2 of alpha .6: A {A2:.1f}, {lw + 10 * math.log10(4 / A2):.1f} dB",
        f"ABB guide: 80 dB at 1 m -> 3 m: {80 - 20 * math.log10(3):.1f}"])
    csv("noise", ("r", "one", "wall"), [(r, p.level_outdoor(lw, r), p.level_outdoor(lw, r) - 20) for r in (1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 150, 200)])
    # l Kabul -------------------------------------------------------------
    kab(out, ph, pk)


def project_restart():
    """The delivery tank of the project after a grid cut, with the relations of lesson h."""
    d = lambda k: read("design", k)                               # noqa: E731
    high, low, peak, t_re = d("oxygen_tank_start"), d("oxygen_tank_pressure_needed"), d("demand_design_peak"), d("plant_restart_time")
    need = peak * t_re / 60
    volume = need * 1.01325 / (high - low) * (T_HERAT + C) / C
    gas = d("oxygen_tank_volume") * (high - low) / 1.01325 * C / (T_HERAT + C)
    warm, share = 60 * gas / peak, p.adiabatic_share(high, low)
    return [f"project: {peak:.2f} Nm3/h x {t_re:.0f} min = {need:.2f} Nm3; {high:.1f} to {low:.2f} bar, {T_HERAT:.0f} C: volume {volume:.2f} m3 (design {d('oxygen_tank_volume_restart'):.2f})",
            f"  chosen {d('oxygen_tank_count'):.0f} x {d('oxygen_tank_volume_each'):.1f} m3: gas {gas:.2f} Nm3 (design {d('oxygen_tank_gas'):.2f}), warm {warm:.1f} min (design {d('oxygen_tank_time_peak'):.1f})",
            f"  no heat from the wall: x {share:.3f} = {warm * share:.1f} min (design {d('oxygen_tank_time_adiabatic'):.1f}); some heat, h = {d('oxygen_tank_wall_heat'):.0f} W/(m2 K): design {d('oxygen_tank_time_cooling'):.1f} min"]


def feed_table():
    """Recovery (%) and product flow at the feed temperatures of companion/psa (dry air)."""
    with open(os.path.join(ROOT, "companion", "psa", "expected", "table_feed_temperature.txt"), encoding="utf-8") as fh:
        rows = [x.split() for x in fh if x.startswith("feed ")]
    return [(float(x[1]), float(x[4])) for x in rows], [(float(x[1]), float(x[5])) for x in rows]


def warm_feed(d):
    """What the air to the beds, warmer in Herat than in Kabul on the hot day, does to the ratio of recoveries."""
    psi, flow = feed_table()
    hot = d("bed_air_temperature_hot")
    cool = T_KABUL + hot - T_HERAT                                # same cooler and dryer assumed
    a, b = p.table(psi, hot), p.table(psi, cool)
    return [f"air to the beds {hot:.1f} C in Herat, {cool:.1f} C in Kabul: recovery {a:.1f}, {b:.1f} % (dry air, simulator), x {b / a:.3f};"
            f" flow of the beds x {p.table(flow, cool) / p.table(flow, hot):.3f}; with the pressure: recovery x {b / a * KABUL['recovery']:.3f}"]


KABUL = {}
YW = read("design", "balance_waste_o2_fraction")
WASTE = read("design", "balance_waste_flow") / 3600 * (T_HERAT + C) / C * 101325 / p.air_pressure(H_HERAT)          # m3/s at the room state


def kab(out, ph, pk):
    d = lambda k: read("design", k)                               # noqa: E731
    with open(os.path.join(HERE, "expected", "kabul_cycle.json"), encoding="utf-8") as fh:
        cyc = json.load(fh)
    a, b = cyc["herat"], cyc["kabul, same gauge"]
    psi, beds = b["recovery"] / a["recovery"], b["product"] / a["product"]
    KABUL["recovery"] = psi
    v, cap = d("feed_free_air_herat_hot"), d("train_capacity")
    fh_, fk = p.normal_flow(v, ph, PW_HERAT, 42), p.normal_flow(v, pk, PW_KABUL, 35)
    prod = cap * fk / fh_ * psi
    lift = d("compressor_discharge_gauge") * 1e5                  # the set pressure of the project
    r1, r2 = (ph + lift) / ph, (ph + lift) / pk
    e = (r2 ** (2 / 7) - 1) / (r1 ** (2 / 7) - 1)
    g1, g2 = 1 + lift / ph, 1 + lift / pk
    eg = (g2 ** (2 / 7) - 1) / (g1 ** (2 / 7) - 1)
    need = v / psi * fh_ / fk
    out("l_kabul", [f"suction {v:.0f} m3/h: Herat {fh_:.1f}, Kabul {fk:.1f} Nm3/h dry, ratio {fk / fh_:.4f}",
        f"  pressure {pk / ph:.4f}, temperature {315.15 / 308.15:.4f}, dry share {(1 - PW_KABUL / pk) / (1 - PW_HERAT / ph):.4f}",
        f"recovery x {psi:.4f}, beds could give x {beds:.4f}",
        f"product limited by the compressor {prod:.1f} Nm3/h, by the beds {cap * beds:.1f}; peak demand {d('demand_design_peak'):.1f}, mean {d('demand_design_average'):.1f}",
        f"suction volume needed for {cap:.0f}: {need:.0f} m3/h, x {need / v:.3f}",
        f"same discharge gauge {lift / 1e5:.2f} bar: ratio {g1:.2f}, {g2:.2f}; bracket {g1 ** (2 / 7) - 1:.4f}, {g2 ** (2 / 7) - 1:.4f}",
        f"  power x {pk / ph * eg:.4f}; work per mole x {eg * 308.15 / 315.15:.4f}; per product x {pk / ph * eg / (fk / fh_ * psi):.4f}",
        f"  power of the larger machine x {pk / ph * eg * need / v:.4f}",
        f"same absolute discharge {(ph + lift) / 1e5:.2f} bar: power x {pk / ph * e:.4f}",
        f"plate {d('compressor_suction_flow'):.0f} m3/h gives {d('kabul_train_product'):.1f} Nm3/h in Kabul; needed {d('compressor_suction_flow') * cap / d('kabul_train_product'):.0f} (design {d('kabul_suction_needed'):.0f})",
        *warm_feed(d)])
    from design import equipment as eq
    lines = []
    for c in ("herat", "kabul"):
        P, _, S = eq.total(c, True)
        g, v_ = eq.generator(c), eq.ventilation(c)
        two = max(eq.generator(c, 2)[k_] for k_ in ("alternator", "engine", "start"))
        lines.append(f"{c}: on the generator {P:.1f} kW, {S:.1f} kVA; limits alternator {g['alternator']:.0f}, engine {g['engine']:.0f}, start {g['start']:.0f}; size {g['size']}, dip {100 * g['dip']:.1f} %; two trains {two:.0f}; heat {v_['heat']:.1f} kW, duct {v_['duct']:.2f} m3/s")
    x, start = d("generator_reactance"), eq.start()["kva_star"]
    size = d("generator_size")
    lines.append(f"reactance {x:.2f}: start limit {p.set_for_dip(start, x, DIP):.0f} kVA (design {d('generator_limit_start'):.0f}); dip {100 * p.dip(start, size, x):.1f} % on {size:.0f} kVA (design {100 * d('generator_dip'):.1f}),"
                 f" {100 * p.dip(start, d('first_generator_size'), x):.1f} % on {d('first_generator_size'):.0f}; largest reactance for {100 * DIP:.0f} %: {DIP / (1 - DIP) * size / start:.2f}")
    rr, im = p.rotor_fit(100, 780, MOTOR["cos"], 17 / 1500)
    for w in (.95, .96, .97):
        kva = p.S3 * .4 * p.running_current(1 - w, 780, rr, im)
        lines.append(f"  change-over at {w:.2f}: {kva:.0f} kVA needs a set of {p.set_for_dip(kva, x, DIP):.0f} kVA")
    for c, pre in (("herat", ""), ("kabul", "kabul_")):
        name = eq.loads(c)[0]
        power = .8 * size * p.engine_factor(constant(f"elevation_{c}"), {"herat": T_HERAT, "kabul": T_KABUL}[c])
        lines.append(f"{c}: engine of the set {power:.1f} kW, load {100 * eq.total(c, True)[0] / power:.0f} % (design {100 * d(pre + 'generator_load_share'):.0f}); package {name[1]:.1f} kW, step (1 - {eq.IDLE:.3f}) x package = {(1 - eq.IDLE) * name[1]:.1f} kW, {100 * (1 - eq.IDLE) * name[1] / power:.0f} % (design {100 * d(pre + 'generator_step_load'):.0f})")
    lines.append(f"larger compressor in Kabul: engine limit {d('kabul_generator_limit_engine_larger'):.0f} kVA")
    lines.append(f"motor: Herat {d('compressor_shaft_power'):.1f} of {d('compressor_motor_limit_herat'):.1f} kW; Kabul, larger compressor {d('kabul_compressor_shaft_power'):.1f} of {d('kabul_motor_limit'):.1f} kW")
    for name, load in (("full", 1.0), ("design day", d("plant_load_average"))):
        e_ = eq.energy(load)
        full = eq.air24.load_unload(e_["loaded"], eq.IDLE)
        lines.append(f"energy, {name}: package {e_['screw'] / full:.1f} kW, loaded share {e_['loaded']:.3f}, idle share {eq.IDLE:.3f}; mean package {e_['screw']:.1f}, booster {eq.delivery()['power'] / .85 * load:.1f}, always on {e_['power'] - e_['screw'] - eq.delivery()['power'] / .85 * load:.1f}; sum {e_['power']:.1f} kW / {load * cap:.1f} Nm3/h = {e_['specific']:.2f} kWh/Nm3")
    lines.append(f"first year {d('energy_specific_first_year'):.2f} x {d('demand_base_average'):.2f} x 8760 = {d('energy_specific_first_year') * d('demand_base_average') * 8.76:.0f} MWh (design {d('energy_year_first'):.0f})")
    out("m_project", lines)
    csv("kabul", ("k", "v"), [(0, 100.0), (1, 100 * pk / ph), (2, 100 * fk / fh_), (3, 100 * prod / cap), (4, 100 * beds)])


if __name__ == "__main__":
    main()
