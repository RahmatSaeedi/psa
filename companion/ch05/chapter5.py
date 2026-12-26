"""Chapter 5: prints every number of the chapter and writes the plot data.

    python companion/ch05/chapter5.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, write_output  # noqa: E402
from ch05 import thermo5 as t  # noqa: E402

C, PSI = 273.15, 6894.757
PROG = "companion/ch05/chapter5.py"

# Entropy (J/mol/K) at 1 bar, NIST-JANAF tables N-023, O-029, Ar-001 (janaf)
TS = (298.15, 300, 350, 400, 450, 500, 600, 700)
ENTROPY = {
    "N2": (191.609, 191.789, 196.281, 200.181, 203.633, 206.739, 212.176, 216.866),
    "O2": (205.147, 205.329, 209.880, 213.871, 217.445, 220.693, 226.451, 231.466),
    "Ar": (154.845, 154.973, 158.178, 160.953, 163.401, 165.591, 169.381, 172.585)}


AIR = {"N2": constant("air_nitrogen"), "O2": constant("air_oxygen"), "Ar": constant("air_argon")}


def entropy_air(T):
    """Entropy of dry air without mixing terms; linear in ln T between table rows."""
    x = AIR
    k = max(i for i in range(len(TS) - 1) if TS[i] <= T)
    f = math.log(T / TS[k]) / math.log(TS[k + 1] / TS[k])
    return sum(x[g] * (ENTROPY[g][k] * (1 - f) + ENTROPY[g][k + 1] * f) for g in x) / sum(x.values())


def table(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch05-{name}.csv")
    text = "\n".join([",".join(head)] + [",".join(f"{v:.6g}" for v in r) for r in rows]) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return                       # unchanged data must not make the figure look stale
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def main():
    R, CP, CV = t.R, t.CP, t.CV
    P1, P2 = (1e5 * constant(f"sample_compressor_{s}_pressure") for s in ("inlet", "outlet"))
    t1, phi = constant("sample_compressor_inlet_temperature"), constant("sample_compressor_inlet_humidity")
    dry, eta = constant("sample_compressor_dry_air"), constant("sample_compressor_efficiency")
    T1, r = t1 + C, P2 / P1

    # a: first law
    air = {"cp_nitrogen_298": "air_nitrogen", "cp_oxygen_298": "air_oxygen", "cp_argon_298": "air_argon"}
    x = sum(constant(v) for v in air.values())
    cp_air = sum(constant(k) * constant(v) for k, v in air.items()) / x
    save("a_first_law", [
        f"cv = 5/2 R = {CV:.3f}, cp = 7/2 R = {CP:.3f} J/(mol K), gamma = {t.GAMMA:.3f}",
        f"cp of dry air at 298.15 K from the tables: {cp_air:.3f}; gamma {cp_air / (cp_air - R):.4f}",
        f"cp water vapour {constant('cp_water_vapour_298'):.2f} = {constant('cp_water_vapour_298') / R:.3f} R",
        f"cp per kg of dry air: {CP / constant('molar_mass_dry_air'):.0f} J/(kg K)",
        f"1 kJ of work on 1 mol: {1000 / CV:.1f} K;  RT at 35 C = {R * T1:.1f} J/mol",
        f"syringe 60 -> 20 mL from 20 C: T2 = {293.15 * 3**.4:.1f} K = {293.15 * 3**.4 - C:.0f} C,"
        f" P ratio {3**1.4:.2f}"])

    # b: adiabatic compression
    T2 = t.hot(T1, r)
    lo, hi, goal = 300.0, 700.0, entropy_air(T1) + R * math.log(r)
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if entropy_air(m) < goal else (lo, m)
    save("b_adiabatic", [
        f"8^(2/7) = {r**t.K:.5f};  T2 = {T2:.1f} K = {T2 - C:.1f} C",
        f"T2 with cp from tables: {lo:.1f} K = {lo - C:.1f} C",
        f"mean cp of the tables from T1 to T2 (R ln r / ln(T2/T1)): {R * math.log(r) / math.log(lo / T1):.2f}",
        f"volume ratio V1/V2 = {r**(1 / t.GAMMA):.3f} (isothermal {r:.0f})",
        f"pressure if V falls to 1/8 adiabatically: {8**1.4:.1f} P1",
        f"doubling the pressure: T x {2**t.K:.4f}; 35 C -> {t.hot(T1, 2) - C:.0f} C",
        f"expansion 8 -> 1 bar from 35 C: {t.hot(T1, 1 / 8):.1f} K = {t.hot(T1, 1 / 8) - C:.0f} C"])
    pv = []
    for k in range(141):
        v = 0.11 + 0.89 * k / 140
        pv.append((v, 1 / v, v**-1.4))
    table("pv", ("v", "iso", "adia"), pv)

    # c: enthalpy
    ws, wi, wclosed = t.stage_work(T1, r), t.isothermal_work(T1, r), CV * (T2 - T1)
    ke = 0.5 * constant("molar_mass_dry_air") * 20**2
    save("c_enthalpy", [
        f"cp T1 = {CP * T1:.1f} J/mol; shaft work {ws:.1f} J/mol; closed piston {wclosed:.1f} J/mol",
        f"RT1 = {R * T1:.1f}, RT2 = {R * T2:.1f}, net flow work {R * (T2 - T1):.1f} J/mol",
        f"ratio {ws / wclosed:.3f};  kinetic energy at 20 m/s: {ke:.2f} J/mol",
        f"height 3 m: {constant('molar_mass_dry_air') * 9.80665 * 3:.2f} J/mol"])

    # d: power; the data sheet of a real machine
    V = constant("cagi_cpi75_flow") * 0.3048**3 / 60
    pa = 14.5 * PSI
    rr = (constant("cagi_cpi75_pressure") + 14.5) / 14.5
    ideal = pa * V * 3.5 * (rr**t.K - 1)
    power = 1000 * constant("cagi_cpi75_power")
    n68 = pa * V / (R * 293.15)
    iso68 = pa * V * math.log(rr)
    ndry = dry
    one = ndry * ws
    dr = [f"dry air 10 mol/s, one stage: ideal {one / 1000:.2f} kW, with eta {eta}: {one / eta / 1000:.2f} kW",
          f"outlet temperature with eta: {T1 + (T2 - T1) / eta:.1f} K = {T1 + (T2 - T1) / eta - C:.0f} C",
          f"T rise ideal {T2 - T1:.1f}, real {(T2 - T1) / eta:.1f} K",
          f"volume flow at inlet: {ndry * R * T1 / P1:.5f} m3/s = {3600 * ndry * R * T1 / P1:.0f} m3/h"
          f" = {ndry * .0224140 * 3600:.0f} Nm3/h",
          f"from volume: P1 V 3.5 (r^2/7 - 1) = {P1 * ndry * R * T1 / P1 * 3.5 * (r**t.K - 1) / 1000:.2f} kW",
          f"CPI 75: V = {V:.5f} m3/s = {V * 3600:.0f} m3/h, P1 = {pa / 1000:.2f} kPa,"
          f" P2 = {pa * rr / 1000:.1f} kPa, r = {rr:.3f}",
          f"  r^(2/7) = {rr**t.K:.4f}; ideal power {ideal / 1000:.2f} kW; efficiency {100 * ideal / power:.2f} %",
          f"  the same with 14.7 psi at the inlet: {100 * 14.7 * PSI * V * 3.5 * (((constant('cagi_cpi75_pressure') + 14.7) / 14.7)**t.K - 1) / power:.2f} %",
          f"  isothermal power {iso68 / 1000:.2f} kW = {100 * iso68 / power:.1f} % of the input",
          f"  at 20 C: {n68:.3f} mol/s, {power / n68 / 1000:.2f} kJ/mol; ideal {ideal / n68 / 1000:.2f}",
          f"  specific power {power / 1000 / (V * 60):.2f} kW per m3/min; {power / V / 3.6e6:.4f} kWh/m3"]
    # inlet filter: 3 kPa loss; outlet 0.5 bar higher; inlet 10 K hotter
    base = lambda p1, p2, T: (p1 / (R * T), t.stage_work(T, p2 / p1))     # noqa: E731
    n0, w0 = base(P1, P2, T1)
    for label, p1, p2, T in (("inlet filter -3 kPa", P1 - 3000, P2, T1), ("outlet +0.5 bar", P1, P2 + 5e4, T1),
                             ("inlet +10 K", P1, P2, T1 + 10)):
        n, w = base(p1, p2, T)
        dr.append(f"{label}: flow {100 * (n / n0 - 1):+.1f} %, work per mol {100 * (w / w0 - 1):+.1f} %,"
                  f" power {100 * (n * w / n0 / w0 - 1):+.1f} %")
    save("d_power", dr)
    table("work", ("r", "ideal", "real", "iso"), [
        (q, t.stage_work(293.15, q) / 1000, t.stage_work(293.15, q, .75) / 1000,
         t.isothermal_work(293.15, q) / 1000) for q in [1 + 0.1 * k for k in range(0, 111)]])

    # e: stages
    es = [f"{'N':>5} {'ratio':>7} {'T2 C':>7} {'kJ/mol':>8} {'saving %':>9} {'closes gap %':>13}"]
    for N in (1, 2, 3, 4, 6, 1000):
        w = t.staged_work(T1, r, N)
        es.append(f"{N:5d} {r**(1 / N):7.3f} {t.hot(T1, r**(1 / N)) - C:7.1f} {w / 1000:8.3f}"
                  f" {100 * (1 - w / ws):9.1f} {100 * (ws - w) / (ws - wi):13.1f}")
    es += [f"isothermal {wi / 1000:.3f} kJ/mol; ln 8 = {math.log(8):.4f}; saving {100 * (1 - wi / ws):.1f} %",
           f"8^(1/7) = {8**(1 / 7):.5f};  outlet with eta: {T1 + (t.hot(T1, 8**.5) - T1) / eta - C:.0f} C",
           f"10 mol/s, eta .75: one stage {10 * ws / eta / 1000:.1f} kW,"
           f" two {10 * t.staged_work(T1, 8, 2, eta) / 1000:.1f} kW",
           f"P_i = 2 bar: {(t.stage_work(T1, 2) + t.stage_work(T1, 4)) / 1000:.3f};"
           f" 4 bar: {(t.stage_work(T1, 4) + t.stage_work(T1, 2)) / 1000:.3f} kJ/mol",
           f"second stage inlet 10 K hotter, P_i = 2.83: "
           f"{(t.stage_work(T1, 8**.5) + t.stage_work(T1 + 10, 8**.5)) / 1000:.3f} kJ/mol"]
    warm = 318.15 / T1
    es.append(f"cooler reaches only 45 C: best P_i {8**.5 * warm**(1 / (2 * t.K)):.3f} bar; power of stage 2"
              f" {100 * (warm - 1):+.1f} %, total {50 * (warm - 1):+.1f} %")
    p35, w16 = t.psat(35), t.humidity_ratio(t.psat(35), 1.6e6)
    es.append(f"16 bar, 35 C: omega {w16:.5f}; dew point {t.dew_point(16 * phi * p35):.1f} C")
    save("e_stages", es)
    pi, vi = 8**.5, 8**-.5
    table("staged", ("p", "one", "two", "iso"),
          [(p, p**(-1 / 1.4), p**(-1 / 1.4) if p < pi - 1e-9 else vi * (pi / p)**(1 / 1.4), 1 / p)
           for p in sorted([1 + 7 * k / 140 for k in range(141)] + [pi - 1e-6, pi])])

    up = [pi + (8 - pi) * k / 60 for k in range(61)]
    table("saved", ("v", "p"), [(vi * (pi / p)**(1 / 1.4), p) for p in up] +
          [(p**(-1 / 1.4), p) for p in reversed(up)])

    # f: vapour pressure
    fl = [f"{'t C':>5} {'reference kPa':>14} {'Magnus kPa':>11} {'L kJ/mol':>9} {'L in Magnus':>12} {'const L':>8}"]
    L25 = t.latent_ref(298.15)
    for c in (0.01, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50):
        T = c + C
        cc = t.psat_ref(298.15) * math.exp(-L25 / R * (1 / T - 1 / 298.15))
        fl.append(f"{c:5.0f} {t.psat_ref(T) / 1000:14.4f} {t.psat(c) / 1000:11.4f} {t.latent_ref(T) / 1000:9.2f}"
                  f" {t.magnus_latent(T) / 1000:12.2f} {cc / 1000:8.4f}")
    lo, hi = 320.0, 373.15
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if t.psat_ref(m) < t.air_pressure(constant("elevation_kabul")) else (lo, m)
    fl += [f"L/RT at 25 C: {L25 / (R * 298.15):.2f}; per kelvin {100 * L25 / (R * 298.15**2):.2f} %;"
           f" 10 K: x {math.exp(L25 / R * (1 / 298.15 - 1 / 308.15)):.3f}",
           f"doubling near 25 C: {math.log(2) * R * 298.15**2 / L25:.1f} K",
           f"RT part of L at 25 C: {R * 298.15 / 1000:.2f} kJ/mol; L per kg {L25 / t.MW:.0f} kJ/kg",
           "doubling at 5, 25, 40 C: " + ", ".join(f"{t.doubling(c + C):.1f}" for c in (5, 25, 40)) + " K",
           "factor for +10 K from 0, 10, 20, 30, 40 C: "
           + ", ".join(f"{t.psat(c + 10) / t.psat(c):.2f}" for c in (0, 10, 20, 30, 40)),
           f"boiling in Kabul from the integrated equation: {t.boiling_point(t.air_pressure(1790)):.1f} K;"
           f" L(100 C) {t.latent_ref(373.15) / 1000:.2f} kJ/mol, psat(100 C) {t.psat_ref(373.15) / 1000:.1f} kPa",
           f"boiling at the air pressure of Kabul: {lo - C:.1f} C"]
    save("f_vapour", fl)
    table("psat", ("t", "p"), [(c, t.psat(c) / 1000) for c in range(0, 81)])
    table("psatref", ("t", "p"), [(0.01, t.psat_ref(273.16) / 1000)] +
          [(c, t.psat_ref(c + C) / 1000) for c in range(1, 81)])

    # g: humidity
    gl = []
    for label, c, f, P in (("Herat summer noon", 40, .20, t.air_pressure(980)),
                           ("Herat winter morning", 2, .95, t.air_pressure(980)),
                           ("test hall", t1, phi, P1), ("same water, 45 C", 45, phi * t.psat(35) / t.psat(45), P1)):
        p = f * t.psat(c)
        w = t.humidity_ratio(p, P)
        gl.append(f"{label}: psat {t.psat(c) / 1000:.3f}, p_w {p / 1000:.3f} kPa, w {w:.5f} mol/mol,"
                  f" dew {t.dew_point(p):.1f} C")
        gl.append(f"    RH {100 * f:.1f} %, {w * t.MW / 22.414 * 1000:.1f} g water per Nm3 dry")
    gl.append(f"mole fraction at 35 C, 65 %: {phi * t.psat(35) / P1:.4f}; ln(p_w/0.61094) ="
              f" {math.log(phi * t.psat(35) / 610.94):.4f}")
    gl.append(f"10 mol/s: water in {dry * t.humidity_ratio(phi * t.psat(t1), P1):.4f} mol/s ="
              f" {dry * t.humidity_ratio(phi * t.psat(t1), P1) * t.MW * 3.6:.1f} kg/h")
    save("g_humidity", gl)

    # h: compressed humid air
    pw = phi * t.psat(t1)
    w1 = t.humidity_ratio(pw, P1)
    W, Q, drops, w2 = t.machine(P1, P2, t1, phi, dry, eta)
    hl = [f"p_w in {pw / 1000:.4f} kPa, y {pw / P1:.4f}, omega {w1:.5f}",
          f"p_w after 8 x: {8 * pw / 1000:.2f} kPa; pressure dew point {t.dew_point(8 * pw):.1f} C (Magnus);"
          f" allowed at 35 C: {t.psat(35) / 1000:.3f}",
          f"omega out {w2:.5f}; stays {100 * w2 / w1:.1f} %; condensed {100 * (1 - w2 / w1):.1f} %",
          f"condensate: {drops[0]:.4f} + {drops[1]:.4f} = {sum(drops):.4f} mol/s ="
          f" {sum(drops) * t.MW:.3f} g/s = {sum(drops) * t.MW * 3.6:.1f} kg/h",
          f"stays in the air: {dry * w2 * t.MW * 3.6:.2f} kg/h; intermediate omega"
          f" {w1 - drops[0] / dry:.5f}; P_i {math.sqrt(8):.4f} bar"]
    for c in (45, 25, 10, 3):
        w = t.humidity_ratio(t.psat(c), P2)
        hl.append(f"8 bar cooled to {c} C: omega {w:.6f}, left {dry * w * t.MW * 3.6:.2f} kg/h,"
                  f" removed {100 * (1 - w / w1):.1f} %")
    lo, hi = 320.0, 380.0
    for _ in range(60):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if t.psat_ref(m) < 8 * pw else (lo, m)
    hl.append(f"pressure dew point with the reference equation: {lo - C:.1f} C")
    hl.append(f"dew point 3 C at 8 bar = {t.dew_point(t.psat(3) / 8):.1f} C at 1 bar;"
              f" p_w {t.psat(3):.1f} -> {t.psat(3) / 8:.1f} Pa")
    hl.append(f"dew point -40 C at 8 bar: p_w {t.psat(-40):.1f} Pa (over liquid),"
              f" y {1e6 * t.psat(-40) / P2:.0f} ppm; 3 C: {1e6 * t.psat(3) / P2:.0f} ppm")
    hl.append(f"frost point of the same air at 1 bar: {t.frost_point(t.psat(3) / 8):.1f} C")
    for k, n in ((.5, "intercooler"), (1, "aftercooler")):
        p = (pw if n == "intercooler" else t.psat(t1)) * (r**.5)
        hl.append(f"{n}: condensation starts at p_w {p / 1000:.2f} kPa, {t.dew_point(p):.1f} C")
    hl.append("enhancement factor at 35 C, 8 bar, eqs 20, 22, 24: "
              + ", ".join(f"{q:.4f}" for q in t.enhancement(35, 8e5)))
    save("h_condensate", hl)

    # i: balance
    n1, n2 = dry * (1 + w1), dry * (1 + w1) - drops[0]
    L35 = t.latent_ref(T1)
    rise = t.hot(T1, 8**.5) - T1
    w50 = t.humidity_ratio(t.psat(50), P2)
    q50, a50 = dry * (w1 - w50) * L35 / 1000, dry * (1 + w50) * CP * 15 / 1000
    save("i_balance", [
        f"n1 {n1:.4f}, n2 {n2:.4f} mol/s; stage ideal {CP * rise:.1f} J/mol, real {CP * rise / eta:.1f} J/mol",
        f"power {n1 * CP * rise / eta / 1000:.2f} + {n2 * CP * rise / eta / 1000:.2f} = {W / 1000:.2f} kW",
        f"L at 35 C {L35 / 1000:.3f} kJ/mol = {L35 / t.MW:.0f} kJ/kg; latent {sum(drops) * L35 / 1000:.2f} kW",
        f"  intercooler {drops[0] * L35 / 1000:.2f}, aftercooler {drops[1] * L35 / 1000:.2f} kW",
        f"coolers {Q / 1000:.2f} kW; coolers/shaft {Q / W:.3f}",
        f"dry air of the same machine: {t.machine(P1, P2, t1, 0, dry, eta)[0] / 1000:.2f} kW",
        f"with cp of vapour 33.59: {t.machine(P1, P2, t1, phi, dry, eta, cp_water=33.590)[0] / 1000:.2f} kW",
        f"isothermal work of 10 mol/s dry air: {dry * wi / 1000:.1f} kW = {100 * dry * wi / W:.0f} % of the shaft",
        f"air leaving 15 K hotter (gas only): {dry * (1 + w2) * CP * 15 / 1000:.2f} kW less;"
        f" 45 kg/h check: cooling water 10 K: {Q / 4180 / 10:.2f} kg/s",
        f"losses: isothermal {dry * wi / 1000:.2f}, two ideal stages {dry * t.staged_work(T1, r, 2) / 1000:.2f},"
        f" with eta {dry * t.staged_work(T1, r, 2, eta) / 1000:.2f}, with vapour {W / 1000:.2f} kW",
        f"aftercooler to 50 C: omega {w50:.4f}, latent {q50:.2f}, air {a50:.2f},"
        f" coolers {W / 1000 + q50 - a50:.1f} kW",
        f"energy per Nm3 of dry air: {W / 1000 / (dry * .022414 * 3600):.4f} kWh"])

    # j: altitude
    V0 = dry * R * T1 / P1                      # dry air, so that only the height changes
    jl = [f"inlet volume {V0:.4f} m3/s = {V0 * 3600:.0f} m3/h"]
    rows, base = [], None
    for name, P in (("sea", P1), ("Herat", t.air_pressure(constant("elevation_herat"))),
                    ("Kabul", t.air_pressure(constant("elevation_kabul")))):
        n = P * V0 / (R * T1)
        q = P2 / P
        w = t.staged_work(T1, q, 2, eta)
        base = base or (n, w)
        rows.append((n / base[0] * 100, n * w / base[0] / base[1] * 100, w / base[1] * 100))
        jl.append(f"{name}: P {P / 1e5:.4f} bar, r {q:.3f}, n {n:.3f} mol/s ({rows[-1][0]:.1f} %),"
                  f" w {w / 1000:.3f} kJ/mol ({rows[-1][2]:.1f} %)")
        jl.append(f"    power {n * w / 1000:.1f} kW ({rows[-1][1]:.1f} %), stage outlet"
                  f" {T1 + (t.hot(T1, q**.5) - T1) / eta - C:.0f} C, volume for the same n x {base[0] / n:.3f}")
    PK = t.air_pressure(constant("elevation_kabul"))
    jl.append(f"exponent g M/(R L) = {9.80665 * constant('molar_mass_dry_air') / (R * .0065):.3f};"
              f" Kabul/sea level standard {PK / 101325:.4f}; Herat {t.air_pressure(980) / 101325:.4f}")
    jl.append(f"same gauge 7 bar in Kabul: r {(PK + 7e5) / PK:.3f}, w"
              f" {t.staged_work(T1, (PK + 7e5) / PK, 2, eta) / 1000:.3f} kJ/mol")
    jl.append(f"same n in Kabul: power {base[0] * t.staged_work(T1, P2 / PK, 2, eta) / 1000:.1f} kW")
    jl.append(f"inlet 35 -> 5 C at sea level: n x {T1 / 278.15:.3f}, w x {278.15 / T1:.3f}")
    jl.append(f"scale height R T/(M g) at 288 K: {R * 288.15 / (constant('molar_mass_dry_air') * 9.80665):.0f} m")
    jl.append(f"humid 35 C 65 % : omega sea {w1:.4f}, Kabul {t.humidity_ratio(pw, PK):.4f}")
    jl.append(f"ratio of omega Kabul / hall: {t.humidity_ratio(pw, PK) / w1:.3f}")
    save("j_altitude", jl)

    # examples and exercises
    T = 25 + C
    n = 1e5 * 300 / 3600 / (R * T)
    w = t.stage_work(T, 5, .7)
    pd = t.psat(3)
    wB = t.humidity_ratio(pd, 8e5)
    wC = t.humidity_ratio(t.psat(-5), 8e5)
    wI = t.humidity_ratio(t.psat_ice(-5), 8e5)
    Q6 = .6 * Q
    save("m_examples", [
        f"1: n {n:.3f} mol/s, 5^(2/7) {5**t.K:.4f}, ideal {t.stage_work(T, 5):.1f}, real {w:.1f} J/mol",
        f"   power {n * w / 1000:.2f} kW, outlet {T + (t.hot(T, 5) - T) / .7 - C:.0f} C,"
        f" rise {(t.hot(T, 5) - T):.1f} / {(t.hot(T, 5) - T) / .7:.1f} K",
        f"   isothermal {n * t.isothermal_work(T, 5) / 1000:.2f} kW ({t.isothermal_work(T, 5):.1f} J/mol)",
        f"   two stages, eta .7: {n * t.staged_work(T, 5, 2, .7) / 1000:.2f} kW,"
        f" saving {100 * (1 - t.staged_work(T, 5, 2) / t.stage_work(T, 5)):.1f} %",
        f"2: psat(3) {pd:.1f} Pa, omega {wB:.6f}; psat(-5) over liquid {t.psat(-5):.1f} Pa, omega {wC:.6f}",
        f"   10 mol/s: {10 * (wB - wC):.6f} mol/s = {10 * (wB - wC) * t.MW * 86.4:.2f} kg/day",
        f"   over ice: psat(-5) {t.psat_ice(-5):.1f} Pa, omega {wI:.6f}, {10 * (wB - wI) * t.MW * 86.4:.2f} kg/day",
        f"   after reduction to 4 bar: p_w {pd / 2:.1f} Pa, dew point {t.dew_point(pd / 2):.1f} C",
        f"3: {Q6 / 1000:.1f} kW; water 15 -> 60 C: {Q6 / (4180 * 45) * 3600:.0f} kg/h"])
    T38 = 38 + C
    pH = .25 * t.psat(38)
    PH = t.air_pressure(980)
    wh = t.humidity_ratio(pH, PH)
    who = t.humidity_ratio(t.psat(45), 7.5e5)
    save("x_exercises", [
        f"1: 20 C, r = 3 : {t.hot(293.15, 3):.1f} K = {t.hot(293.15, 3) - C:.0f} C",
        f"2: work 2 kJ/mol out, no heat: dT {2000 / CV:.1f} K",
        f"3: 30 C, 1->7 bar 5 mol/s eta .8: 7^2/7 {7**t.K:.4f},"
        f" {5 * t.stage_work(303.15, 7, .8) / 1000:.2f} kW, out {303.15 + (t.hot(303.15, 7) - 303.15) / .8 - C:.0f} C",
        f"4: 1 -> 27 bar three stages ratio 3; one {t.stage_work(300, 27) / 1000:.2f},"
        f" three {t.staged_work(300, 27, 3) / 1000:.2f} kJ/mol; T {t.hot(300, 27) - C:.0f}, {t.hot(300, 3) - C:.0f} C",
        f"5: 30 C 50 %: p_w {.5 * t.psat(30):.0f} Pa, dew {t.dew_point(.5 * t.psat(30)):.1f} C,"
        f" psat {t.psat(30):.0f}",
        f"6: Herat 38 C 25 %: psat {t.psat(38):.0f}, p_w {pH:.0f} Pa, omega {wh:.5f}, P {PH:.0f};"
        f" ratio to 7.5 bar {7.5e5 / PH:.2f}",
        f"   p_w compressed {pH * 7.5e5 / PH:.0f} Pa; pressure dew point {t.dew_point(pH * 7.5e5 / PH):.1f} C;"
        f" psat(45) {t.psat(45):.0f}",
        f"   omega sat 45 C {who:.5f}; psat(20) {t.psat(20):.0f}, omega sat 20 C"
        f" {t.humidity_ratio(t.psat(20), 7.5e5):.5f};"
        f" condensed {(wh - t.humidity_ratio(t.psat(20), 7.5e5)) * 10 * t.MW * 3.6:.2f} kg/h at 10 mol/s",
        f"7: eta from measured: 25 -> 190 C at r = 3.2: ideal rise {t.hot(298.15, 3.2) - 298.15:.1f},"
        f" eta {(t.hot(298.15, 3.2) - 298.15) / 165:.3f}",
        f"8: outlet 8 -> 7 bar, sea level, two stages: power {100 * (t.staged_work(T1, 7, 2) / t.staged_work(T1, 8, 2) - 1):.1f} %",
        f"9: argon-like gamma 5/3, 300 K r 8: {300 * 8**.4:.0f} K; diatomic {t.hot(300, 8):.0f} K",
        f"10: 10 K hotter cooling: omega 45 C {t.humidity_ratio(t.psat(45), 8e5):.5f} vs 35 C {w2:.5f}"
        f" ratio {t.humidity_ratio(t.psat(45), 8e5) / w2:.2f}"])

    day = "2026-12-24"
    rec = lambda v, u, note, tag="computed": dict(value=v, unit=u, note=note, tag=tag, source=PROG, retrieved=day)  # noqa: E731
    publish("ch05", {
        "pressure_herat": rec(round(t.air_pressure(980) / 1e5, 4), "bar", "standard-atmosphere pressure at 980 m"),
        "pressure_kabul": rec(round(PK / 1e5, 4), "bar", "standard-atmosphere pressure at 1790 m"),
        "cp_air": rec(round(CP, 4), "J/(mol K)", "molar heat capacity of air, 7/2 R"),
        "sample_shaft_power": rec(round(W / 1000, 2), "kW", "shaft power of the sample compressor, 10 mol/s dry air"),
        "sample_cooler_heat": rec(round(Q / 1000, 2), "kW", "heat taken by both coolers of the sample compressor"),
        "sample_condensate": rec(round(sum(drops) * t.MW * 3.6, 2), "kg/h", "condensate of the sample compressor"),
    })
    path = [(c, pw / 1000 * ((c + C) / T1)**3.5) for c in range(35, 101, 5)]     # adiabatic, one stage
    table("path", ("t", "p"), path)
    table("bars", ("k", "flow", "power", "energy"), [(k, *q) for k, q in enumerate(rows)])


if __name__ == "__main__":
    main()
