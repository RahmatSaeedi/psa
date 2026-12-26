"""Chapter 24: prints every number of the chapter and writes the plot data.

    python companion/ch24/line24.py

The EXAMPLE LINE is this chapter's own: 400 Nm3/h of dry feed air in Herat. Every size scales with it.
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402
from ch24 import air24 as a  # noqa: E402
from design import equipment, outdoor  # noqa: E402

T0, R, BAR = a.T0, a.R, 1e5
FEED = 400.0                       # Nm3/h of dry air, the example line (assumed)
P_G = 7.5                          # bar gauge at the compressor (least value of WHO 2020)
DP_FILTER, LOSS, TOL = 1500.0, 0.03, 0.05      # Pa; air lost before the beds; maker's tolerance on flow
COOLER = 10.0                      # K, aftercooler outlet above the outdoor air
RECOVERY, AIR_FACTOR = 0.40, 11.0  # to find the oxygen in the waste gas
ETA = 0.75                         # overall efficiency of compression (assumed, chapter 5)
PRICE = 0.10                       # per kWh, teaching value
# Atlas Copco GA45VSD-175 AP, 125 psig, CAGI sheet of 2012: acfm, kW
VSD = [(284, 58.0), (270, 55.3), (225, 45.8), (178, 36.8), (107, 24.1), (55, 15.0)]
IDLE = 79.9 / 301.0                # GA 250-5.2, CAGI sheet of 2024: power at zero flow / at full flow
# QX486S and QX630S refrigerated dryers: m3/h, heat rejected W, electric W, drop Pa
QX = {"QX486S": (486, 4110, 930, 18000), "QX630S": (630, 4870, 1100, 27000)}
T_IN, F_IN = (30, 35, 40, 45, 50, 55), (1.11, 1.00, 0.81, 0.67, 0.55, 0.45)
T_AMB, F_AMB = (25, 30, 35, 40, 45), (1.00, 0.95, 0.88, 0.79, 0.68)
P_IN, F_P = (4, 5, 6, 7, 8, 10, 12, 14, 16), (0.77, 0.86, 0.93, 1.00, 1.05, 1.14, 1.21, 1.27, 1.33)
T_DEW, F_DEW = (3, 5, 7, 10), (1.00, 1.09, 1.19, 1.37)
H, K, HALL = outdoor.conditions("herat"), outdoor.conditions("kabul"), (1e5, 35.0, 0.65)


def table(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch24-{name}.csv")
    text = "\n".join([",".join(head)] + [",".join(f"{v:.6g}" for v in r) for r in rows]) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def rec(value, unit, note, tag="computed"):
    return {"value": float(f"{value:.5g}"), "unit": unit, "note": note + " (example line of ch 24, 400 Nm3/h)",
            "tag": tag, "source": "companion/ch24/line24.py", "retrieved": "2026-12-25"}


def site(c, case="hot"):
    """P (Pa), t (C), water pressure (Pa) of a design case."""
    return c["pressure_standard"] * 1000, c["temperature_" + case], c["water_pressure_" + case] * 1000


def intake_lesson():
    out = []
    n = FEED * a.MOL_NM3 / 3600
    out.append(f"feed {FEED:.0f} Nm3/h = {n:.3f} mol/s dry")
    for name, c in (("Herat", H), ("Kabul", K)):
        P1, t1, pw = site(c)
        v = a.intake(FEED, P1, t1, pw)
        vp = a.plate(FEED, P1, t1, pw, DP_FILTER, LOSS, TOL)
        out.append(f"{name}: P1 {P1:.0f} Pa, {t1} C, p_w {pw:.0f} Pa, rh {pw / a.psat(t1):.3f}; "
                   f"{v / FEED:.4f} m3/Nm3, intake {v:.1f} m3/h; plate {vp:.1f} m3/h = {vp / 60:.2f} m3/min; "
                   f"ratio {vp / v:.4f}")
        out.append(f"   pressure {a.P0 / P1:.4f} x temperature {(t1 + T0) / T0:.4f} x water {P1 / (P1 - pw):.4f}; "
                   f"filter {P1 / (P1 - DP_FILTER):.4f}")
    y = constant("air_oxygen")
    yw = (y * AIR_FACTOR - 0.93) / (AIR_FACTOR - 1)
    out.append(f"waste holds {yw:.4f} O2 (balance), {y * (1 - RECOVERY) / (1 - 1 / AIR_FACTOR):.4f} (recovery)")
    for x in (0.05, 0.1, 0.2):
        yx = a.recirculated(x, y, RECOVERY, AIR_FACTOR)
        out.append(f"recirculated part {x}: intake {yx:.4f} O2, {100 * (yx / y - 1):.1f} %; first pass only "
                   f"{(1 - x) * y + x * yw:.4f}; loop gain {x * (1 - RECOVERY) / (1 - 1 / AIR_FACTOR):.4f}")
    save("a_intake", out)


def control_lesson():
    full = VSD[0]
    pts = [(q / full[0], p / full[1]) for q, p in VSD]
    c, b = a.straight(pts)
    out = [f"idle share of GA 250: {IDLE:.4f}", f"VSD line: {c:.4f} + {b:.4f} x; sum {b + c:.4f}"]
    for (q, p), (x, y) in zip(VSD, pts):
        out.append(f"{q:4d} acfm {q * 1.699:.0f} m3/h {p:5.1f} kW  x {x:.3f} VSD {y:.3f} load/unload "
                   f"{a.load_unload(x, IDLE):.3f}  e/e1 VSD {y / x:.3f} LU {a.load_unload(x, IDLE) / x:.3f}")
    for x in (0.4, 0.6, 0.66, 0.9):
        out.append(f"x {x}: VSD {c + b * x:.4f}, LU {a.load_unload(x, IDLE):.4f}")
    for d in (0.0, 0.04, 0.10):
        s = (1 + d) / (c + b)
        out.append(f"VSD {100 * d:.0f} % worse at full flow: equal at x = {(s * c - IDLE) / (1 - IDLE - s * b):.3f}")
    p_full, x = 50.0, 0.6
    dW = p_full * (a.load_unload(x, IDLE) - 1.04 / (c + b) * (c + b * x))
    out.append(f"at x 0.6, full power 50 kW, VSD 4 % worse: LU {p_full * a.load_unload(x, IDLE):.2f} kW, VSD "
               f"{p_full * 1.04 / (c + b) * (c + b * x):.2f} kW, saves {dW:.2f} kW = {dW * 8760:.0f} kWh/yr = "
               f"{dW * 8760 * PRICE:.0f} a year")
    save("b_control", out)
    table("partload", ["x", "lu", "vsd"], [(x / 50, a.load_unload(x / 50, IDLE), c + b * x / 50)
                                          for x in range(9, 51)])
    table("vsdpoints", ["x", "p"], pts)


def receiver_lesson():
    n_c = 1.0 * plate_moles()
    T = 42 + T0                                # air behind the dryer: inlet minus about 10 K
    out = [f"compressor delivers {n_c:.3f} mol/s dry on the hot day"]
    n = FEED * a.MOL_NM3 / 3600
    for V, dP in ((2.0, 5e4),):
        tl, tu = a.cycle_times(V, dP, T, n_c, 0.6 * n_c)
        out.append(f"V {V} m3, dP {dP / BAR} bar, use 0.6: stored {V * dP / (R * T):.1f} mol; loaded {tl:.1f} s, "
                   f"unloaded {tu:.1f} s, cycle {tl + tu:.1f}")
        tl, tu = a.cycle_times(V, dP, T, n_c, 0.5 * n_c)
        out.append(f"   use 0.5: loaded {tl:.1f} s, unloaded {tu:.1f} s, cycle {tl + tu:.1f}")
    for t in (60, 80, 120):
        out.append(f"cycle at least {t} s, 0.5 bar: {a.smallest_receiver(n_c, T, 5e4, t):.2f} m3")
    # the example of the Atlas Copco manual: 450 l/s at 1 bar and 30 C, 0.5 bar, one cycle in 30 s, 40 C
    n_m = 0.45 * 1e5 / (R * 303)
    out.append(f"manual example: {1000 * a.smallest_receiver(n_m, 313, 5e4, 30):.0f} l")
    path = os.path.join(ROOT, "diagrams", "data", "ch24-feed.csv")
    rows = [list(map(float, s.split(","))) for s in open(path, encoding="utf-8").read().split()[1:]]
    t, f = [r[0] for r in rows], [r[1] for r in rows][:-1]
    V, mean, level = a.pulse_receiver(t, [n * x for x in f], T, 3e4)
    span = V * 3e4 / (R * T) / mean
    out.append(f"beds: peak/mean {max(f):.3f}, mean {mean:.3f} mol/s; range {span:.2f} s of mean flow; V {V:.2f} m3 at "
               f"0.3 bar and 42 C; half cycle {t[-1]:.0f} s")
    first = next(i for i, x in enumerate(f) if x < 1)
    out.append(f"   flow above the mean until {t[first]:.1f} s; mean of that part {sum(f[:first]) / first:.3f}; "
               f"hand: ({sum(f[:first]) / first:.3f} - 1) x {t[first]:.1f} = {(sum(f[:first]) / first - 1) * t[first]:.2f} s")
    out.append(f"   in V for one block of the peak: (1.94-1) x 14 = {0.94 * 14:.1f} s")
    tl, tu = a.cycle_times(6.0, 5e4, T, n_c, 0.5 * n_c)
    N = 6.0 * 5e4 / (R * T)
    out.append(f"chosen 6 m3: swing {0.3 * V / 6:.3f} bar with the beds; load cycle at half use {tl + tu:.1f} s, unloaded "
               f"{tu:.1f} s; 0.5 bar holds {N:.1f} mol = {N / n:.1f} s of the feed")
    save("c_receiver", out)
    table("pressure", ["t", "p"], [(u, -R * T * s * mean / V * -1 / BAR + 0.0) for u, s in
                                   ((r[0], r[2]) for r in rows)])


FACTOR = {}


def plate_moles():
    P1, t1, pw = site(H)
    vp = a.plate(FEED, P1, t1, pw, DP_FILTER, LOSS, TOL)
    return vp / 3600 * (P1 - DP_FILTER) * (1 - pw / P1) / (R * (t1 + T0))


def water_lesson():
    n = FEED * a.MOL_NM3 / 3600
    out, rows = [], []
    cases = [("Herat hot day", *site(H)), ("Herat wet night", *site(H, "wet")), ("Kabul hot day", *site(K)),
             ("sea side 35 C 65 %", 101325.0, 35.0, 0.65 * a.psat(35))]
    for name, P1, t1, pw in cases:
        P2 = P1 + P_G * BAR
        w1, tc = a.omega(pw, P1), t1 + COOLER
        ws = a.omega(a.psat(tc), P2)
        w2, w3 = min(w1, ws), a.omega(a.psat(3), P2)
        kg = n * a.MW * 3.6
        rows.append((kg * w1, kg * (w1 - w2), kg * (w2 - w3), kg * w3))
        out.append(f"{name}: P2 {P2 / BAR:.3f} bar, omega in {w1:.5f}, after cooler {tc:.1f} C limit {ws:.5f}, "
                   f"dew point under pressure {a.dew_point(w1 * P2 / (1 + w1)):.1f} C")
        out.append(f"   water kg/h: in {kg * w1:.2f}, cooler {kg * (w1 - w2):.2f}, dryer {kg * (w2 - w3):.2f}, "
                   f"left {kg * w3:.3f}")
    T = 325.15
    for d in (2e-6, 5e-6, 10e-6, 100e-6):
        u, c = a.settling(d, 9.81, T), a.settling(d, 15**2 / 0.05, T)
        rho = 840000 * 0.02896 / (R * T)
        out.append(f"drop {d * 1e6:.0f} um: falls {u * 1000:.3f} mm/s, in the swirl (15 m/s, r 5 cm, "
                   f"{15**2 / .05 / 9.81:.0f} g) {c * 1000:.1f} mm/s; Re {rho * c * d / a.viscosity(T):.2f}")
    out.append(f"viscosity at 52 C {a.viscosity(T):.3e}; swirl through 270 degrees: path "
               f"{1.5 * math.pi * 0.05:.3f} m, time {1.5 * math.pi * 0.05 / 15 * 1000:.1f} ms; drop that crosses 1 cm: "
               f"{1e6 * math.sqrt(18 * a.viscosity(T) * 0.01 * 0.05 / (1000 * 15**2 * 1.5 * math.pi * 0.05 / 15)):.1f} um")
    rho = 840000 * 0.02896 / (R * T)
    for fix in (False, True):
        d, re = a.smallest_drop(0.01 / (1.5 * math.pi * 0.05 / 15), 15**2 / 0.05, T, rho, corrected=fix)
        out.append(f"   drop that crosses 1 cm, {'larger drag' if fix else 'Stokes'}: {d * 1e6:.2f} um, Re {re:.2f}")
    f = a.drain_flow(0.004, 8.4e5, 325.15)
    out.append(f"open drain 4 mm at 8.4 bar: {f:.3f} mol/s = {f * 3600 / a.MOL_NM3:.1f} Nm3/h; 5 s in 10 min: "
               f"{f * 3600 / a.MOL_NM3 * 5 / 600:.2f} Nm3/h = {100 * f * 5 / 600 / n:.2f} % of the feed; stuck open "
               f"{100 * f / n:.0f} %")
    save("d_water", out)
    table("water", ["k", "cooler", "dryer", "left"], [(i, *r[1:]) for i, r in enumerate(rows)])


def dryer_lesson():
    n = FEED * a.MOL_NM3 / 3600
    out = []
    ap = {}
    for name, (q, rej, el, _) in QX.items():
        duty, latent, app = a.approach_from_plate(q, rej, el)
        ap[name] = app
        out.append(f"{name}: {q / 3600 * 1e5 / (R * 293.15):.3f} mol/s, removes {rej - el} W = {duty:.1f} J/mol, "
                   f"latent {latent:.1f}, approach {app:.2f} K")
    app = ap["QX486S"]
    w35, w3 = a.omega(a.psat(35), 8e5), a.omega(a.psat(3), 8e5)
    out.append(f"rated: omega 35 C {w35:.5f}, 3 C {w3:.6f}, latent heat at 19 C {a.t5.latent_ref(292.15):.0f}")
    rows = []
    for t, f in zip(T_IN, F_IN):
        m1, m2 = a.dryer_factor(t, 8e5, app), a.dryer_factor(t, 8e5, app, share=True)
        out.append(f"inlet {t} C: sheet {f:.2f}, fixed approach {m1:.3f}, fixed share {m2:.3f}; heat "
                   f"{a.dryer_heat(t, a.omega(a.psat(t), 8e5), 3, 8e5, app):.0f} J/mol")
        rows.append((t, f, m1, m2))
    table("factor", ["t", "sheet"], [r[:2] for r in rows])
    table("model", ["t", "fixed", "share"], [(t, a.dryer_factor(t, 8e5, app), a.dryer_factor(t, 8e5, app, share=True))
                                             for t in range(30, 56)])
    for p, f in zip(P_IN, F_P):
        out.append(f"inlet {p} bar gauge: sheet {f:.2f}, model {a.dryer_factor(35, (p + 1) * BAR, app):.3f}")
    for t, f in zip(T_AMB, F_AMB):
        carnot = (273.15 / (t + 15)) / (273.15 / 40)
        out.append(f"room {t} C: sheet {f:.2f}, Carnot with 15 K at the condenser {carnot:.3f}")
    # the opening puzzle
    P1, t1, pw = site(H)
    P2 = P1 + P_G * BAR
    need = FEED * a.P0 / BAR * 293.15 / T0
    t2 = t1 + COOLER
    ft, fa, fp = (a.interpolate(t2, T_IN, F_IN), a.interpolate(t1, T_AMB, F_AMB), a.interpolate(P_G, P_IN, F_P))
    cap = 486 * ft * fa * fp
    FACTOR["dryer"] = ft * fa * fp
    out.append(f"need {FEED:.0f} Nm3/h = {need:.1f} m3/h at 20 C and 1 bar")
    out.append(f"factors at {t2:.0f} C, room {t1} C, {P_G} bar: {ft:.3f} x {fa:.3f} x {fp:.3f} = {ft * fa * fp:.4f}; "
               f"the 486 dryer carries {cap:.1f} m3/h = {100 * cap / need:.1f} % of the need; "
               f"plate needed {need / (ft * fa * fp):.0f} m3/h")
    w1 = a.omega(pw, P1)
    rel = (a.dryer_heat(t2, a.omega(a.psat(t2), P2), 3, P2, app) / a.dryer_heat(t2, w1, 3, P2, app))
    out.append(f"real inlet omega {w1:.5f} against saturated {a.omega(a.psat(t2), P2):.5f}: the load is {rel:.3f} "
               f"times smaller; plate {need / (ft * fa * fp) / rel:.0f}")
    out.append(f"heat J/mol: rated {a.dryer_heat(35, w35, 3, 8e5, app):.0f}, here {a.dryer_heat(t2, w1, 3, P2, app):.0f}"
               f" (dry part {a.CP * app:.0f}); ratio {a.dryer_heat(t2, w1, 3, P2, app) / a.dryer_heat(35, w35, 3, 8e5, app):.3f}")
    out.append(f"heat of the line {n * a.dryer_heat(t2, w1, 3, P2, app) / 1000:.2f} kW")
    for t in (47.0, 42.0):
        f = a.interpolate(t, T_IN, F_IN)
        out.append(f"inlet cooled to {t} C: factor {f:.3f}, plate {need / (f * fa * fp):.0f} m3/h")
    hot, warm = a.interpolate(t1 + 12, T_IN, F_IN), a.interpolate(t1 + 2, T_AMB, F_AMB)
    out.append(f"room 2 K above outdoors and cooler fed from the room: inlet {t1 + 12:.0f} C {hot:.3f}, room {t1 + 2:.0f} C "
               f"{warm:.3f}, plate {need / (hot * warm * fp):.0f} m3/h")
    out.append(f"dew point 10 C allowed: plate {need / (ft * fa * fp * 1.37):.0f} m3/h")
    out.append(f"heat at 52 C saturated, 8 bar: {a.dryer_heat(52, a.omega(a.psat(52), 8e5), 3, 8e5, app):.0f} J/mol; "
               f"omega {a.omega(a.psat(52), 8e5):.5f}")
    out.append(f"night, 25 C outside, inlet 35 C: capacity {486 * fp:.0f} m3/h")
    duty = (4110 - 930) * fa / n
    for label, d in (("duty falls with the room factor", duty), ("duty as rated", 3180 / n)):
        t = a.overloaded(d, t2, w1, P2, app / 32)
        w = a.omega(a.psat(t), P2)
        out.append(f"486 dryer on the line, {label}: {d:.0f} J/mol, dew point {t:.1f} C, water {w:.5f} mol/mol, "
                   f"{w / a.omega(a.psat(3), P2):.1f} times that at 3 C")
    t = a.overloaded(duty, t2, w1, P2, 0, approach=app)
    out.append(f"   the same with a fixed approach of {app:.1f} K: dew point {t:.1f} C")
    t = a.overloaded(duty, t2, w1, P2, app / 32)
    dry = a.CP * app * (t2 - t) / 32
    out.append(f"   at {t:.1f} C: air {dry:.0f} J/mol, water {duty - dry:.0f} J/mol; part of the vapour that stays "
               f"{a.omega(a.psat(t), P2) / w1:.2f}")
    save("e_dryer", out)
    return app, need, ft * fa * fp, cap


def dewpoint_lesson():
    n = FEED * a.MOL_NM3 / 3600
    P1, t1, pw = site(H)
    P2, kg = P1 + P_G * BAR, n * a.MW * 3.6
    out = []
    for t in (10, 3, -20, -40, -70):
        p = a.psat(t) if t > 0 else a.t5.psat_ice(t)
        w = p / (P2 - p)
        pa = p * P1 / P2
        out.append(f"dew point {t} C under pressure: p {p:.3f} Pa, omega {w:.3e}, {1e6 * p / P2:.1f} ppm, "
                   f"{kg * w * 1000:.2f} g/h, {kg * w * 8760:.1f} kg/yr; frost point after release "
                   f"{a.t5.frost_point(pa):.1f} C")
    for name, c in (("Herat", H), ("Kabul", K)):
        P1 = site(c)[0]
        out.append(f"{name}: least purge P_L/P_H = {P1 / (P1 + P_G * BAR):.4f}")
    r, r1 = P2 / site(H)[0], 0.15
    out.append(f"purge 15 %: compressor {1 / (1 - r1):.4f} times larger")
    w = a.t5.stage_work(t1 + T0, r) / ETA
    kw = w * n / 1000
    out.append(f"compression at pressure ratio {r:.2f}: {w:.0f} J/mol, {kw:.1f} kW for the line (eta 0.75); purge costs "
               f"{kw * (1 / (1 - r1) - 1):.1f} kW = {kw * (1 / (1 - r1) - 1) * 8760:.0f} kWh/yr")
    w1, w3 = a.omega(pw, site(H)[0]), a.omega(a.psat(3), P2)
    for eta in (1.0, 0.98, 0.95, 0.90):
        wo = w3 + (1 - eta) * (w1 - w3)
        out.append(f"dryer separator {eta:.2f}: omega {wo:.6f}, dew point after reheating "
                   f"{a.dew_point(wo * P2 / (1 + wo)):.1f} C, water {kg * wo:.3f} kg/h")
    w0 = a.omega(a.psat(1), P2)
    out.append(f"evaporator at 1 C: omega {w0:.5f}; outlet at 3 C needs a separator of {1 - (w3 - w0) / (w1 - w0):.4f}")
    out.append(f"electric power of a refrigerated dryer of 1115 m3/h, scaled from the 486: {0.93 * 1115 / 486:.2f} kW")
    save("f_dewpoint", out)
    table("dew", ["t", "gh"], [(t, kg * 1000 * a.omega(a.psat(t) if t > 0 else a.t5.psat_ice(t), P2))
                               for t in range(-70, 21, 2)])


FILTER = dict(d_f=0.5e-6, c=0.06, U=0.10, T=303.15, P=8.0e5)     # assumed layer of fine glass fibres
THICK = 0.33e-3


def filter_lesson():
    out, rows, best = [], [], (0, 0)
    for i in range(121):
        d = 1e-8 * 10 ** (i / 50)
        e = a.fibre(d, FILTER["d_f"], FILTER["c"], FILTER["U"], FILTER["T"], FILTER["P"])
        pen = a.penetration(sum(e), FILTER["d_f"], FILTER["c"], THICK)
        rows.append((d * 1e6, e[0] + 1e-9, e[1] + e[3] + 1e-9, sum(e), 100 * pen))
        if pen > best[1]:
            best = (d, pen)
    out.append(f"most penetrating drop {best[0] * 1e6:.3f} um, penetration {best[1]:.4e}")
    for d in (0.01e-6, 0.03e-6, 0.1e-6, 0.13e-6, 0.3e-6, 1e-6):
        e = a.fibre(d, FILTER["d_f"], FILTER["c"], FILTER["U"], FILTER["T"], FILTER["P"])
        s = sum(e)
        out.append(f"d {d * 1e6:.2f} um: diffusion {e[0]:.4f}, interception {e[1]:.4f}, both {e[2]:.4f}, inertia "
                   f"{e[3]:.4f}, sum {s:.4f}; slip {a.slip(d, FILTER['T'], FILTER['P']):.3f}; penetration "
                   f"{a.penetration(s, FILTER['d_f'], FILTER['c'], THICK):.3e}")
    N = 4 * FILTER["c"] * THICK / (math.pi * FILTER["d_f"] * (1 - FILTER["c"]))
    out.append(f"4 c L / (pi d_f (1-c)) = {N:.2f}; Ku {-0.5 * math.log(.06) - .75 - .25 * .06**2 + .06:.4f}")
    dp = a.layer_drop(FILTER["d_f"], FILTER["c"], THICK, FILTER["U"], FILTER["T"])
    out.append(f"dry drop of the layer {dp:.0f} Pa = {dp / 100:.0f} mbar at {FILTER['U']} m/s")
    for U in (0.05, 0.10, 0.20):
        pens = []
        for i in range(121):
            d = 1e-8 * 10 ** (i / 50)
            e = a.fibre(d, FILTER["d_f"], FILTER["c"], U, FILTER["T"], FILTER["P"])
            pens.append((a.penetration(sum(e), FILTER["d_f"], FILTER["c"], THICK), d))
        out.append(f"U {U} m/s: most penetrating {max(pens)[1] * 1e6:.3f} um, penetration {max(pens)[0]:.3e}")
    # hand case of the lesson: half of the drops stop in each layer
    out.append(f"ten layers that each stop half: {0.5**10:.5f}")
    save("g_filter", out)
    table("fibre", ["d", "diff", "inter", "sum", "pen"], rows)


def oil_lesson():
    need = FEED * a.P0 / BAR * 293.15 / T0
    out = [f"flow at 1 bar, 20 C: {need:.1f} m3/h"]
    for c in (3.0, 0.1, 0.01, 0.003):
        g = need * c / 1000
        out.append(f"{c} mg/m3: {g:.4f} g/h = {g * 8.76:.4f} kg/yr; in 40000 h {g * 40:.3f} kg")
    h = a.heat_from_ratio(20, 40, 20)
    out.append(f"factor 20 from 20 to 40 C means {h / 1000:.1f} kJ/mol")
    for heat in (102e3, h, 142e3):
        out.append(f"heat {heat / 1000:.0f} kJ/mol: 52/21 C {a.vapour_ratio(52, 21, heat):.1f}; 3/21 C "
                   f"{a.vapour_ratio(3, 21, heat):.3f}; 40/20 {a.vapour_ratio(40, 20, heat):.1f}; 10 K at 30 C "
                   f"{a.vapour_ratio(35, 25, heat):.2f}")
    P1, t1, pw = site(H)
    w1, w3 = a.omega(site(H, "wet")[2], P1), a.omega(a.psat(3), P1 + P_G * BAR)
    n = FEED * a.MOL_NM3 / 3600
    water = n * a.MW * 3.6 * (w1 - w3)
    hot = n * a.MW * 3.6 * (a.omega(pw, P1) - w3)
    out.append(f"condensate {water:.2f} kg/h in the wet night, {hot:.2f} on the hot day; oil 3 mg/m3: "
               f"{need * 3 / water:.0f} and {need * 3 / hot:.0f} mg per kg of water")
    for cv in (0.05, 0.5, 3.0, 3.5):
        out.append(f"carbon 50 kg, 0.10 of its mass, vapour {cv} mg/m3: {50 * 0.1 / (cv * 1e-6 * need):.0f} h")
    save("h_oil", out)
    table("oil", ["t", "r"], [(t, a.vapour_ratio(t, 21, h)) for t in range(3, 57)])


def pressure_lesson():
    P1, t1, _ = site(H)
    P2 = P1 + P_G * BAR
    out = []
    psi = 6894.757
    for name, p1, p2 in (("Herat line", P1, P2), ("100 psig at the sea", 101325.0, 101325 + 100 * psi)):
        s, i = a.pressure_price(p1, p2), a.isothermal_price(p1, p2)
        out.append(f"{name}: ratio {p2 / p1:.2f}; one stage {100 * s * BAR:.2f} % per bar, isothermal "
                   f"{100 * i * BAR:.2f}; per 2 psi {100 * s * 2 * psi:.2f} and {100 * i * 2 * psi:.2f} %")
    need = FEED * a.P0 / BAR * 293.15 / T0
    # pressure drop at constant K: dp ~ rho v^2 ~ n^2 T / P; the dryer sheet is at 486 m3/h, 35 C, 8 bar
    plate = need / FACTOR["dryer"]
    dry = 0.18 * (need / plate) ** 2 * (325.15 / 308.15) * (8e5 / P2)
    out.append(f"dryer drop, same type and size {plate:.0f} m3/h: {dry * 1000:.0f} mbar; the 486 one "
               f"{0.18 * (need / 486) ** 2 * (325.15 / 308.15) * (8e5 / P2) * 1000:.0f} mbar")
    steps = [("cooler and separator", 0.05, 0.05), ("coarse coalescing filter", 0.08, 0.25), ("dryer", 0.05, 0.05), ("fine coalescing filter", 0.08, 0.35),
             ("carbon and dust filter", 0.10, 0.20), ("pipe to the receiver", 0.05, 0.05)]
    c1 = c2 = P_G
    ladder = [(0, c1, c2)]
    for k, (name, new, old) in enumerate(steps, 1):
        c1, c2 = c1 - new, c2 - old
        ladder.append((k, c1, c2))
        out.append(f"{name}: new {new:.2f}, end of life {old:.2f}; after it {c1:.2f} / {c2:.2f} bar gauge")
    s = a.pressure_price(P1, P2) * BAR
    n = FEED * a.MOL_NM3 / 3600
    kw = a.t5.stage_work(t1 + T0, P2 / P1) / ETA * n / 1000
    out.append(f"sum {P_G - c1:.2f} / {P_G - c2:.2f} bar; price {100 * s:.2f} % per bar; {kw:.1f} kW: "
               f"{kw * s * (c1 - c2):.2f} kW for the extra {c1 - c2:.2f} bar = {kw * s * (c1 - c2) * 8760:.0f} kWh/yr")
    # the lowest set point: 6 bar absolute at the beds + swing of the receiver + drops at end of life
    low = (6e5 - P1) / BAR + 0.3 + P_G - c2
    f = a.interpolate(low, P_IN, F_P)
    out.append(f"set point {low:.2f} bar gauge (6 bar absolute at the beds = {(6e5 - P1) / BAR:.2f} gauge); work "
               f"{a.t5.stage_work(t1 + T0, (P1 + low * BAR) / P1) / a.t5.stage_work(t1 + T0, P2 / P1):.4f} of that at "
               f"{P_G}; dryer factor {f:.3f} against {a.interpolate(P_G, P_IN, F_P):.3f}, plate "
               f"{need / FACTOR['dryer'] * a.interpolate(P_G, P_IN, F_P) / f:.0f} m3/h")
    base = a.t5.stage_work(t1 + T0, P2 / P1)
    for x in (low, low + 0.25, low + 0.5):
        out.append(f"   at {x:.2f} bar gauge: work {a.t5.stage_work(t1 + T0, (P1 + x * BAR) / P1) / base:.3f}")
    # plate of the dryer: factor at the pressure in front of it, read as absolute minus 1 bar
    ft, fa = a.interpolate(t1 + COOLER, T_IN, F_IN), a.interpolate(t1, T_AMB, F_AMB)
    loaded = plate_moles() * R * 293.15 / BAR * 3600
    g = low + P1 / BAR - 0.05 - 0.25 - 1.0
    fp = a.interpolate(g, P_IN, F_P)
    out.append(f"dryer inlet {g:.2f} bar on the scale of the sheet: f_p {fp:.4f}, factor {ft * fa * fp:.4f}; plate for the beds "
               f"{need / (ft * fa * fp):.0f}, with the lost air ({need / (1 - LOSS):.0f} m3/h) "
               f"{need / (1 - LOSS) / (ft * fa * fp):.0f}, for all the air of the compressor ({loaded:.0f} m3/h) "
               f"{loaded / (ft * fa * fp):.0f} m3/h")
    # the project line: published values of companion/design
    flow, fac = read("design", "dryer_flow"), read("design", "dryer_factor")
    all_air = flow * read("design", "compressor_suction_flow") / (read("design", "compressor_suction_needed") * (1 - TOL))
    g = read("design", "compressor_discharge_pressure") - 0.30 - 1.0
    fp = a.interpolate(g, P_IN, F_P)
    hot, warm = a.interpolate(t1 + 12, T_IN, F_IN), a.interpolate(t1 + 2, T_AMB, F_AMB)
    room = flow / (hot * warm * fp)
    plate = read("design", "dryer_plate")
    out.append(f"project: dryer inlet {g:.2f} bar on the sheet, f_p {fp:.3f}; {flow:.0f} m3/h needs {flow / fac:.0f}; all the air "
               f"of the compressor {all_air:.0f} m3/h needs {all_air / fac:.0f}; cooler and condenser fed from a room of 44 C: "
               f"{room:.0f} m3/h")
    out.append(f"   published: {read('design', 'dryer_plate_needed'):.0f}, {read('design', 'dryer_plate_full_flow'):.0f}, "
               f"{read('design', 'dryer_plate_room_air'):.0f} m3/h; chosen {plate:.0f}, with room air it dries "
               f"{plate:.0f} x {hot * warm * fp:.3f} = {plate * hot * warm * fp:.0f} m3/h = "
               f"{100 * plate * hot * warm * fp / flow:.0f} % of the need")
    # air to the beds: the outlet of the dryer is colder than its inlet
    t2, beds = read("design", "dryer_inlet_temperature"), read("design", "bed_air_temperature_hot")
    share = (t2 - beds) * (t2 - 3) / 32
    out.append(f"   air to the beds {t2:.0f} - {t2 - beds:.2f} = {beds:.2f} C; approach in proportion to T1 - T3: "
               f"{share:.1f} K, {t2 - share:.1f} C")
    # the pulse of the project cycle, from the valve model of companion/design
    _, flows = equipment.feed_profile()
    mean = sum(flows) / len(flows)
    above = [f / mean for f in flows if f > mean]
    sec, high = 0.05 * len(above), sum(above) / len(above)
    vol = R * (beds + T0) * (high - 1) * sec * mean / (0.3 * BAR)
    out.append(f"   receiver: peak/mean {max(flows) / mean:.3f}; above the mean for {sec:.1f} s, mean of that part {high:.3f}; "
               f"({high:.3f} - 1) x {sec:.1f} = {(high - 1) * sec:.2f} s of {mean:.3f} mol/s at {beds + T0:.1f} K; V {vol:.2f} m3; "
               f"published {read('design', 'air_receiver_volume_needed')}; the pulse of the example gives {5.25 * read('design', 'feed_flow') / 400:.2f}")
    # fixed speed against variable speed at the mean use of the design day
    x0 = read("design", "compressor_idle_share")
    day = equipment.energy(read("design", "demand_design_average") / read("design", "train_capacity"))
    x, c, b = day["loaded"], *a.straight([(q / VSD[0][0], p / VSD[0][1]) for q, p in VSD])
    w1 = day["screw"] / a.load_unload(x, x0)
    lu, vsd = a.load_unload(x, x0), 1.04 / (c + b) * (c + b * x)
    out.append(f"   mean temperature {outdoor.conditions('herat')['temperature_mean']:.1f} C: full product needs "
               f"{equipment.energy(1.0)['loaded'] * equipment.PLATE:.0f} of {equipment.PLATE:.0f} m3/h, x {equipment.energy(1.0)['loaded']:.3f}; "
               f"variable speed saves {-equipment.energy(1.0)['vsd']:.2f} kW there")
    out.append(f"   mean use x {x:.3f}, full power {w1:.1f} kW: load/unload {lu:.4f}, variable speed {vsd:.4f}, saves "
               f"{w1 * (lu - vsd):.2f} kW = {w1 * (lu - vsd) * 8760:.0f} kWh/yr; published {read('design', 'compressor_vsd_saving')}")
    save("i_pressure", out)
    table("ladder", ["k", "new", "old"], ladder)


def examples():
    out = []
    P1, t1, pw = site(K)
    n, need = FEED * a.MOL_NM3 / 3600, FEED * a.P0 / BAR * 293.15 / T0
    r = (P1 + P_G * BAR) / P1
    w = a.t5.stage_work(t1 + T0, r)
    out.append(f"example 1: r {r:.3f}, ideal {w:.0f} J/mol, real {w / ETA:.0f}, power {w / ETA * n / 1000:.1f} kW, "
               f"{w / ETA * n / FEED / 1000:.4f} kWh/Nm3 of air; r^k {r**a.K:.4f}")
    r2 = (P1 + P_G * BAR) / (P1 - DP_FILTER)
    out.append(f"   behind the intake filter: r {r2:.3f}, power {a.t5.stage_work(t1 + T0, r2) / ETA * n / 1000:.1f} kW")
    fp, fa = a.interpolate(P_G, P_IN, F_P), a.interpolate(t1, T_AMB, F_AMB)
    for rise in (10, 15):
        ft = a.interpolate(t1 + rise, T_IN, F_IN)
        out.append(f"example 2, Kabul, inlet {t1 + rise:.0f}: {ft:.3f} x {fa:.3f} x {fp:.3f} = {ft * fa * fp:.4f}; plate "
                   f"{need / (ft * fa * fp):.0f} m3/h")
    m = 2 * 0.5e-6 * need * 8000 / 0.10
    v = n * R * (35 + T0) / 8.2e5
    out.append(f"example 3: carbon {m:.1f} kg, {m / 500 * 1000:.0f} l; gas {v * 1000:.1f} l/s, contact "
               f"{m / 500 / v:.2f} s; oil taken {0.5e-6 * need * 8000:.2f} kg")
    P, t, p = site(K, "wet")
    out.append(f"ex 1: Kabul wet {P:.0f} {t:.1f} {p:.0f}: {a.intake(FEED, P, t, p):.1f} m3/h; water ratio "
               f"{P / (P - p):.4f}")
    y, g, z = constant("air_oxygen"), (1 - RECOVERY) / (1 - 1 / AIR_FACTOR), 0.204
    out.append(f"ex 2: y_air {y}, g {g:.3f}, x {(y - z) / (y - g * z):.4f}")
    for x0 in (IDLE, 0.35):
        out.append(f"ex 3: x0 {x0:.3f}, x 0.6: {a.load_unload(0.6, x0):.3f}; e/e1 {a.load_unload(0.6, x0) / 0.6:.3f}")
    tl, tu = a.cycle_times(1.0, 5e4, 325.15, plate_moles(), 3.0)
    out.append(f"ex 4: n_c {plate_moles():.3f}, stored {5e4 / (R * 325.15):.2f} mol, loaded {tl:.1f}, unloaded {tu:.1f} s,"
               f" {3600 / (tl + tu):.0f} per hour; V for 40 s unloaded {40 * 3 * R * 325.15 / 5e4:.2f} m3")
    pwc = 0.65 * a.psat(35)
    w1, w2 = a.omega(pwc, 101325.0), a.omega(a.psat(45), 101325 + 7.5e5)
    kg = n * a.MW * 3.6 * (w1 - w2)
    out.append(f"ex 5: p_w {pwc:.0f}, omega {w1:.4f} {w2:.4f}, {kg:.2f} kg/h, {24 * kg:.0f} kg/day, 20 l in "
               f"{20 / kg:.1f} h")
    f = 0.67 * 0.95 * 0.93
    out.append(f"ex 6: {f:.4f}, plate {need / f:.0f}")
    least = P1 / (P1 + 5e5)
    out.append(f"ex 7: least {least:.4f}, x1.5 {1.5 * least:.4f}, compressor {1 / (1 - 1.5 * least):.3f}")
    pen = 0.02 + 0.98 * 1e-4
    out.append(f"ex 8: bypass 2 %: {pen:.5f}, {pen / 1e-4:.0f} times; ln {math.log(1e4):.2f}")
    h = a.heat_from_ratio(20, 40, 20)
    out.append(f"ex 9: 45/30 C {a.vapour_ratio(45, 30, h):.2f}")
    s = a.pressure_price(site(H)[0], site(H)[0] + P_G * BAR) * BAR
    kw = a.t5.stage_work(t1 + 7 + T0, (site(H)[0] + P_G * BAR) / site(H)[0]) / ETA * n / 1000
    out.append(f"ex 10: 0.4 bar extra: {100 * s * 0.4:.2f} %, {kw * s * 0.4:.2f} kW, {kw * s * 0.4 * 8760:.0f} kWh/yr, "
               f"{kw * s * 0.4 * 8760 * PRICE:.0f} a year")
    save("j_examples", out)


def handover():
    P1, t1, pw = site(H)
    c, b = a.straight([(q / VSD[0][0], p / VSD[0][1]) for q, p in VSD])
    need = FEED * a.P0 / BAR * 293.15 / T0
    publish("ch24", {
        "idle_share_screw": rec(IDLE, "", "power at zero flow / rated power, CAGI sheet GA 250-5.2"),
        "vsd_intercept": rec(c, "", "power fraction = a + b x: a, from six points of GA45VSD-175AP"),
        "vsd_slope": rec(b, "", "power fraction = a + b x: b"),
        "dryer_factor_herat": rec(FACTOR["dryer"], "", "refrigerated dryer, 52 C inlet, 42 C room, 7.5 bar gauge"),
        "dryer_plate_herat": rec(need / FACTOR["dryer"], "m3/h", "plate capacity at 20 C, 1 bar"),
        "pressure_price_herat": rec(100 * a.pressure_price(P1, P1 + P_G * BAR) * BAR, "%/bar",
                                    "d ln w / dP2, one stage, 7.5 bar gauge"),
        "plate_over_intake": rec(a.plate(1, P1, t1, pw, DP_FILTER, LOSS, TOL) / a.intake(1, P1, t1, pw), "",
                                 "intake filter 15 mbar, 3 % lost, 5 % tolerance"),
        "oil_vapour_heat": rec(a.heat_from_ratio(20, 40, 20) / 1000, "kJ/mol",
                               "from the factor 20 between 20 and 40 C of Atlas Copco"),
    })


def main():
    intake_lesson()
    control_lesson()
    receiver_lesson()
    water_lesson()
    app, need, factor, cap = dryer_lesson()
    dewpoint_lesson()
    filter_lesson()
    oil_lesson()
    pressure_lesson()
    examples()
    handover()


if __name__ == "__main__":
    main()
