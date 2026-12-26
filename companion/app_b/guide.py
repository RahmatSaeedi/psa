"""Appendix B: every number, table and curve, from the stored runs.

    python companion/app_b/guide.py            (seconds; runs.py must have run)
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, read, write_output  # noqa: E402
from ch06.gasflow import lift_velocity  # noqa: E402
from psa import physics as ph  # noqa: E402
from psa.breakthrough import breakthrough  # noqa: E402
from psa.parameters import AIR, MOL_PER_NM3, R, Bed, Cycle, Sorbent  # noqa: E402

from app_b.report import normal_flow  # noqa: E402

DATA = os.path.join(ROOT, "diagrams", "data")
M_AIR = 0.02896                               # kg/mol
BASE = Cycle()


def runs():
    with open(os.path.join(HERE, "expected", "runs.json"), encoding="utf-8") as fh:
        return json.load(fh)


def put(name, lines):
    """write_output with long lines folded."""
    write_output(__file__, name, [part for s in lines for part in
                                  (textwrap.wrap(s, 78, subsequent_indent="        ",
                                                 drop_whitespace=False) or [""])])


def table(name, header, rows):
    with open(os.path.join(DATA, name + ".csv"), "w", newline="\n", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([v if isinstance(v, (str, int)) else "%.6g" % v for v in r] for r in rows)


# ---- lesson a: what should come out ----------------------------------------
def nitrogen_estimate(dq, length, half, recovery, purity=0.93):
    """Product, mol/(s m2), if every kg takes up dq mol of N2 per cycle and
    all nitrogen of the feed ends in the waste."""
    s, b = BASE.sorbent, BASE.bed
    mass = (1 - b.eps_b) * s.pellet_density * length      # kg per m2 of one bed
    feed = mass * dq / AIR[0] / half
    return mass, feed, recovery * AIR[1] * feed / purity


# ---- lesson c: valve sizes ---------------------------------------------------
def throat(C, area, T=298.15):
    """Effective throat area (m2) of a choked valve of size C: Ch 6."""
    return C * area * math.sqrt(M_AIR * R * T) / 0.685


def flow_number(C, area, xT=0.7, T=298.15):
    """K_v (m3/h) whose choked flow is C x area x pressure: Ch 6."""
    kg_per_hour_per_pa = math.sqrt(1000) * 2 / 3 * math.sqrt(1e-5 * xT * M_AIR / (R * T))
    return 3600 * M_AIR * C * area / kg_per_hour_per_pa


# ---- lesson d: emptying time -------------------------------------------------
def held(P, y, T=298.15):
    """Moles in one m3 of bed, gas and loading, at equilibrium."""
    s, b = BASE.sorbent, BASE.bed
    eps = b.eps_b + (1 - b.eps_b) * s.eps_p
    q = ph.equilibrium(s, (np.array(y) * P)[:, None], T).sum()
    return eps * P / (R * T) + (1 - b.eps_b) * s.pellet_density * q


def emptying_time(P1, P2, C, length, y=(0.9, 0.095, 0.005)):
    return length * (held(P1, y) - held(P2, y)) / (P1 - P2) / C


# ---- lesson d: does the opening valve lift the bed? ---------------------------
def opening(C, P_feed, P, T=298.15):
    """Superficial velocity (m/s) of a choked feed valve into a bed at P, and
    its ratio to the smallest fluidising velocity of the same pellets (Ch 6)."""
    s, b = BASE.sorbent, BASE.bed
    u = C * P_feed * R * T / P
    return u, u / lift_velocity(P, T, s.d_p, b.eps_b, s.pellet_density)


# ---- lesson e: how long heat needs to leave -----------------------------------
def heat_time(j, length):
    """s until a temperature front has crossed a bed that gives j/2 net."""
    s, bed = BASE.sorbent, BASE.bed
    mass = (1 - bed.eps_b) * s.pellet_density * length
    return 2 * mass * s.cp / (j * constant("heat_capacity_o2"))


# ---- lesson e: how far is the end? -------------------------------------------
# [start: aitken]
def limit(x0, x1, x2):
    """Limit of a series whose distance to the end shrinks by one factor.
    x0, x1, x2: three values at equal intervals. Returns (limit, factor)."""
    factor = (x2 - x1) / (x1 - x0)
    return x2 + (x2 - x1) * factor / (1 - factor), factor
# [end: aitken]


def history(name):
    path = os.path.join(HERE, "expected", f"history_{name}.csv")
    return np.genfromtxt(path, delimiter=",", names=True)


# ---- lesson f: grid ------------------------------------------------------------
# [start: order]
def grid_limit(v1, v2, v3):
    """Values on N, 2N and 4N cells -> (order p, value for N -> infinity)."""
    ratio = (v2 - v1) / (v3 - v2)
    return math.log2(ratio), v3 + (v3 - v2) / (ratio - 1)
# [end: order]


# ---- the lessons -----------------------------------------------------------------
def lesson_a(z):
    dq = read("ch09", "working_capacity_n2_with_heat")                   # mmol/g = mol/kg
    b = z["base"]
    mass, feed, product = nitrogen_estimate(dq, 1.2, 43.0, b["recovery"])
    out = [f"mol per Nm3 {MOL_PER_NM3:.3f}; bed density {mass / 1.2:.1f} kg/m3, {mass:.1f} kg/m2",
           f"dq {dq:.4f} mol/kg; nitrogen per half cycle {mass * dq:.1f} mol/m2",
           f"feed by hand {feed:.2f}, program {b['feed']:.2f} mol/(s m2)",
           f"product by hand {product:.3f}, program {b['product']:.3f}",
           f"product if recovery were 1: {product / b['recovery']:.2f}",
           "waste nitrogen of the program per kg and cycle: "
           f"{(AIR[0] * b['feed'] - (1 - b['purity'] - b['argon']) * b['product']) * 43 / mass:.3f} mol/kg",
           f"air: {AIR}"]
    put("a_first_run", out)


def lesson_b(z):
    out = []
    for k in ("base", "echo", "own default valves", "own", "own 40 cells"):
        r = z[k]
        d = 0.5 if k == "base" else 0.6
        ratio = r["recovery"] * AIR[1] / r["purity"]
        mass = r["bed_size"] * r["nm3h"]
        out.append(f"{k:20s} j {r['product']:.3f} Nm3/h {normal_flow(r['product'], d):6.2f}"
                   f" O2 {100 * r['purity']:.2f} Ar {100 * r['argon']:.2f}"
                   f" rec {100 * r['recovery']:.1f}")
        out.append(f"    air/product {r['air_ratio']:.2f} by balance {1 / ratio:.2f}; bed size"
                   f" {r['bed_size']:.2f}; both beds {mass:.0f} kg; {r['energy']:.3f} kWh")
        out.append(f"    productivity {1000 * r['productivity']:.3f} mmol/(kg s), BSF"
                   f" {1 / (86.4 * 0.0319988 * r['productivity']):.0f} kg/(t/day);"
                   f" halves {r['halves']} {r['steady']}")
    put("b_outputs", out)


def lesson_c():
    out = ["valve      C mol/(s Pa m2)  throat mm  Kv m3/h   (one bed of 0.5 m, 298 K)"]
    A = BASE.bed.area
    for name in ("C_feed", "C_waste", "C_product", "C_purge", "C_eq"):
        C = getattr(BASE, name)
        out.append(f"{name:10s}  {C:.2e}       {2000 * math.sqrt(throat(C, A) / math.pi):6.1f}"
                   f"    {flow_number(C, A):6.2f}")
    C40 = BASE.C_feed * 40 / flow_number(BASE.C_feed, A)
    out.append(f"Kv 40 passes {C40 * A * 6e5:.1f} mol/s of air from 6 bar (chapter 6: 43.7)")
    out.append(f"sqrt(MRT) {math.sqrt(M_AIR * R * 298.15):.3f}; area {A:.4f} m2")
    put("c_valves", out)


def lesson_d(z):
    a = emptying_time(z["base"]["P_equal"], 1.2e5, BASE.C_waste, 1.2)
    out = [f"held at {z['base']['P_equal'] / 1e5:.2f} bar {held(z['base']['P_equal'], (.9, .095, .005)):.0f},"
           f" at 1.2 bar {held(1.2e5, (.9, .095, .005)):.0f} mol/m3; time constant {a:.1f} s",
           "", "scaling law against runs (j in mol/(s m2), 20 cells)"]
    b, o = z["base"], z["own"]
    for name, r, guess in (
            ("base pressures, 1.5 m, valves x 1.25", z["base long"], 1.25 * b["product"]),
            ("own case, 2.5 m, valves x 2.08", z["own 2.5 m"], o["product"] * 2.5 / 1.5),
            ("own case, 1.5 m, times x 1.25", z["own slow"], o["product"] / 1.25)):
        out.append(f"{name:38s} law {guess:.3f} run {r['product']:.3f} {100 * (r['product'] / guess - 1):+.1f} %")
    rows, L0 = [], {}
    for x in (0.8, 1.2, 1.5, 2.0, 2.5, 3.5):
        g = z["own" if x == 1.5 else "own 2.5 m" if x == 2.5 else f"L {x} grown"]
        f = z["L 1.2 grown" if x == 1.2 else "own default valves" if x == 1.5 else f"L {x} fixed"]
        L0[x] = g
        rows.append((x, o["nm3h"] * x / 1.5, g["nm3h"], f["nm3h"]))
        out.append(f"L {x}: law {rows[-1][1]:.1f}, valves grown {g['nm3h']:.1f} ({g['steady']}, u {g['u_up']:.2f}"
                   f" {g['u_down']:.2f}), fixed {f['nm3h']:.1f} ({f['steady']}) Nm3/h")
    out += ["", "2.5 m, 93 %, some valves grown (x 2.08), the others of the base case"]
    for name, k in (("none", "L 2.5 fixed"), ("feed", "L 2.5 feed grown"), ("waste", "L 2.5 waste grown"),
                    ("feed and waste", "L 2.5 both grown"), ("all five", "own 2.5 m")):
        r = z[k]
        out.append(f"  {name:15s} {r['nm3h']:6.2f} Nm3/h, mean bed pressure {r['P_low'] / 1e5:.2f} to"
                   f" {r['P_high'] / 1e5:.2f} bar {r['steady']}")
    r = z["L 3.5 grown, friction 5 %"]
    out.append(f"3.5 m, all grown, 5 % of the friction: {r['nm3h']:.1f} ({r['steady']}); law {o['nm3h'] * 3.5 / 1.5:.1f},"
               f" full friction {z['L 3.5 grown']['nm3h']:.1f} Nm3/h")
    out += ["", "upward velocity over the smallest fluidising velocity"]
    first = z["lift one stage"]["P_open"]
    for name, C, P in (("full valve at the start", 6.25e-5, first), ("small valve at the start", 3.4e-5, first),
                       ("0.7 m x 2 m, full valve", BASE.C_feed * 2 / 1.2, first)):
        u, ratio = opening(C, 5.5e5, P)
        out.append(f"  by hand, {name}: P {P / 1e5:.2f} bar, u {u:.3f} m/s, u_mf {u / ratio:.3f}, ratio {ratio:.2f}")
    part = ph.valve_flow(6.25e-5, 5.5e5, 4.0e5) / 5.5e5       # no longer choked
    u, ratio = opening(part, 5.5e5, 4.0e5)
    out.append(f"  by hand, full valve at 4.0 bar: flow {part * 5.5e5:.1f} mol/(s m2), u {u:.3f},"
               f" u_mf {u / ratio:.3f}, ratio {ratio:.2f}")
    top = o["P_high"]
    for C in (7.5e-5, 4.5e-5):
        u = C * R * 298.15
        out.append(f"  by hand, equalising {C:.1e} at {top / 1e5:.2f} bar: u {u:.3f}, ratio"
                   f" {u * opening(1, 1, top)[1] / opening(1, 1, top)[0]:.2f}")
    for k in ("lift one stage", "lift two stages", "lift late", "lift gentle", "lift gentle 40", "lift 2.5 m"):
        r = z[k]
        out.append(f"  {k:16s} {r['nm3h']:.2f} Nm3/h O2 {100 * r['purity']:.2f} recovery {100 * r['recovery']:.1f}"
                   f" start {r['P_open'] / 1e5:.2f} bar; " + ", ".join(f"{a} {b:.2f}" for a, b in r["lift"].items())
                   + f" u {r['u_up']:.2f} {r['u_down']:.2f} {r['steady']}")
    table("app-b-length", ("L", "law", "grown", "fixed"), rows)
    put("d_length", out)


def lesson_e(z):
    out = []
    end = z["own"]["recovery"]
    for name in ("cold_plain", "cold_leap", "stored_plain"):
        h = history(name)
        step = max(1, len(h) // 300)
        table("app-b-" + name.replace("_", "-"), ("n", "recovery", "T", "purity"),
              [(int(r["n"]), 100 * r["recovery"], r["T_mean"] - 273.15, 100 * r["purity"])
               for r in h[::step] if r["n"] >= 30])
        out.append(name)
        for n in (20, 40, 100, 200, 300, 400, 500, 600, 1000, 1500):
            if n <= len(h):
                r = h[n - 1]
                out.append(f"  half {n:4d}: O2 {100 * r['purity']:.2f} recovery {100 * r['recovery']:.2f}"
                           f" T {r['T_mean'] - 273.15:.2f}")
    x = [history("cold_plain")["T_mean"][k - 1] - 273.15 for k in (400, 500, 600)]
    out.append(f"cold plain, T at 400, 500, 600: factor {limit(*x)[1]:.2f} (above 1: no limit yet)")
    out.append(f"example: 0.03 K per cycle, factor 0.99: missing {0.03 * 0.99 / 0.01:.2f} K")
    for k, L in (("own", 1.5), ("base", 1.2)):
        t = heat_time(z[k]["product"], L)
        out.append(f"{k}: heat needs {t:.0f} s = {t / 3600:.1f} h = {t / 43:.0f} half cycles")
    out.append(f"stored start, with leaps: recovery {100 * end:.2f}, T "
               f"{history('own')['T_mean'][-1] - 273.15:.2f}")
    for k in ("own", "cold plain", "cold leap", "stored plain"):
        r = z[k]
        out.append(f"{k:14s} {r['nm3h']:.2f} Nm3/h rec {100 * r['recovery']:.2f} halves {r['halves']}"
                   f" {r['steady']} drift {r['T_drift']:.3f} stored {r['stored']:.1e} Tmax {r['T_max'] - 273.15:.1f}")
    put("e_steady", out)


def lesson_f(z):
    v = {20: z["own"]["nm3h"], **{n: z[f"own {n} cells"]["nm3h"] for n in (15, 30, 40, 60)}}
    out = [f"{n:3d} cells {v[n]:.2f} Nm3/h recovery "
           f"{100 * z['own' if n == 20 else f'own {n} cells']['recovery']:.2f}"
           f" {z['own' if n == 20 else f'own {n} cells']['steady']}" for n in sorted(v)]
    p, end = grid_limit(v[15], v[30], v[60])
    out.append(f"15, 30, 60: order {p:.2f}, limit {end:.2f}")
    for n in sorted(v):
        out.append(f"  error of {n} cells {v[n] - end:+.2f} Nm3/h = {100 * (v[n] / end - 1):+.1f} %")
    table("app-b-grid", ("x", "flow"), [(1 / n, v[n]) for n in sorted(v)])
    table("app-b-gridline", ("x", "flow"),
          [(x, end - (end - v[15]) * (15 * x)**p) for x in np.linspace(0, 1 / 14, 40)])
    base = {15: 57.48, 30: 60.69, 60: 61.24}                 # grid.txt of companion/psa
    out.append("base case, recovery: order %.2f, limit %.2f" % grid_limit(*base.values()))
    put("f_grid", out)
    return end


LABEL = {"d_p": (1.6e-3, 0.2e-3), "pore_radius": (1.5e-7, 0.85e-7), "qmax": (1.0, 0.06),
         "b_N": (1.0, 0.05), "eps_b": (0.39, 0.02), "peclet": (2.0, 1.25)}


def lesson_g(z, end):
    o, out, total, rows = z["own"]["nm3h"], [], 0.0, []
    for i, (k, (x, u)) in enumerate(LABEL.items()):
        lo, hi = z[k + " low"], z[k + " high"]
        half = (hi["nm3h"] - lo["nm3h"]) / 2
        total += half**2
        rows.append((i, k, lo["nm3h"] - o, hi["nm3h"] - o))
        out.append(f"{k:12s} {lo['nm3h']:.2f} {hi['nm3h']:.2f} half {half:+.2f} Nm3/h, relative"
                   f" {half / o / (u / x):+.2f}  {lo['steady']} {hi['steady']}")
    u = math.sqrt(total)
    rows.sort(key=lambda r: max(abs(r[2]), abs(r[3])))
    table("app-b-inputs", ("i", "name", "low", "high"),
          [(n, r[1].replace("_", "-"), r[2], r[3]) for n, r in enumerate(rows)])
    out += [f"combined {u:.2f} Nm3/h = {100 * u / o:.1f} %; at the grid limit {end:.1f} +- "
            f"{2 * u / o * end:.1f} (k = 2): {end * (1 - 2 * u / o):.1f} to {end * (1 + 2 * u / o):.1f}", ""]
    for k in ("selectivity", "feed 15 C", "feed 40 C", "wall 5", "purity 0.90", "purity 0.95"):
        r = z[k]
        out.append(f"{k:12s} {r['nm3h']:.2f} Nm3/h ({100 * (r['nm3h'] / o - 1):+.1f} %) recovery"
                   f" {100 * r['recovery']:.1f} T {r['T_min'] - 273.15:.0f}..{r['T_max'] - 273.15:.0f}"
                   f" {r['energy']:.2f} kWh {r['steady']}")
    put("g_inputs", out)
    return u / o


def lesson_h(z, end, spread):
    valve = z["lift gentle"]["nm3h"] / z["lift one stage"]["nm3h"]
    final = valve * end
    fine = z["lift gentle 40"]["nm3h"] / z["own 40 cells"]["nm3h"]
    out = [f"two-stage valve and slow equalising: factor {valve:.3f} on 20 cells, {fine:.3f} on 40",
           f"product {final:.1f} Nm3/h, {final * (1 - 2 * spread):.1f} to {final * (1 + 2 * spread):.1f} (k = 2)",
           f"with the factors of Ch 22 (0.921 or 0.845, 0.879, 0.91): {final * .921 * .879 * .91:.1f} or"
           f" {final * .845 * .879 * .91:.1f}", "","published experiment, feed 16 L/min; measured 92.6 % at 1.2 L/min"]
    flows = (1.2, 1.5, 1.6, 2.0, 2.2, 2.4, 2.6)
    y = [z[f"sun {q}"]["purity"] for q in flows]
    for q, v in zip(flows, y):
        out.append(f"  product {q}: computed {v:.2f} % recovery {z[f'sun {q}']['recovery']:.1f}"
                   f" unsteady {z[f'sun {q}']['stored']:.1e}, {z[f'sun {q}']['halves']:.0f} half cycles,"
                   f" steady {bool(z[f'sun {q}']['steady'])}")
    q = float(np.interp(-92.6, [-v for v in y], flows))
    out.append(f"computed 92.6 % at {q:.2f} L/min: ratio measured/computed {1.2 / q:.2f};"
               f" times {final:.1f}: {1.2 / q * final:.1f} Nm3/h")
    p = z["sun 1.6 plain"]
    out.append(f"product 1.6 again without moving the temperature: {p['purity']:.2f} %, {p['halves']:.0f} half cycles")
    for w in (0.8, 1.2, 1.6):
        out.append(f"  weak selectivity, product {w}: {z[f'sun weak {w}']['purity']:.2f}")
    r = z["purity 0.96"]
    out.append(f"asked for 96 %: flow {r['nm3h']:.4f} Nm3/h, purity {100 * r['purity']:.2f}, {r['steady']}")
    put("h_limits", out)
    return 1.2 / q


def lesson_m():
    """Example 1: one bed, by the balance of nitrogen and by the program."""
    out = []
    for name, s in (("no change of temperature", Sorbent(cp=1e9)), ("real heat capacity", Sorbent())):
        b = breakthrough(sorbent=s, bed=Bed(length=1.0), flow=15.0, P=4e5, t_end=200.0, cells=60)
        stay = (b.moles_in - b.moles_out)[0] / (AIR[0] * 15.0)
        out.append(f"{name:26s} t_st {stay:.1f} s, 5 % N2 at {np.interp(0.05, b.y_out[0], b.t):.1f} s,"
                   f" hottest gas at the outlet {b.T_out.max() - 273.15:.1f} C")
    put("m_examples", out)


def main():
    z = runs()
    os.makedirs(DATA, exist_ok=True)
    lesson_a(z)
    lesson_b(z)
    lesson_c()
    lesson_d(z)
    lesson_e(z)
    end = lesson_f(z)
    spread = lesson_g(z, end)
    lesson_h(z, end, spread)
    lesson_m()


if __name__ == "__main__":
    main()
