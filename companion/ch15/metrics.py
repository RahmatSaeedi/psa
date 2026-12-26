"""Chapter 15: purity, flow, recovery, productivity and specific energy, with the
balances that connect them.

    python companion/ch15/metrics.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, publish, write_output  # noqa: E402
from ch09 import equilibrium as EQ  # noqa: E402

R = constant("gas_constant")
YN, YO, YA = constant("air_nitrogen"), constant("air_oxygen"), constant("air_argon")
ATM, TN = 101325.0, 273.15                    # reference state: 0 C, 101.325 kPa
CN = ATM / (R * TN)                           # mol per Nm3
M_O2 = constant("oxygen_molar_mass") / 1000   # kg/mol
RA = YA / YO                                  # mol argon per mol oxygen in air
YMAX = YO / (YO + YA)
XF = YN / (YO + YA)                           # mol N2 per mol (O2 + Ar) in air


# ---- lessons a and b: purity and flow -----------------------------------------
def mean_purity(pieces):
    """pieces = (time, molar flow, purity). Returns flow-weighted and time mean."""
    t = sum(p[0] for p in pieces)
    n = sum(p[0] * p[1] for p in pieces)
    return sum(a * b * c for a, b, c in pieces) / n, sum(a * c for a, _, c in pieces) / t


def by_difference(y_o2):
    """What '100 minus nitrogen' reports when argon keeps its ratio to oxygen."""
    return y_o2 * (1 + RA)


def normal_flow(v, p, t, p_water=0.0):
    """Nm3/h of dry gas from v (m3/h) at p, p_water (atm) and t (K)."""
    return v * (p - p_water) * TN / t


# ---- lesson c: recovery ----------------------------------------------------------
# [start: recovery]
def recovery(y_p, n_p, n_f, y_f=YO):
    """Oxygen in the product divided by oxygen in the feed."""
    return y_p * n_p / (y_f * n_f)


def feed_needed(y_p, n_p, psi, y_f=YO):
    return y_p * n_p / (y_f * psi)


def waste_purity(y_p, psi, y_f=YO):
    """Oxygen mole fraction of the waste, from the two balances."""
    return y_f * (1 - psi) / (1 - psi * y_f / y_p)


def recovery_from_analyses(y_p, y_w, y_f=YO):
    """No flow meter: recovery from three compositions."""
    return y_p * (y_f - y_w) / (y_f * (y_p - y_w))
# [end: recovery]


# ---- lesson d: where the oxygen goes -----------------------------------------
EPS_B, EPS_P = constant("lilsx_bed_void_fraction"), constant("lilsx_pellet_void")
RHO_P = constant("lilsx_pellet_density")
EPS_T = EPS_B + (1 - EPS_B) * EPS_P
RHO_B = (1 - EPS_B) * RHO_P
V_GAS = EPS_T / RHO_B                         # m3 of gas per kg of adsorbent


def gas_held(p, t):
    """mol of a gas in the voids of 1 kg of adsorbent, partial pressure p (atm)."""
    return p * ATM * V_GAS / (R * t)


def swing(p_high, low=(0.8, 0.2), mean=EQ.T0, heat=True):
    """One cycle of 1 kg between air at p_high (atm, total) and low = (N2, O2).
    Returns the four inventory changes: adsorbed N2, O2; gas N2, O2 (mol/kg)."""
    high = (YN * p_high, YO * p_high)
    if heat:
        dn, do, dt = EQ.thermal_swing(high, low, mean)
    else:
        a, b = EQ.loadings(*high, mean), EQ.loadings(*low, mean)
        dn, do, dt = a[0] - b[0], a[1] - b[1], 0.0
    gas = [gas_held(h, mean + dt / 2) - gas_held(w, mean - dt / 2) for h, w in zip(high, low)]
    return dn, do, *gas


# [start: ceiling]
def bed_balance(d_n2, d_o2, y_p=0.93, purge=0.0):
    """Feed and net product (mol per kg per cycle) of a cycle whose regeneration
    removes d_n2 and d_o2; `purge` = share of the gross oxygen used as purge."""
    y_n2 = 1 - y_p * (1 + RA)                 # nitrogen in the product
    # gross product G:  YN F = d_n2 + y_n2 G ;  YO F = d_o2 + y_p G
    gross = (YO * d_n2 - YN * d_o2) / (YN * y_p - YO * y_n2)
    feed = (d_n2 + y_n2 * gross) / YN
    product = (1 - purge) * gross
    return feed, product, y_p * product / (YO * feed)
# [end: ceiling]


# ---- lesson e: purity against recovery --------------------------------------
# [start: front]
def front(t_a, t_s, tau, t_v, purge):
    """Purity and recovery when adsorption stops at t_a. The nitrogen front is
    centred at t_s with width tau; t_v = feed time whose oxygen stays in the bed."""
    n2 = XF * tau * math.log1p(math.exp((t_a - t_s) / tau))    # per unit of O2 + Ar
    inert = t_a - t_v
    return YMAX / (1 + n2 / inert), (1 - purge) * (1 - t_v / t_a)
# [end: front]


FRONT = dict(t_s=30.0, tau=1.5, t_v=9.0, purge=0.40)


# ---- lesson f: productivity ---------------------------------------------------
def bed_size_factor(pi):
    """kg of adsorbent per (tonne O2 per day) from productivity (mol/kg/s)."""
    return 1 / (pi * M_O2 * 86.4)


def fast_cycle(u, lam):
    """Relative productivity and oxygen kept, u = k t_a, lam = fixed loss."""
    got = 1 - math.exp(-u)
    return (got - lam) / (2 * u), 1 - lam / got


def best_u(lam):
    """Root of (1 + u) exp(-u) = 1 - lam."""
    lo, hi = 1e-9, 60.0
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if (1 + mid) * math.exp(-mid) > 1 - lam else (lo, mid)
    return lo


# ---- lesson g: energy -----------------------------------------------------------
KWH = 3.6e6


def isothermal(r, t=293.15):
    return R * t * math.log(r)


def isentropic(r, t=293.15, gamma=1.4):
    return gamma / (gamma - 1) * R * t * (r ** ((gamma - 1) / gamma) - 1)


def specific_energy(w_feed, y_p, psi):
    """kWh per Nm3 of product; w_feed = electrical J per mol of feed air."""
    return y_p / (YO * psi) * w_feed * CN / KWH


def part_load(x, idle):
    """Specific energy relative to full load when the unloaded power share is idle."""
    return (idle + (1 - idle) * x) / x


def least_work(y_p=1.0, t=293.15):
    """J per mol O2, reversible and isothermal, from air at 1 atm:
    (a) waste mixes back into the atmosphere, (b) waste kept as separate N2, Ar."""
    y_n2 = 1 - y_p * (1 + RA)
    parts = [(y_p, YO)] + ([(y_p * RA, YA), (y_n2, YN)] if y_p < 1 else [])
    a = R * t * sum(y * math.log(y / f) for y, f in parts if y > 0) / y_p
    b = R * t * sum(y * math.log(1 / y) for y in (YO, YN, YA)) / YO
    return a, b


def save_csv(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])


def main() -> None:
    def out(name, rows):
        write_output(__file__, name, [w for r in rows for w in textwrap.wrap(
            r, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])

    # a
    cyc = [(20.0, 1.2, 0.95), (10.0, 0.4, 0.83)]
    fw, tm = mean_purity(cyc)
    out("a_purity", [
        f"CN = {CN:.4f} mol/Nm3; molar volume {1000 / CN:.3f} L; Ar/O2 in air {RA:.5f}",
        f"ceiling {YMAX:.4f}; N2 per (O2+Ar) in air {XF:.4f}",
        f"product: 20 s at 1.2 mol/s 95 %, 10 s at 0.4 mol/s 83 %: moles 24 and 4",
        f"  oxygen {24 * .95:.2f} + {4 * .83:.2f}; flow mean {fw:.4f}; time mean {tm:.4f}",
        f"93 % oxygen: argon {.93 * RA:.4f}, nitrogen {1 - .93 * (1 + RA):.4f}",
        f"  100 minus N2 reads {by_difference(.93):.4f}; reading 0.94 means O2 {.94 / (1 + RA):.4f}",
        f"  2 % water: wet reading {.93 * .98:.4f}",
    ])

    # b
    v20 = normal_flow(100, 1, 293.15)
    scf = 100 * 0.3048 ** 3
    out("b_flow", [
        f"100 m3/h at 20 C, 1 atm = {v20:.3f} Nm3/h = {v20 * CN / 3600:.4f} mol/s",
        f"same, 2 % water vapour: {normal_flow(100, 1, 293.15, .02):.3f} Nm3/h",
        f"100 m3/h at 5 atm absolute, 20 C = {normal_flow(100, 5, 293.15):.1f} Nm3/h",
        f"molar volume at 20 C, 1 atm: {1000 / CN * 293.15 / TN:.3f} L",
        f"Kabul pressure 0.805 atm, 20 C: {1000 / CN * 293.15 / TN / .805:.2f} L/mol",
        f"1 mol/s = {3600 / CN:.2f} Nm3/h",
        f"100 SCF (70 F = {(70 - 32) / 1.8 + 273.15:.2f} K) = {scf:.4f} m3 = "
        f"{normal_flow(scf, 1, (70 - 32) / 1.8 + 273.15):.4f} Nm3",
        f"3.2 kWh per 100 SCF = {3.2 / normal_flow(scf, 1, 294.261):.4f} kWh/Nm3; "
        f"per Nm3 contained O2 {3.2 / normal_flow(scf, 1, 294.261) / .93:.4f}",
        f"with the volume not converted: {3.2 / scf:.4f}; wrong if 60 F: {3.2 / normal_flow(scf, 1, 288.706):.4f}",
    ])

    # c
    psi = 0.40
    nf = feed_needed(.93, 1, psi)
    yw = waste_purity(.93, psi)
    lines = [f"product 1 mol/s at 93 %, recovery {psi}: feed {nf:.4f} mol/s = {nf * 3600 / CN:.1f} Nm3/h",
             f"  O2 in feed {nf * YO:.4f}, product .93, waste {nf * YO - .93:.4f} mol/s",
             f"  waste {nf - 1:.4f} mol/s with O2 {yw:.4f}",
             "recovery   feed per product   waste O2"]
    lines += [f"{p:7.2f} {feed_needed(.93, 1, p):14.3f} {waste_purity(.93, p):12.4f}"
              for p in (.2, .3, .4, .5, .6, .8, 1)]
    lines += ["joint effect, feed 10 mol/s:  n_P    y_P    recovery"]
    lines += [f"   {n:.2f}   {y:.2f}   {recovery(y, n, 10):.4f}"
              for n, y in ((.8, .95), (.9, .93), (1.0, .90), (1.1, .84))]
    for d in (-.002, 0, .002):
        lines.append(f"recovery from analyses, y_W = {round(yw, 3) + d:.3f}: {recovery_from_analyses(.93, round(yw, 3) + d):.4f}")
    lines.append(f"  y_P wrong by 1 point (0.94): {recovery_from_analyses(.94, round(yw, 3)):.4f}")
    r1, r2 = round(yw, 3) + .002, round(yw, 3) - .002
    lines.append(f"  +-0.2 points of y_W: recovery {recovery_from_analyses(.93, r1):.3f} to {recovery_from_analyses(.93, r2):.3f}")
    lines.append(f"  slope d psi/d y_W: exact {-.93 * (.93 - YO) / (YO * (.93 - yw) ** 2):.3f}, short form {-1 / YO:.3f}")
    out("c_recovery", lines)
    save_csv("ch15-feed.csv", ["psi", "feed", "yw"],
             [(p / 100, feed_needed(.93, 1, p / 100), 100 * waste_purity(.93, p / 100)) for p in range(15, 101)])

    # d
    ph = constant("cycle_n2_pressure_high") / YN
    ds = swing(ph)
    dn, do = ds[0] + ds[2], ds[1] + ds[3]
    hot, cold = EQ.T0 + 6.814, EQ.T0 - 6.814
    lines = [f"eps_t = {EPS_T:.4f}; rho_b = {RHO_B:.1f} kg/m3; gas volume {1000 * V_GAS:.4f} L/kg",
             f"total pressure {ph:.3f} atm; O2 {ph * YO:.3f} atm; temperatures {hot - 273.15:.2f}, {cold - 273.15:.2f} C",
             "voids (mol/kg):  end of adsorption, end of regeneration",
             f"  N2 {gas_held(ph * YN, hot):.4f} {gas_held(.8, cold):.4f}   O2 {gas_held(ph * YO, hot):.4f} {gas_held(.2, cold):.4f}",
             f"changes: adsorbed N2 {ds[0]:.4f} O2 {ds[1]:.4f}; voids N2 {ds[2]:.4f} O2 {ds[3]:.4f}",
             f"sum N2 {dn:.4f}  O2 {do:.4f}   ratio O2/N2 {do / dn:.4f}",
             "purge share   feed    product   recovery"]
    for g in (0, .1, .2, .3, .4, .5):
        f, p, s = bed_balance(dn, do, purge=g)
        lines.append(f"{g:8.1f} {f:10.4f} {p:9.4f} {s:9.4f}")
    bars = []
    for i, g in enumerate((.4, .2, 0)):
        f, p, s = bed_balance(dn, do, purge=g)
        bars.append((i, 100 * s, 100 * s * g / (1 - g), 100 * ds[3] / (YO * f), 100 * ds[1] / (YO * f)))
        lines.append(f"  O2 feed to: product {bars[-1][1]:.1f} purge {bars[-1][2]:.1f} "
                     f"voids {bars[-1][3]:.1f} surface {bars[-1][4]:.1f} %  (purge share {g})")
    save_csv("ch15-losses.csv", ["i", "product", "purge", "voids", "surface"], bars)
    f, p, s0 = bed_balance(dn, do)
    lines += [f"loss of feed O2, no purge: voids {ds[3] / (YO * f):.4f}, adsorbed {ds[1] / (YO * f):.4f}",
              f"limit form 1 - (YN/YO)(dO/dN) = {1 - YN / YO * do / dn:.4f}",
              "P (atm)  recovery %  adsorbed N2  total N2  recovery, voids left out"]
    rows = []
    for q in [2 + .25 * i for i in range(0, 53)]:
        d = swing(q)
        rows.append((q, 100 * bed_balance(d[0] + d[2], d[1] + d[3])[2], d[0], d[0] + d[2],
                     100 * bed_balance(d[0], d[1])[2]))
        if q in (2, 3, 4, 6, 8, 10, 15):
            lines.append(f"{q:6.1f} {rows[-1][1]:10.1f} {d[0]:12.3f} {d[0] + d[2]:10.3f} {rows[-1][4]:12.1f}")
    best = max(rows, key=lambda r: r[1])
    lines.append(f"best total pressure on this grid {best[0]:.2f} atm: {best[1]:.1f} %")
    d = swing(ph, low=(.9, .1))
    lines.append(f"regeneration gas 0.9 N2 + 0.1 O2: {bed_balance(d[0] + d[2], d[1] + d[3])[2]:.4f}")
    lines.append(f"y_P 0.90: {bed_balance(dn, do, .90)[2]:.4f}; 0.95: {bed_balance(dn, do, .95)[2]:.4f}")
    out("d_losses", lines)
    save_csv("ch15-ceiling.csv", ["p", "psi", "ads", "tot", "adsonly"], rows)

    # e
    lines = ["t_a (s)   purity   recovery   net O2 per cycle (relative)"]
    for t in (24, 26, 27, 28, 29, 30, 31, 32):
        y, s = front(t, **FRONT)
        lines.append(f"{t:5.0f} {y:10.4f} {s:9.4f} {s * t:10.2f}")
    def at(y, **k):
        lo, hi = 10.0, 40.0
        for _ in range(80):
            m = (lo + hi) / 2
            lo, hi = (m, hi) if front(m, **k)[0] > y else (lo, m)
        return lo
    for tau in (.75, 1.5, 3.0):
        k = dict(FRONT, tau=tau)
        for y in (.90, .93, .95):
            t = at(y, **k)
            if t < 10.01:
                lines.append(f"tau {tau:.2f}: purity {y:.2f} is not reached after 10 s")
                continue
            lines.append(f"tau {tau:.2f}: purity {y:.2f} at t_a {t:.2f} s, recovery {front(t, **k)[1]:.4f}")
    n2 = XF * 1.5 * math.log1p(math.exp(-2 / 1.5))
    lines.append(f"by hand t_a = 28: exp {math.exp(-2 / 1.5):.4f} ln {math.log1p(math.exp(-2 / 1.5)):.4f} N2 {n2:.4f} per 19 = {n2 / 19:.5f}")
    lines.append(f"X at t = 28 s: {XF / (1 + math.exp(2 / 1.5)):.4f} -> N2 share {(lambda x: x / (1 + x))(XF / (1 + math.exp(2 / 1.5))):.4f}")
    out("e_tradeoff", lines)
    for tau, n in ((1.5, "a"), (3.0, "b")):
        save_csv(f"ch15-front-{n}.csv", ["t", "psi", "y"],
                 [(t / 10, 100 * front(t / 10, 30.0, tau, 9.0, .4)[1], 100 * front(t / 10, 30.0, tau, 9.0, .4)[0]) for t in range(180, 341, 2)])
    save_csv("ch15-exit.csv", ["t", "yn"],
             [(t / 10, 100 * (lambda x: x / (1 + x))(XF / (1 + math.exp(-(t / 10 - 30) / 1.5)))) for t in range(90, 401, 2)])

    # f
    m9 = 2 * 156.0
    pi9 = .93 / m9
    lam = .30
    u = best_u(lam)
    sun_o2 = 1.2 * 60 * .926
    lines = [f"chapter 9: 0.93 mol O2/s on {m9:.0f} kg: Pi {pi9:.6f} mol/kg/s, BSF {bed_size_factor(pi9):.1f} kg/(t/d)",
             f"  O2 {0.93 * M_O2 * 86.4:.3f} t/d",
             f"BSF 45 and 70 -> Pi {1 / (45 * M_O2 * 86.4):.5f} {1 / (70 * M_O2 * 86.4):.5f}",
             f"fixed loss {lam}: best u {u:.4f}; oxygen kept {fast_cycle(u, lam)[1]:.4f}; share of loading {1 - math.exp(-u):.4f}"]
    lines += [f"  u {x:.2f}: relative productivity {fast_cycle(x, lam)[0]:.4f}, kept {fast_cycle(x, lam)[1]:.4f}"
              for x in (.4, .6, .8, 1, round(u, 2), 1.5, 2, 3, 5)]
    lines += [f"  loss {x}: best u {best_u(x):.3f}, kept {fast_cycle(best_u(x), x)[1]:.3f}" for x in (.1, .2, .4)]
    lines += [f"small-loss estimate sqrt(2 lam) = {math.sqrt(2 * lam):.3f}",
              f"Sun 2023: O2 {sun_o2:.2f} L/h on 0.16 kg = {sun_o2 / .16:.1f} L/h/kg (paper 416.6)",
              f"  recovery from flows {.926 * 1.2 / (.21 * 16):.4f} (paper 0.314)",
              f"  Pi at 0 C {sun_o2 / .16 / 22.414 / 3600:.6f}, BSF {bed_size_factor(sun_o2 / .16 / 22.414 / 3600):.1f};"
              f" at 20 C {sun_o2 / .16 / 24.055 / 3600:.6f}, BSF {bed_size_factor(sun_o2 / .16 / 24.055 / 3600):.1f}"]
    out("f_productivity", lines)
    save_csv("ch15-fast.csv", ["u", "pi", "kept"],
             [(x / 100, fast_cycle(x / 100, lam)[0] / fast_cycle(u, lam)[0], 100 * fast_cycle(x / 100, lam)[1]) for x in range(36, 601, 3)])

    # g
    r, eta = 6.4, 0.65
    ws, wt = isentropic(r), isothermal(r)
    per = CN / KWH
    a, b = least_work()
    a93, _ = least_work(.93)
    aux = 0.05
    steps = [("least, waste to air", a * per), ("least, waste unmixed", b * per),
             ("isothermal, psi 1", wt / YO * per), ("isentropic, psi 1", ws / YO * per),
             ("isentropic, psi .4", ws / YO / .4 * per), ("electrical, psi .4", ws / eta / YO / .4 * per),
             ("plus auxiliaries", ws / eta / YO / .4 * per + aux / .93)]
    e = specific_energy(ws / eta, .93, .4)
    save_csv("ch15-ladder.csv", ["i", "e"], [(len(steps) - 1 - i, v) for i, (_, v) in enumerate(steps)])
    lines = [f"ratio {r}: isentropic {ws:.1f} J/mol (r^k = {r ** (1 / 3.5):.4f}), isothermal {wt:.1f}, electrical {ws / eta:.1f}",
             f"CN/3.6e6 = {per:.5e} (kWh/Nm3) per (J/mol)",
             f"feed per product {feed_needed(.93, 1, .4):.4f}; e = {e:.4f}, with {aux} auxiliaries {e + aux:.4f}; per O2 {(e + aux) / .93:.4f}",
             "kWh per Nm3 of contained oxygen:"] + [f"  {n:24s} {v:.4f}" for n, v in steps]
    lines += [f"  93 % product: least work per mol O2 {a93:.1f} J = {a93 * per:.4f}; pure {a:.1f}, unmixed {b:.1f}",
              f"recovery .5: e {specific_energy(ws / eta, .93, .5) + aux:.4f}; .3: {specific_energy(ws / eta, .93, .3) + aux:.4f}",
              f"paper Weber: isothermal 1 to 6 bar at 20 C per Nm3 O2 {isothermal(6) / YO * per:.4f}; /0.603 = {isothermal(6) / YO * per / .603:.4f}",
              *[f"part load {x}: {part_load(x, .25):.3f}" for x in (1, .8, .6, .4, .3)]]
    out("g_energy", lines)
    save_csv("ch15-energy.csv", ["psi", "e5", "e64", "e9"],
             [(p, *(specific_energy(isentropic(q) / eta, .93, p / 100) + aux for q in (5, 6.4, 9))) for p in range(20, 81)])

    # h
    y_a = .94 / (1 + RA)
    p_a = 80 / .93 + 6
    o_a = v20 * y_a
    e_a, e_b = p_a / o_a, .95 / .93
    steps_a = [80 / 100, 80 / .93 / 100, p_a / 100, p_a / v20, e_a]
    save_csv("ch15-compare.csv", ["i", "a", "b"],
             [(i, x, y) for i, (x, y) in enumerate(zip(steps_a, (.95, .95, .95, .95, e_b)))])
    out("h_compare", [
        f"offer A: {v20:.2f} Nm3/h, O2 {y_a:.4f}, pure O2 {o_a:.3f} Nm3/h, electricity {p_a:.3f} kW",
        "  steps " + ", ".join(f"{s:.4f}" for s in steps_a),
        f"offer B: 0.95 -> {e_b:.4f} kWh/Nm3 O2; ratio A/B {e_a / e_b:.4f}; printed ratio {.8 / .95:.4f}",
        f"same oxygen 80 Nm3/h O2, 8000 h: A {80 * 8 * e_a:.1f}, B {80 * 8 * e_b:.1f}, difference {80 * 8 * (e_a - e_b):.1f} MWh",
        f"A feed 1000 m3/h at 20 C: recovery {recovery(y_a, 100, 1000):.4f}",
        f"availability: 240 h down of 8760: {1 - 240 / 8760:.4f}",
    ])

    # examples and exercises
    y2, w2 = .92, .150
    s2 = recovery_from_analyses(y2, w2)
    f2 = feed_needed(y2, 60, s2)
    out("m_examples", [
        f"example 2: recovery {s2:.4f}; feed {f2:.2f} Nm3/h; at 95 kW e {95 / 60:.4f}, per O2 {95 / 60 / .92:.4f}",
        f"example 2 check: waste {f2 - 60:.2f} Nm3/h, O2 out {60 * y2 + (f2 - 60) * w2:.3f}, in {f2 * YO:.3f}",
    ])
    v5 = normal_flow(12, 5.0, 308.15)
    pi5 = 30 * CN / 3600 * .93 / 400
    out("x_exercises", [
        f"1: 12 m3/h at 5 atm abs, 35 C = {v5:.3f} Nm3/h",
        f"2: O2 0.95 -> 100-N2 {by_difference(.95):.4f}; 0.957 -> {by_difference(YMAX):.4f}",
        f"3: 40 Nm3/h 93 %, recovery .38: feed {feed_needed(.93, 40, .38):.2f} Nm3/h, waste O2 {waste_purity(.93, .38):.4f}",
        f"4: psi .35 -> .42: feed change {100 * (.35 / .42 - 1):.2f} %",
        f"5: 30 Nm3/h 93 % on 400 kg: Pi {pi5:.6f}, BSF {bed_size_factor(pi5):.1f}",
        f"6: Sun recovery .331 against .314: {100 * (.3307 / .314 - 1):.1f} %",
        f"7: idle .3, x .5: {part_load(.5, .3):.4f}",
        f"8: ideal ceiling y_P=y_max, dO/dN .05: {1 - YN / YO * .05:.4f}",
        f"8b: void gas halved: {1 - YN / YO * (ds[1] + ds[3] / 2) / (ds[0] + ds[2] / 2):.4f}, "
        f"exact {bed_balance(ds[0] + ds[2] / 2, ds[1] + ds[3] / 2)[2]:.4f}; dN_N {ds[0] + ds[2] / 2:.4f}, dN_O {ds[1] + ds[3] / 2:.4f}",
        f"9: C 1.05/.90 = {1.05 / .9:.4f}; D 1.10/.95 = {1.1 / .95:.4f}",
        f"10: e at Kabul ratio 6.4/.805={6.4 / .805:.3f}: isentropic {isentropic(6.4 / .805):.1f}, factor {isentropic(6.4 / .805) / ws:.4f}",
    ])

    rec = lambda v, unit, note, tag="computed": dict(value=v, unit=unit, note=note, tag=tag,        # noqa: E731
                                                     source="companion/ch15/metrics.py", retrieved="2026-12-24")
    publish("ch15", {
        "recovery_ceiling_no_purge": rec(round(s0, 4), "", "LiLSX, air at 6.40 atm total to 0.8 atm N2 + 0.2 atm O2, 93 % product, equilibrium, no purge; N2/O2 selectivity 11.3 at 23 C from pure-gas isotherms; with 5.1 the same calculation gives 0.56"),
        "void_oxygen_loss_share": rec(round(ds[3] / (YO * f), 4), "", "share of the feed oxygen lost with the gas in the voids, same cycle, same selectivity 11.3 (nearly the same at 5.1)"),
        "molar_density_reference": rec(round(CN, 4), "mol/m3", "ideal gas at 0 C and 101.325 kPa"),
        "specific_energy_example": rec(round(e + aux, 3), "kWh/Nm3", "of 93 % product; ratio 6.4, overall efficiency 0.65, recovery 0.40, auxiliaries 0.05: assumed inputs"),
    })


if __name__ == "__main__":
    main()
