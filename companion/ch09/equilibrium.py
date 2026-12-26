"""Chapter 9, all lessons: from a measured loading to the nitrogen that one gram of
zeolite really removes in a cycle.

    python companion/ch09/equilibrium.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import ROOT, constant, publish, write_output  # noqa: E402

import langmuir  # noqa: E402


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])

ATM = 101.325                      # kPa, by definition
T0 = 296.15                        # K, 23 C
R = constant("gas_constant")
QMAX = constant("lilsx_saturation")
B0 = {"N2": constant("lilsx_n2_b0") * ATM, "O2": constant("lilsx_o2_b0") * ATM}   # 1/atm
HEAT = {"N2": constant("lilsx_n2_heat"), "O2": constant("lilsx_o2_heat")}         # J/mol
CP = constant("lilsx_heat_capacity")
YN, YO = constant("air_nitrogen"), constant("air_oxygen")   # read once: used in loops
TODAY = "2026-12-24"


# ---- lesson a -------------------------------------------------------------
def molar_volume(T=T0):
    """cm3/mmol of an ideal gas at 1 atm."""
    return R * T / ATM


def adsorbed(p1, pe, v_ref, v_cell, mass, T=T0):
    """Loading (mmol/g) from the pressures (atm) before and after opening the valve."""
    return (p1 * v_ref - pe * (v_ref + v_cell)) / molar_volume(T) / mass


# ---- lessons b to f ---------------------------------------------------------
# [start: two]
def affinity(gas, T):
    """Langmuir constant b (1/atm) of the LiLSX granules at temperature T (K)."""
    return B0[gas] * math.exp(HEAT[gas] / (R * T))


def loadings(p_n2, p_o2, T):
    """Loadings (mmol/g) of N2 and O2 that compete for the same sites."""
    x, y = affinity("N2", T) * p_n2, affinity("O2", T) * p_o2
    return QMAX * x / (1 + x + y), QMAX * y / (1 + x + y)
# [end: two]


def share(b, high, low):
    """Working capacity / qmax for a pure gas."""
    return b * (high - low) / ((1 + b * high) * (1 + b * low))


# [start: heat]
def thermal_swing(high, low, mean=T0, cp=CP):
    """Cycle with no heat loss: the bed is hot after adsorption, cold after
    regeneration. high, low = (p_N2, p_O2) in atm. Returns (dq_N2, dq_O2, dT)."""
    dT = 0.0
    for _ in range(200):
        hot, cold = loadings(*high, mean + dT / 2), loadings(*low, mean - dT / 2)
        dn, do = hot[0] - cold[0], hot[1] - cold[1]
        new = (HEAT["N2"] * dn + HEAT["O2"] * do) / 1000 / cp
        dT += 0.5 * (new - dT)
    return dn, do, dT
# [end: heat]


# ---- lesson g ---------------------------------------------------------------
def two_site(m1, b1, m2, b2, b_o2):
    """Functions of the two-site model: pure N2 loading and N2/O2 selectivity in air."""
    def pure(p):
        return m1 * b1 * p / (1 + b1 * p) + m2 * b2 * p / (1 + b2 * p)

    def alpha(p):
        x, y = YN * p, YO * p
        d1, d2 = 1 + b1 * x + b_o2 * y, 1 + b2 * x + b_o2 * y
        return (m1 * b1 / d1 + m2 * b2 / d2) / (m1 * b_o2 / d1 + m2 * b_o2 / d2)
    return pure, alpha


def fit_two_site(total, b2):
    """m1, b1, b_O2 that meet the three published numbers, for a chosen total number of
    sites (mmol/g) and a chosen constant b2 (1/bar) of the ordinary sites. None if impossible."""
    dq = constant("lirelsx_effective_capacity")
    a1, a3 = constant("lirelsx_selectivity_1000"), constant("lirelsx_selectivity_300")

    def m1_for(b1):                       # strong sites from the working capacity (linear)
        g = lambda b: b / (1 + b) - 0.3 * b / (1 + 0.3 * b)                 # noqa: E731
        return (dq - total * g(b2)) / (g(b1) - g(b2))

    def miss(b1):
        """Ratio of the two selectivities minus the published one; b_O2 from the first."""
        m1 = m1_for(b1)
        if not 0 < m1 < total:
            return None, m1, None
        b_o2 = 0.1
        for _ in range(60):
            b_o2 *= two_site(m1, b1, total - m1, b2, b_o2)[1](1.0) / a1
        return two_site(m1, b1, total - m1, b2, b_o2)[1](0.3) / a1 - a3 / a1, m1, b_o2

    grid = [b2 * 1.05**k for k in range(3, 130)]
    for u, v in zip(grid, grid[1:]):
        fu, fv = miss(u)[0], miss(v)[0]
        if fu is None or fv is None or fu * fv > 0 or abs(fu) + abs(fv) > 1:
            continue
        for _ in range(60):
            mid = (u + v) / 2
            fm = miss(mid)[0]
            u, v, fu = (mid, v, fm) if fm * fu > 0 else (u, mid, fu)
        return miss(u)[1], u, miss(u)[2]
    return None


def main() -> None:
    hi, lo = constant("cycle_n2_pressure_high"), constant("cycle_n2_pressure_low")
    yn, yo = YN, YO
    bn, bo = affinity("N2", T0), affinity("O2", T0)

    # a: measuring
    vr, vc, m = (constant(k) for k in ("cell_reference_volume", "cell_free_volume", "cell_sample_mass"))
    vm = molar_volume()
    q1 = constant("zeolite_n2_loading_1atm")
    p1 = (q1 * m * vm + 1.0 * (vr + vc)) / vr
    rows = []
    for pe in (1.0, 5.0):
        q = q1 if pe == 1 else QMAX * bn * 5 / (1 + bn * 5)
        rows.append((pe, q, pe * 1.0 / vm / m))
    save("a_measure", [
        f"molar volume at 1 atm, 23 C: {vm:.3f} cm3/mmol",
        f"start {p1:.4f} atm; gas at start {p1 * vr / vm:.4f} mmol; left as gas at 1 atm {(vr + vc) / vm:.4f} mmol",
        f"adsorbed {adsorbed(p1, 1.0, vr, vc, m) * m:.4f} mmol on {m} g = {adsorbed(p1, 1.0, vr, vc, m):.4f} mmol/g",
        f"with p1 = 2.13 atm (rounded): {adsorbed(2.13, 1.0, vr, vc, m):.3f} mmol/g",
        f"no zeolite: pressure would be {p1 * vr / (vr + vc):.3f} atm",
        *[f"free volume wrong by 1 cm3 at {pe:.0f} atm: {e:.4f} mmol/g = {100 * e / q:.1f} % of {q:.3f}"
          for pe, q, e in rows],
        f"adsorbed layer 35 cm3/mol at 5 atm: gas it displaces {rows[1][1] * .035 * 5 / vm:.4f} mmol/g"
        f" = {100 * .035 * 5 / vm:.2f} %",
    ])

    # b, c: granules
    pow_q, pow_b = langmuir.constants(q1, constant("zeolite_n2_working_02_12atm"))
    q5, q08 = loadings(hi, 0, T0)[0], loadings(lo, 0, T0)[0]
    base = QMAX * share(bn, hi, lo)
    cases = [("first proposal", hi, lo), ("high doubled", 2 * hi, lo), ("low halved", hi, lo / 2)]
    best = 1 / math.sqrt(hi * lo)
    save("c_working", [
        f"granules at 23 C: b(N2) = {bn:.4f}, b(O2) = {bo:.5f} 1/atm; qmax = {QMAX}",
        f"powder: b = {pow_b:.4f}, qmax = {pow_q:.4f}; ratio b {bn / pow_b:.3f}, ratio qmax {QMAX / pow_q:.3f}",
        *[f"q({p:g} atm) = {loadings(p, 0, T0)[0]:.4f}   filled {loadings(p, 0, T0)[0] / QMAX:.3f}"
          for p in (.4, .8, 1, 5, 10)],
        *[f"{n:15s} {h:4.1f} to {l:.1f}: {QMAX * share(bn, h, l):.4f} ({100 * (QMAX * share(bn, h, l) / base - 1):+.0f} %)"
          for n, h, l in cases],
        f"share left on the zeolite after regeneration: {100 * q08 / q5:.0f} % of q(5)",
        f"best b = 1/sqrt(pH pL) = {best:.3f} 1/atm; working/qmax there {share(best, hi, lo):.4f}, ours {share(bn, hi, lo):.4f}",
        f"  ours is {100 * share(bn, hi, lo) / share(best, hi, lo):.1f} % of the best",
        f"  b ten times ours: {share(10 * bn, hi, lo):.4f}; one tenth: {share(bn / 10, hi, lo):.4f}",
        f"  limit of share for the best b: (sqrt(r)-1)/(sqrt(r)+1), r = {hi / lo:.2f}: "
        f"{(math.sqrt(hi / lo) - 1) / (math.sqrt(hi / lo) + 1):.4f}",
    ])

    # d: two gases
    po = hi * yo / yn
    n, o = loadings(hi, po, T0)
    low = (lo, 0.2)
    n2, o2 = loadings(*low, T0)
    alpha = bn / bo
    fed = (n - n2) * yo / yn
    save("d_two_gases", [
        f"air with p(N2) = {hi} atm: p(O2) = {po:.3f}, total (with Ar) {hi / yn:.2f} atm",
        f"loadings: N2 {n:.4f} (alone {q5:.4f}, {100 * (n / q5 - 1):.1f} %), O2 {o:.4f} (alone {loadings(0, po, T0)[1]:.4f})",
        f"b p: N2 {bn * hi:.3f}, O2 {bo * po:.4f}; selectivity {alpha:.2f}",
        f"adsorbed N2/O2 {n / o:.1f}; gas N2/O2 {hi / po:.2f}; ratio {n / o / (hi / po):.2f}",
        f"regenerated at {low}: N2 {n2:.4f}, O2 {o2:.4f}",
        f"working N2 {n - n2:.4f}, O2 {o - o2:.4f}",
        f"O2 fed with the removed N2: {fed:.4f}; O2 held at the end of adsorption {o:.4f} = {100 * o / fed:.0f} %",
        *[f"  selectivity {a}: O2 held {QMAX * bn / a * po / (1 + bn * hi + bn / a * po):.4f}" for a in (3, 6, 20)],
    ])

    # e: temperature and heat
    lines = ["T (C)  b(N2)   b(O2)   selectivity  q(5)   q(0.8)  working (pure N2, one temperature)"]
    for c in (3, 13, 23, 33, 43, 53):
        T = c + 273.15
        a, b = affinity("N2", T), affinity("O2", T)
        h, l = loadings(5, 0, T)[0], loadings(.8, 0, T)[0]
        lines.append(f"{c:5d} {a:6.3f} {b:8.4f} {a / b:9.2f} {h:10.3f} {l:8.3f} {h - l:8.3f}")
    T10 = 283.15 + 13
    dn, do, dT = thermal_swing((hi, po), low)
    hot, cold = T0 + dT / 2, T0 - dT / 2
    iso = n - n2
    lines += [
        f"10 K warmer multiplies b(N2) by {affinity('N2', T10 + 10) / affinity('N2', T10):.3f},"
        f" b(O2) by {affinity('O2', T10 + 10) / affinity('O2', T10):.3f}",
        f"Q/RT: N2 {HEAT['N2'] / R / T0:.3f}, O2 {HEAT['O2'] / R / T0:.3f}; difference of heats {(HEAT['N2'] - HEAT['O2']) / 1000:.2f} kJ/mol",
        f"first guess: {iso:.3f} mmol/g x 23.64 kJ/mol / {CP} = {iso * HEAT['N2'] / 1000 / CP:.1f} K",
        f"swing solved: dT = {dT:.2f} K ({hot - 273.15:.1f} C hot, {cold - 273.15:.1f} C cold)",
        f"b(N2) hot {affinity('N2', hot):.4f}, cold {affinity('N2', cold):.4f}",
        f"b(O2) hot {affinity('O2', hot):.4f}, cold {affinity('O2', cold):.4f}",
        f"loading N2 hot {loadings(hi, po, hot)[0]:.4f}, cold {loadings(*low, cold)[0]:.4f}; working {dn:.4f}",
        f"loading O2 hot {loadings(hi, po, hot)[1]:.4f}, cold {loadings(*low, cold)[1]:.4f}",
        f"working O2 {do:.4f}; heat N2 {HEAT['N2'] * dn / 1000:.2f} J/g, O2 {HEAT['O2'] * do / 1000:.2f} J/g",
        f"loss against one temperature {100 * (1 - dn / iso):.0f} %; share of data sheet value {100 * dn / q5:.0f} %",
    ]
    for name, h, l in cases:
        s = thermal_swing((h, h * yo / yn), (l, l / 4))
        lines.append(f"{name:15s} with heat: {s[0]:.4f} ({100 * (s[0] / dn - 1):+.0f} %), dT {s[2]:.1f} K")
    save("e_heat", lines)

    # f: unequal sites
    found = []
    for total in (2.2, 2.6, 3.0):
        for b2 in (0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
            r = fit_two_site(total, b2)
            if r:
                q, al = two_site(r[0], r[1], total - r[0], b2, r[2])
                found.append((total, b2, *r, al(1), al(.3), al(1e-6), q(1) - q(.3), q(1), q(6)))
    save("f_two_sites", [
        "total  b2    m1     b1     b_O2  alpha: 1 bar  0.3   zero   dq    q(1)   q(6)",
        *[" ".join(f"{v:6.3f}" for v in r) for r in found]])
    total, b2, m1, b1, bo2 = found[0][:5]
    q, al = two_site(m1, b1, total - m1, b2, bo2)
    s1b = (q(1) / q(.3) * .3 - 1) / (.3 - q(1) / q(.3) * .3)       # one-site through 0.3 and 1 bar
    s1q = q(1) * (1 + s1b) / s1b
    save("f_extrapolate", [
        f"two-site pure N2: q(0.3) = {q(.3):.4f}, q(1) = {q(1):.4f}, q(5) = {q(5):.4f} mmol/g",
        f"one-site curve through 0.3 and 1 bar: b = {s1b:.3f} 1/bar, qmax = {s1q:.3f}",
        f"  q(0.6): one {s1q * s1b * .6 / (1 + s1b * .6):.4f}, two {q(.6):.4f}",
        f"  q(5): one {s1q * s1b * 5 / (1 + s1b * 5):.4f}, two {q(5):.4f}:"
        f" {100 * (s1q * s1b * 5 / (1 + s1b * 5) / q(5) - 1):+.1f} %",
        f"  strong sites full at 0.3 bar air: {b1 * YN * .3 / (1 + b1 * YN * .3 + bo2 * YO * .3):.2f},"
        f" at 1 bar {b1 * YN / (1 + b1 * YN + bo2 * YO):.2f}",
    ])

    # g: from equilibrium to a vessel
    argon = 0.93 * constant("air_argon") / YO
    feed = 0.93 / YO
    away = feed * YN - (1 - 0.93 - argon)
    t_ads = constant("adsorption_step_time")
    save("g_vessel", [
        "1 mol/s of product with 93 % O2, no O2 lost",
        f"  = {3.6 * 22.414:.1f} m3/h at 0 C and 1 atm; feed {feed:.3f} mol/s of air",
        f"N2 in feed {feed * YN:.3f}, in product {1 - .93 - argon:.4f}, to remove {away:.3f} mol/s",
        f"in {t_ads:.0f} s: {away * t_ads:.1f} mol",
        *[f"zeolite in one bed with {v:.3f} mol/kg: {away * t_ads / v:.0f} kg" for v in (q5, base, iso, dn)],
        f"ratio data sheet / real: {q5 / dn:.2f}",
        *[f"step {s:g} s: {away * s / dn:.2f} kg" for s in (30, 3, .3)],
    ])

    # derivations: arrival and residence time
    kB, area, mass = 1.380649e-23, 0.16e-18, 28.0134e-3 / 6.02214076e23
    speed = math.sqrt(8 * kB * T0 / math.pi / mass)
    flux = ATM * 1000 / math.sqrt(2 * math.pi * mass * kB * T0)
    save("x_residence", [
        f"mean speed of N2 at 23 C: {speed:.0f} m/s; flux at 1 atm {flux:.3e} 1/(m2 s)",
        f"flux = n v / 4: {ATM * 1000 / kB / T0 * speed / 4:.3e}",
        f"arrivals on 0.16 nm2: {flux * area:.3e} 1/s; residence if each sticks {bn / flux / area:.3e} s",
    ])

    # worked examples
    s, c = (4 / 2.0 - 1 / 1.2) / 3, 1 / 1.2 - (4 / 2.0 - 1 / 1.2) / 3
    eq, eb = 1 / s, s / c
    kabul = (1 - 2.25577e-5 * 1790) ** 5.25588
    total_abs = hi / YN
    ph = YN * (total_abs - 1 + kabul)
    b_need = 1 / math.sqrt(5 * .4)
    t_need = HEAT["N2"] / R / math.log(b_need / B0["N2"])
    save("m_examples", [
        f"1: p/q {1 / 1.2:.4f} and {4 / 2.0:.4f}; slope {s:.4f}, intercept {c:.4f}; qmax {eq:.3f}, b {eb:.3f};"
        f" 3 to 0.6 atm: {eq * share(eb, 3, .6):.3f}",
        f"2: Kabul 1790 m: {kabul:.4f} atm; low {lo * kabul:.3f}; working {QMAX * share(bn, hi, lo * kabul):.4f}"
        f" ({100 * (QMAX * share(bn, hi, lo * kabul) / base - 1):+.0f} %);"
        f" same gauge pressure: high {ph:.3f}, working {QMAX * share(bn, ph, lo * kabul):.4f}"
        f" ({100 * (QMAX * share(bn, ph, lo * kabul) / base - 1):+.0f} %)",
        f"3: cycle 5 to 0.4: best b {b_need:.4f}; T = {t_need:.1f} K = {t_need - 273.15:.1f} C;"
        f" working {QMAX * share(b_need, 5, .4):.4f} against {QMAX * share(bn, 5, .4):.4f}",
        f"   same for 5 to 0.8: T = {HEAT['N2'] / R / math.log(.5 / B0['N2']) - 273.15:.1f} C",
    ])
    # exercises
    target = q5 - 1.2
    pl = target / (QMAX - target) / bn
    heavy = thermal_swing((hi, po), low, cp=2 * CP)
    o3 = [QMAX * bn / 3 * po2 / (1 + bn * pn2 + bn / 3 * po2) for pn2, po2 in ((hi, po), low)]
    n3 = [QMAX * bn * pn2 / (1 + bn * pn2 + bn / 3 * po2) for pn2, po2 in ((hi, po), low)]
    save("x_exercises", [
        f"1: 90 % full at {9 / bn:.2f} atm",
        f"2: p1 2.5, pe 1.2 atm: {adsorbed(2.5, 1.2, vr, vc, m):.3f} mmol/g",
        f"5: 20 K warmer, 23 to 43 C: b(N2) x {affinity('N2', 316.15) / bn:.3f}, b(O2) x {affinity('O2', 316.15) / bo:.3f}",
        f"6: working 1.2 with high 5: low loading {target:.3f}, low pressure {pl:.3f} atm",
        f"7: heat capacity doubled: dT {heavy[2]:.1f} K, working {heavy[0]:.3f} ({100 * (heavy[0] / dn - 1):+.0f} %)",
        f"8: b ten times ours: working {QMAX * share(10 * bn, hi, lo):.3f}; loading at 5 atm {QMAX * 10 * bn * 5 / (1 + 50 * bn):.3f}",
        f"d self-test: selectivity 3: O2 {o3[0]:.4f} to {o3[1]:.4f}, working {o3[0] - o3[1]:.4f}; N2 {n3[0] - n3[1]:.4f};"
        f" O2 lost {100 * (o3[0] - o3[1]) / ((n3[0] - n3[1]) * YO / YN):.0f} % of the O2 fed (ours"
        f" {100 * (o - o2) / fed:.1f} %)",
    ])

    # what the answer depends on
    dT_i, passes = 0.0, []
    for k in range(1, 7):
        h, c_ = loadings(hi, po, T0 + dT_i / 2), loadings(*low, T0 - dT_i / 2)
        new = (HEAT["N2"] * (h[0] - c_[0]) + HEAT["O2"] * (h[1] - c_[1])) / 1000 / CP
        passes.append(f"pass {k}: swing in {dT_i:.1f} K, N2 {h[0]:.3f} - {c_[0]:.3f} = {h[0] - c_[0]:.3f}, swing out {new:.1f} K")
        dT_i = new

    def pinned(end):
        """Same balance, but one end of the swing (hot +1, cold -1) sits at 23 C."""
        mean = T0
        for _ in range(200):
            s = thermal_swing((hi, po), low, mean=mean)
            mean = T0 - end * s[2] / 2
        return s

    def mass_of(d_n, d_o=0.0):
        return away * t_ads / (d_n - d_o * YN / YO)

    def lost(p_low, heat):
        if heat:
            d_n, d_o, _ = thermal_swing((hi, po), p_low)
        else:
            u, v = loadings(hi, po, T0), loadings(*p_low, T0)
            d_n, d_o = u[0] - v[0], u[1] - v[1]
        return 100 * d_o / (d_n * YO / YN)

    deep = thermal_swing((hi, po), (0.4, 0.1))
    warm, cool = (thermal_swing((hi, po), low, mean=T0 + s) for s in (10, -10))
    kB_T = 1.380649e-23 * T0
    vs = {g: affinity(g, T0) / (ATM * 1000) * kB_T * math.exp(-(HEAT[g] / R / T0 - 1)) * 1e27 for g in HEAT}
    save("y_sensitivity", [
        *passes,
        f"cold end at 23 C: {pinned(-1)[0]:.3f}; hot end at 23 C: {pinned(1)[0]:.3f} mmol/g",
        f"mean 13 C: {cool[0]:.3f}; mean 33 C: {warm[0]:.3f} mmol/g",
        f"mass: this cycle {mass_of(dn):.0f}; one temperature {mass_of(iso):.0f};"
        f" regenerated to 0.4/0.1 atm {mass_of(deep[0]):.0f} (dq {deep[0]:.3f});"
        f" lost O2 made good {mass_of(dn, do):.0f} kg",
        *[f"O2 lost from the surface, gas after regeneration {q_}: one temperature {lost(q_, False):.0f} %,"
          f" with heat {lost(q_, True):.0f} %" for q_ in ((.8, .2), (.9, .1), (.8, 0.0))],
        f"heat capacity of the air of one cycle: {iso / YN:.2f} mmol/g x 29 J/(mol K) ="
        f" {iso / YN * .029:.3f} J/(g K) = {100 * iso / YN * .029 / CP:.0f} % of the zeolite",
        f"O2 share of the first swing {HEAT['O2'] * (o - o2) / 1000 / CP:.1f} K",
        f"powder at 5 atm {pow_q * pow_b * 5 / (1 + pow_b * 5):.3f}; 1 cm3 error {100 * 5 / vm / m / (pow_q * pow_b * 5 / (1 + pow_b * 5)):.1f} %",
        f"at the best b: filled {.5 * hi / (1 + .5 * hi):.3f} to {.5 * lo / (1 + .5 * lo):.3f}",
        f"energy of N2 on the site Q - RT = {(HEAT['N2'] - R * T0) / 1000:.1f} kJ/mol; RT = {R * T0 / 1000:.2f}",
        f"free volume of the adsorbed molecule: N2 {vs['N2']:.4f} nm3 (side {vs['N2'] ** (1 / 3):.2f} nm),"
        f" O2 {vs['O2']:.4f} nm3; gas at 1 atm {kB_T / ATM / 1000 * 1e27:.1f} nm3 per molecule",
        f"  ratio for N2 {kB_T / ATM / 1000 * 1e27 / vs['N2']:.0f}",
        f"air at N2 2 atm, O2 {2 * YO / YN:.3f} atm: {loadings(2, 2 * YO / YN, T0)[0]:.3f},"
        f" {loadings(2, 2 * YO / YN, T0)[1]:.4f} mmol/g",
    ])

    # plots
    def table(name, header, rows):
        folder = os.path.join(ROOT, "diagrams", "data")
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, name), "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(header)
            w.writerows([[f"{v:.5g}" for v in row] for row in rows])

    grid = [i * .05 for i in range(221)]
    table("ch09-isotherms.csv", ("p", "q", "hot", "cold"), [
        (p, loadings(p, 0, T0)[0], loadings(p, p * YO / YN, hot)[0], loadings(p, p / 4, cold)[0]) for p in grid])
    table("ch09-temperature.csv", ("p", "t3", "t23", "t43"), [
        (p, *(loadings(p, 0, 273.15 + c)[0] for c in (3, 23, 43))) for p in grid])
    table("ch09-best.csv", ("b", "share"), [(b, share(b, hi, lo)) for b in (.02 * 1.06**k for k in range(125))])
    table("ch09-oxygen.csv", ("p", "alone", "mixed"), [
        (p, loadings(0, p * YO, T0)[1], loadings(p * YN, p * YO, T0)[1]) for p in (i * .1 for i in range(81))])
    table("ch09-selectivity.csv", ("p", "alpha"), [(p, al(p)) for p in (.01 * 1.05**k for k in range(108))])

    def rec(value, unit, note):
        return {"value": round(value, 4), "unit": unit, "tag": "computed", "retrieved": TODAY,
                "note": note, "source": "companion/ch09/equilibrium.py"}
    publish("ch09", {
        "langmuir_n2_qmax": rec(pow_q, "mmol/g", "powder of US 5,258,058, 23 C"),
        "langmuir_n2_b": rec(pow_b, "1/atm", "powder of US 5,258,058, 23 C"),
        "working_capacity_n2_isothermal": rec(iso, "mmol/g", "LiLSX, air, 5 to 0.8 atm N2, 23 C (A-001, A-004)"),
        "working_capacity_n2_with_heat": rec(dn, "mmol/g", "same cycle, no heat loss (A-001, A-004)"),
        "bed_temperature_swing": rec(dT, "K", "same cycle, no heat loss, gas heat neglected (A-004)"),
        "selectivity_n2_o2_23C": rec(alpha, "", "LiLSX granules, ratio of the two Langmuir constants")})


if __name__ == "__main__":
    main()
