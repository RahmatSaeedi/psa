"""Design studio of Part 5: judge the offer of a ready-made adsorber vessel.

    python companion/ch36/studio36.py

The formulas are those of chapters 31 to 36 (vessel31.py, welding.py, factory.py); this file
holds the sheets of the seller (invented for teaching) and puts them into the formulas.
Units: MPa, mm, N; masses in kg; gauge pressures of tests in bar.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402
from ch31 import vessel31 as V  # noqa: E402
from ch33 import welding as W  # noqa: E402
from ch36 import factory as F  # noqa: E402

# [start: sheets]
D, LS, CA = 800.0, 1800.0, 1.0            # inside diameter, cylinder, corrosion allowance (mm)
PS, S = 0.9, 138.0                        # MPa gauge, allowable stress
T_DRAW, T_MIN, HEAD, HEAD_MIN = 10.0, 9.7, 9.8, 9.0
DP, CYCLE, LIFE = 0.55, 100.0, 10.0       # pressure range (MPa), cycle time (s), wanted life (years)
M_SHELL, RHO = 322.0, 7850.0              # weighed shell plate (kg), steel (kg/m3)
UT_SHOWN, PAINT, U_T = 9.60, 0.30, 0.07   # gauge reading over paint, paint, standard uncertainty (mm)
OUT, OFFSET, PEAK = 4.0, 1.0, 0.30        # out-of-round, offset of edges, peaking (mm)
VOLT, AMP, SPEED, T0 = 25.0, 130.0, 5.0, 50.0
P_TEST, ATM, PUMPED, WATER = 11.7, 1.00, 3.0, 2.3   # bar, bar, litres, m
FILMS, SHOT, BAD = 30, 3, 3
THROAT = 6.0                              # one-sided fillet weld a6 of the side port in the drawing
INSERT = 14.0                             # plate offered for the repair of the side port
# [end: sheets]
PRICE = dict(ready=7000, repair=2600, new=11500, weekly=450, tests=600)
WEEKS = dict(ready=0, repair=4, new=10, tests=1)
JUDGED = dict(head=0.8, welds=0.4)        # chances of passing: a judgement, not data
T_WALL = round(UT_SHOWN - PAINT * constant("fat_sound_steel") / constant("fat_sound_acrylic"), 2)
KNEE = 90 / 1.35 * 0.4 ** (1 / 3)
YEAR = 365 * 86400 / CYCLE


def wall_from_mass(mass):
    """Solve m = rho pi (D + t) t L for t (mm)."""
    c = mass / (RHO * 1e-9 * math.pi * LS)
    return (-D + math.sqrt(D * D + 4 * c)) / 2


def hoop_range(t, corroded=CA):
    """Range of the hoop stress of a wall t with the corrosion allowance used up (mean diameter)."""
    tc = t - corroded
    return DP * (D + 2 * corroded + tc) / (2 * tc)


def years(stress, **curve):
    return V.life(stress, **curve) / YEAR


def seam(t):
    tc = t - CA
    return V.seam_factor(DP, D + 2 * CA + tc, tc, out=OUT, offset=OFFSET, peak=PEAK)


def allowed_range(n):
    """Range for n cycles, first part of the curve (n up to 5 million)."""
    return 90 / 1.35 * (2e6 / n) ** (1 / 3)


def throat_range(t):
    """Mean stress range in the throat if the fillet weld carries the whole membrane force of the plate."""
    return hoop_range(t) * (t - CA) / THROAT


def wall_for(kt, n):
    """Corroded wall whose toe reaches n cycles (chapter 31)."""
    return (D + 2 * CA) / (2 * allowed_range(n) / (kt * DP) - 1)


def insert_edge(t, t2, half_width, hole):
    """Upper bound at the edge of a thicker plate, inner faces flush: rest of the hole x bending."""
    a, b = t - CA, t2 - CA
    return V.hole_hoop(1, .5, half_width / hole) * V.offset_factor((t2 - t) / 2, a, b)


def paris(stress, c=1e-11, shape=1.12, a0=5e-4, af=(T_WALL - CA) * 1e-3):
    """Cycles of a crack from a0 to af (m; af: the whole corroded wall), exponent 3; c assumed."""
    return 2 / (c * shape ** 3 * math.pi ** 1.5) * (a0 ** -.5 - af ** -.5) / stress ** 3


def total(kind):
    """Price plus the hire of cylinders while waiting."""
    p = PRICE["ready"] + PRICE["repair"] if kind == "repair" else PRICE[kind]
    return p + WEEKS[kind] * PRICE["weekly"]


def main():
    out = lambda name, lines: write_output(__file__, name, lines)          # noqa: E731
    ratio = constant("fat_sound_steel") / constant("fat_sound_acrylic")
    true = UT_SHOWN - PAINT * ratio
    t = T_WALL
    tc, hc = t - CA, HEAD - CA
    m10 = RHO * 1e-9 * math.pi * (D + T_DRAW) * T_DRAW * LS
    out("y_a_wall", [
        f"plate of 10 mm would weigh {m10:.1f} kg; weighed {M_SHELL}: t = {wall_from_mass(M_SHELL):.2f} mm",
        f"2 kg of the balance = {wall_from_mass(M_SHELL + 2) - wall_from_mass(M_SHELL):.3f} mm",
        f"paint adds {PAINT * ratio:.3f}; steel {true:.3f} mm; +2u {true + 2 * U_T:.2f}, -2u {true - 2 * U_T:.2f}",
        f"head {HEAD} on bare metal, -2u {HEAD - 2 * U_T:.2f}, limit {HEAD_MIN}",
    ])
    need = {e: V.t_shell(PS, D / 2 + CA, S * e) for e in (1.0, .85, .7)}
    ps, ph = V.mawp_shell(tc, D / 2 + CA, S * .85), V.mawp_head(hc, D + 2 * CA, S * .85)
    a = V.reinforcement(PS, D / 2, S, t, 168.3, 10.97, 118.0, CA)
    out("y_b_pressure", [
        *[f"E {e}: {x:.3f} + 1 = {x + 1:.2f} mm" for e, x in need.items()],
        f"head E .85: {V.t_head(PS, D + 2 * CA, S * .85) + 1:.2f} mm",
        f"allowed pressure: shell {10 * ps:.1f}, head {10 * ph:.1f} bar",
        f"side opening: need {a['need']:.0f}, have {a['shell'] + a['nozzle']:.0f} mm2",
    ])
    s0 = DP * (D + T_DRAW) / (2 * T_DRAW)
    g = dict(gamma=1.0)
    s1, s2 = 2.5 * s0, 2.5 * hoop_range(t)
    chi = F.rounding(DP, D + 2 * CA + tc, tc, 210000, .3)
    sm = seam(t)
    n10 = LIFE * YEAR
    rows = [("side", 2.5, t), ("crown", 2.0, HEAD), ("seam", sm, t)]
    low, w = t - 2 * U_T, throat_range(t)
    out("y_c_life", [
        f"cycles a year {YEAR:.0f}, in ten years {n10:.4g}",
        f"class 90: gamma 1: knee {90 * .4 ** (1 / 3):.1f}, end {90 * .4 ** (1 / 3) * .05 ** .2:.1f}",
        f"gamma 1.35: {90 / 1.35:.2f}, knee {KNEE:.2f}, end {KNEE * .05 ** .2:.1f}",
        f"seller {s0:.2f} MPa: {years(s0, **g)} years",
        f"+ Kt 2.5: {s1:.1f} MPa, {years(s1, **g):.0f} years",
        f"+ wall {t} less 1: {s2:.1f} MPa, {years(s2, **g):.1f} years",
        f"+ gamma: {years(s2):.1f} years",
        f"chi {chi:.3f}; Ks = {sm:.3f}",
        *[f"{n}: hoop {hoop_range(x):.2f}, K {k:.3f}, range {k * hoop_range(x):.1f} MPa,"
          f" N {V.life(k * hoop_range(x)):.3g}, {years(k * hoop_range(x)):.1f} years" for n, k, x in rows],
        f"side port with the 10 mm of the drawing: {2.5 * hoop_range(10):.1f} MPa,"
        f" {years(2.5 * hoop_range(10)):.1f} years",
        f"allowed range {allowed_range(n10):.1f} MPa; wall for the side port"
        f" {wall_for(2.5, n10):.2f} + 1 = {wall_for(2.5, n10) + 1:.2f} mm",
        f"insert {INSERT:.0f}: {2.5 * hoop_range(INSERT):.1f} MPa, {years(2.5 * hoop_range(INSERT)):.0f} years",
        f"edge of insert 200 mm from the centre: K {insert_edge(t, INSERT, 200, 74.2):.2f},"
        f" {years(insert_edge(t, INSERT, 200, 74.2) * hoop_range(t)):.1f} years",
        f"seam with range +5 %: {years(1.05 * sm * hoop_range(t)):.1f} years",
        f"seam with the wall {low:.2f}: {years(seam(low) * hoop_range(low)):.1f} years;"
        f" and range +5 %: {years(1.05 * seam(low) * hoop_range(low)):.1f}",
        f"one-sided weld, class 36: throat {w:.1f} MPa, N {V.life(w, cat=36):.3g}, {years(w, cat=36):.1f} years",
        f"the same, throat equal to the toe: {years(s2, cat=36):.2f} years",
        f"Paris: side {paris(s2):.3g} cycles, {paris(s2) / YEAR:.1f} years;"
        f" C 0.5 to 2 times: {paris(s2, 5e-12) / YEAR:.0f} to {paris(s2, 2e-11) / YEAR:.0f}",
    ])
    h = W.heat_input(VOLT, AMP, SPEED)[2]
    thick, thin = W.t85(h, t, T0, .9, .9)
    out("y_d_weld", [
        f"heat input {h:.4g}; t8/5 thick {thick:.2f}, thin {thin:.2f} s; hardness"
        f" {W.hardness(max(thick, thin))[0]:.0f} HV",
        f"transition {W.transition(h, T0):.1f} mm; finite plate, factor 0.9: {.9 * W.t85_plate(h, t, T0):.1f} s",
        f"least heat for 5.5 s: wall {T_DRAW:.0f}: {W.h_limit(5.5, T_DRAW, T0, .9, .9):.2f},"
        f" wall {t}: {W.h_limit(5.5, t, T0, .9, .9):.2f} kJ/mm",
        f"speed for 0.70 kJ/mm: {.8 * VOLT * AMP / 700:.2f} mm/s",
        f"{SHOT} of {FILMS}, {BAD} bad: missed {F.miss_all(FILMS, BAD, SHOT):.3f};"
        f" n for 5 %: {F.sample_size(FILMS, BAD)}: {F.miss_all(FILMS, BAD, F.sample_size(FILMS, BAD)):.4f}"
        f" ({F.miss_all(FILMS, BAD, F.sample_size(FILMS, BAD) - 1):.4f} with one less)",
    ])
    vol = (math.pi * D * D * LS / 4 + math.pi * D ** 3 / 12) * 1e-9
    K = constant("fat_water_bulk_modulus")
    dw, ds = F.water_added(P_TEST * 1e5, vol, K, D, t, 210000, .3)
    extra = PUMPED - 1e3 * (dw + ds)
    air = extra * (P_TEST + ATM) / P_TEST
    pt = 1.43 * PS * 10
    out("y_e_test", [
        f"needed {pt:.2f} bar; done {P_TEST} = {P_TEST / PS / 10:.2f} x PS",
        f"volume {vol:.4f} m3; water {dw * 1e3:.3f} + wall {ds * 1e3:.3f} = {1e3 * (dw + ds):.2f} L",
        f"extra {extra:.2f} L; trapped air at 1 atm {air:.2f} L",
        f"flaw ratio: 1.3: {1 / 1.3 ** 2:.2f}; 1.43: {1 / 1.43 ** 2:.2f}",
        f"stress of the test at the bottom: {F.hoop(pt + F.head(WATER), D, t):.1f} MPa,"
        f" share of 260: {F.hoop(pt + F.head(WATER), D, t) / 260:.2f}; done {F.hoop(P_TEST, D, t):.1f}",
        f"head of water {F.head(WATER):.3f} bar",
    ])
    test = PRICE["tests"] + WEEKS["tests"] * PRICE["weekly"]
    edge, chance = test / (total("new") - total("repair")), JUDGED["head"] * JUDGED["welds"]
    out("y_f_choice", [
        f"new {total('new')}, repair {total('repair')}, tests first {test}",
        f"break-even chance {test / (total('new') - total('repair')):.3f}",
        *[f"chance {p}: {test + p * total('repair') + (1 - p) * total('new'):.0f}" for p in (.2, .5, .8)],
        f"passed {test + total('repair')}, refused {test + total('new')}",
        f"judged {JUDGED['head']} x {JUDGED['welds']} = {chance:.2f}; welds need {edge / JUDGED['head']:.3f}",
    ])


if __name__ == "__main__":
    main()
