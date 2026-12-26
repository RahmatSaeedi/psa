"""Chapter 36: every number of the factory tests.

    python companion/ch36/factory.py

Cost of an inspection, ultrasonic thickness, an oval vessel, test pressure, stored
energy, leak rate from a pressure decay, sampling of welds, signal scale, retests.
Gauge pressures are in bar, stresses in MPa, lengths of the vessel in mm.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, write_output  # noqa: E402

R = constant("gas_constant")
G0 = 9.80665
MOLE_NL = R * 273.15 / 101325 * 1000          # litre per mole at 0 C, 101.325 kPa
GAMMA = 1.4                                   # air, chapter 5
PATM = 1.01325


# [start: leak]
def moles(gauge, atm, celsius, volume):
    """Ideal gas in a closed volume: gauge and barometer in bar, volume in m3."""
    return (gauge + atm) * 1e5 * volume / (R * (celsius + 273.15))


def leak(start, end, volume, hours):
    """Each state = (gauge bar, barometer bar, Celsius).
    Returns (share lost, corrected pressure fall in bar, normal litres per hour)."""
    n1, n2 = moles(*start, volume), moles(*end, volume)
    lost = 1 - n2 / n1
    return lost, lost * (start[0] + start[1]), (n1 - n2) * MOLE_NL / hours
# [end: leak]


def share_uncertainty(p, t, up, ut):
    """Standard uncertainty of the lost share: two readings of p (bar) and T (K)."""
    return math.sqrt(2 * (up / p) ** 2 + 2 * (ut / t) ** 2)


def test_hours(limit_rate, n1, us, k=2.0):
    """Time after which a leak at the limit (NL/h) is k standard uncertainties."""
    return k * us * n1 * MOLE_NL / limit_rate


def detectable_rate(hours, n1, us, k=2.0):
    """Smallest leak (NL/h) that equals k standard uncertainties after `hours`."""
    return k * us * n1 * MOLE_NL / hours


def accept_hours(limit_rate, true_rate, n1, us, k=2.0):
    """Time after which rate + k u is not above the limit."""
    return k * us * n1 * MOLE_NL / (limit_rate - true_rate)


# ---- inspection points ------------------------------------------------------
def cost(p, now, late, inspect=0.0, d=0.0):
    """Expected cost: fault probability p, repair now or late, detection d."""
    return inspect + p * d * now + p * (1 - d) * late


# ---- thickness --------------------------------------------------------------
def thickness(time_us, velocity):
    """mm from the round-trip time in microseconds."""
    return velocity * time_us * 1e-3 / 2


# ---- oval vessel ------------------------------------------------------------
def oval_ratio(dmax, dmin, wall):
    """Bending over hoop stress if the shell does not move."""
    return 1.5 * (dmax - dmin) / wall


def rounding(pressure, diameter, wall, young, nu):
    """Pressure over the pressure scale of the shell (chi). pressure in MPa."""
    return pressure * (1 - nu**2) / (2 * young) * (diameter / wall) ** 3


# ---- pressure test ----------------------------------------------------------
def hoop(pressure_bar, diameter, wall):
    return 0.1 * pressure_bar * diameter / (2 * wall)


def head(height_m, density=1000.0):
    return density * G0 * height_m / 1e5


def water_added(p, volume, bulk, diameter, wall, young, nu):
    """m3 pumped in to raise a full vessel to p (Pa): (water, shell)."""
    return volume * p / bulk, volume * p * diameter * (5 - 4 * nu) / (4 * wall * young * 1e6)


def gas_energy(p_gauge_bar, volume, gamma=GAMMA):
    """J: adiabatic expansion of the gas to 1 atm, work on the air taken off = no."""
    p = (p_gauge_bar + PATM) * 1e5
    return p * volume / (gamma - 1) * (1 - (PATM * 1e5 / p) ** ((gamma - 1) / gamma))


def air_push(p_gauge_bar, volume, gamma=GAMMA):
    """J: part of gas_energy spent on pushing the outside air back."""
    v2 = volume * ((p_gauge_bar + PATM) / PATM) ** (1 / gamma)
    return PATM * 1e5 * (v2 - volume), v2


def critical_crack(stress, toughness, shape=1.0):
    """m, from K = Y sigma sqrt(pi a) = Kc; MPa and MPa sqrt(m)."""
    return (toughness / (shape * stress)) ** 2 / math.pi


# ---- sampling ---------------------------------------------------------------
# [start: sampling]
def miss_all(total, bad, n):
    """Chance that n welds, chosen at random from `total`, contain none of the bad ones."""
    out = 1.0
    for k in range(n):
        out *= max(total - bad - k, 0) / (total - k)
    return out


def sample_size(total, bad, risk=0.05):
    """Smallest n whose chance of missing every bad weld is not above `risk`."""
    return next(n for n in range(total + 1) if miss_all(total, bad, n) <= risk + 1e-12)
# [end: sampling]


def miss_all_pod(total, bad, n, d):
    """As miss_all, but a bad weld in the sample is seen with probability d only."""
    return sum(math.comb(bad, j) * math.comb(total - bad, n - j) * (1 - d) ** j
               for j in range(min(bad, n) + 1) if n - j <= total - bad) / math.comb(total, n)


def fault_voltage(supply, bond, rest):
    """(current, voltage of the housing) when the supply touches the housing."""
    i = supply / (bond + rest)
    return i, i * bond


def upper_share(n, risk=0.05, d=1.0):
    """Upper limit of the bad share after n clean results, very large lot."""
    return (1 - risk ** (1 / n)) / d


def accept(p, n, d=1.0):
    return (1 - p * d) ** n


def save_csv(name, head_row, rows):
    path = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data", name)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head_row)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def main() -> None:
    def c(short):
        name = f"fat_{short}"
        return constant(name)

    out = lambda name, lines: write_output(__file__, name, [                # noqa: E731
        w for s in lines for w in textwrap.wrap(s, 78, subsequent_indent="    ")])

    # a: plan ------------------------------------------------------------------
    p, now, late, ins, d = 0.02, 5.0, 200.0, 1.0, 0.9
    out("a_plan", [
        f"no inspection {cost(p, now, late):.3f}; inspection {cost(p, now, late, ins, d):.3f}",
        f"value of the inspection p d (late - now) = {p * d * (late - now):.3f}",
        f"break-even probability {ins / (d * (late - now)):.5f}",
        f"exercise: p 0.005, late 60: {0.005 * d * (60 - now):.4f}, break-even {ins / (d * (60 - now)):.4f}",
    ])

    # b: thickness -------------------------------------------------------------
    vs, vp = c("sound_steel"), c("sound_acrylic")
    t_true, paint = 8.0, 0.30
    tau = 2 * t_true / vs * 1e3
    painted = thickness(tau + 2 * paint / vp * 1e3, vs)
    u_v, u_tau = 0.005, 0.02
    u_t = 7.82 * math.sqrt(u_v**2 + (u_tau / 2.655) ** 2)
    out("b_thickness", [
        f"8.00 mm: round trip {tau:.4f} us",
        f"with {paint} mm paint: read {painted:.3f} mm, excess {painted - t_true:.3f},"
        f" factor {vs / vp:.3f}",
        f"2.655 us: t = {thickness(2.655, vs):.3f} mm; u = {u_t:.3f} mm; t - 2u = {7.82 - 2 * u_t:.3f}",
        f"velocity 1 % high: {thickness(2.655, vs * 1.01):.3f}",
        f"exercise 3.40 us: {thickness(3.40, vs):.3f}; coat 0.5: {0.5 * vs / vp:.3f}",
        f"acceptance limit 7.6 + 2u = {7.6 + 2 * u_t:.2f} mm",
        f"tape: circumference 3172 mm, wall 8: outside D = {3172 / math.pi:.2f},"
        f" inside {3172 / math.pi - 16:.2f}; 3 mm of tape = {3 / math.pi:.2f} mm",
    ])

    # c: oval ------------------------------------------------------------------
    D, t, V, ps = c("vessel_diameter"), c("vessel_wall"), c("vessel_volume"), c("vessel_ps")
    E, nu, sy = c("steel_young"), c("steel_poisson"), c("steel_yield")
    sh = hoop(ps, D, t)
    rows = []
    for ov in (2.0, 5.0, 10.0):
        ratio = oval_ratio(D + ov / 2, D - ov / 2, t)
        chi = rounding(ps / 10, D, t, E, nu)
        rows.append(f"dD {ov:4.1f} mm: rigid {ratio:.4f}, chi {chi:.4f}, ratio {ratio / (1 + chi):.4f},"
                    f" bending {sh * ratio / (1 + chi):.1f}, outer {sh * (1 + ratio / (1 + chi)):.1f} MPa")
    x16 = rounding(ps / 10, D, 16.0, E, nu)
    rows.append(f"wall 16 mm, dD 5: hoop {hoop(ps, D, 16.0):.2f}, rigid {1.5 * 5 / 16:.4f}, chi {x16:.4f},"
                f" bending {hoop(ps, D, 16.0) * 1.5 * 5 / 16 / (1 + x16):.1f} MPa")
    fm, w0, tw, r = 90.4, 1.1, 4.16, 107.47
    chi_w = rounding(3.5, 2 * r, tw, 210000, 0.3)
    out("c_oval", [f"hoop stress {sh:.2f} MPa at {ps:g} bar", *rows,
                   f"published pipe: chi {chi_w:.4f}, bending {6 * fm * w0 / tw / (1 + chi_w):.2f}"
                   " MPa (page: 70.11)"])
    save_csv("ch36-oval.csv", ["p", "rigid", "moves", "hoop"], [
        (x, hoop(x, D, t) * oval_ratio(D + 2.5, D - 2.5, t),
         hoop(x, D, t) * oval_ratio(D + 2.5, D - 2.5, t) / (1 + rounding(x / 10, D, t, E, nu)),
         hoop(x, D, t)) for x in [k * 0.25 for k in range(61)]])

    # d: strength --------------------------------------------------------------
    fac, load, frac = c("test_factor_ps"), c("test_factor_loading"), c("ped_yield_fraction")
    ratio_s = 1.10                          # cold over hot allowable stress, illustration
    pt = max(fac * ps, load * ps * ratio_s)
    h = 3.0
    ptb = pt + head(h)
    rr = fac
    out("d_strength", [
        f"1.43 PS = {fac * ps:.2f}; 1.25 PS x {ratio_s} = {load * ps * ratio_s:.2f}; PT = {pt:.2f} bar",
        f"head {h} m: {head(h):.4f} bar; bottom {ptb:.4f} bar",
        f"stress top {hoop(pt, D, t):.2f}, bottom {hoop(ptb, D, t):.2f} MPa,"
        f" share of yield {hoop(ptb, D, t) / sy:.4f}; service {sh:.2f}",
        f"thinnest vessel: 1.43 x 2/3 = {fac * frac:.4f} of yield; largest factor {1 / frac:.3f}",
        f"flaw ratio a_T/a_c = {1 / rr**2:.4f}; for 1.25: {1 / 1.25**2:.4f}",
        f"life share 1 - 1/r: 1.43: {rr - 1:.3f}; 1.25: 0.250; ratio {0.43 / 0.25:.2f}",
        f"PT at which the wall yields: {sy * 2 * t / D * 10:.1f} bar",
        f"measured wall 7.82: bottom {hoop(ptb, D, 7.82):.1f} MPa, share {hoop(ptb, D, 7.82) / sy:.3f}",
        f"critical crack at {hoop(pt, D, t):.1f} MPa for Kc 100 MPa m^0.5, Y 1:"
        f" {critical_crack(hoop(pt, D, t), 100.0):.2f} m",
        f"exercise D 600 t 6 PS 9: PT {1.43 * 9:.3f}, stress {hoop(1.43 * 9, 600, 6):.2f}",
    ])

    save_csv("ch36-flaw.csv", ["r", "a"], [(1 + .02 * k, (1 + .02 * k) ** -2) for k in range(31)])

    # e: energy ----------------------------------------------------------------
    K = c("water_bulk_modulus")
    pp = pt * 1e5
    dw, ds = water_added(pp, V, K, D, t, E, nu)
    ew, es, eg = pp * dw / 2, pp * ds / 2, gas_energy(pt, V)
    eb = gas_energy(pt, 0.01 * V)
    air1 = 0.01 * V * (pt + PATM) / PATM
    push, v2 = air_push(pt, V)
    speed = math.sqrt(2 * eg / 1500) * 3.6
    out("e_energy", [
        f"water added {dw * 1000:.3f} L, shell {ds * 1000:.3f} L, sum {(dw + ds) * 1000:.3f} L",
        f"energy: water {ew:.0f} J, shell {es:.0f} J, sum {ew + es:.0f} J; gas {eg / 1e6:.3f} MJ",
        f"ratio gas/(water+shell) {eg / (ew + es):.0f}; gas/water {eg / ew:.0f}",
        f"bracket {1 - (PATM / (pt + PATM)) ** (0.4 / 1.4):.4f}; absolute {pt + PATM:.4f} bar",
        f"1500 kg car: {speed:.0f} km/h; sum lifts 1500 kg by {(ew + es) / 1500 / G0 * 100:.1f} cm",
        f"gas lifts 1500 kg by {eg / 1500 / G0:.0f} m",
        f"air pocket 1 % = 19 L at test pressure: {eb / 1e3:.1f} kJ, {eb / (ew + es):.1f} x (water+shell)",
        f"  it was {air1 * 1000:.0f} L at 1 atm",
        f"final volume {v2:.2f} m3; work on the outside air {push / 1e6:.3f} MJ = {100 * push / eg:.0f} %;"
        f" left {(eg - push) / 1e6:.2f} MJ = {(eg - push) / (ew + es):.0f} x (water+shell)",
        f"5 L trapped air: extra water {air_volume(pt, 5.0):.2f} L, sum {(dw + ds) * 1000 + air_volume(pt, 5.0):.2f} L",
        f"nitrogen at 1.1 PS: {gas_energy(1.1 * ps, V) / 1e6:.3f} MJ",
        f"vessel volume for 1677 kJ at PT: {1.677e6 / eg * V:.2f} m3",
        f"exercise 0.5 m3 at 8 bar: {gas_energy(8, 0.5) / 1e6:.3f} MJ",
    ])
    save_csv("ch36-pump.csv", ["v", "p", "air"], [
        ((dw + ds) * 1000 * x / pt, x,
         (dw + ds) * 1000 * x / pt + air_volume(x, 5.0)) for x in [pt * k / 40 for k in range(41)]])

    # f: leak ------------------------------------------------------------------
    vol, hrs = c("skid_volume"), c("leak_hours")
    s1 = (c("leak_gauge"), c("leak_atm1"), c("leak_t1"))
    s2 = (c("leak_gauge"), c("leak_atm2"), c("leak_t2"))
    lost, dp, rate = leak(s1, s2, vol, hrs)
    n1, n2 = moles(*s1, vol), moles(*s2, vol)
    k1, k2 = s1[2] + 273.15, s2[2] + 273.15
    expect = (s1[0] + s1[1]) * k2 / k1 - s2[1]
    out("f_leak", [
        f"n1 {n1:.2f}, n2 {n2:.2f}, lost {n1 - n2:.2f} mol = {(n1 - n2) * MOLE_NL:.1f} NL",
        f"share {100 * lost:.3f} %; corrected fall {dp:.4f} bar; rate {rate:.2f} NL/h",
        f"tight skid would read {expect:.3f} bar gauge after 12 h",
        f"without the barometer: {leak(s1, (7.0, .920, 24.0), vol, hrs)[2]:.1f} NL/h",
        f"no temperature correction: {leak(s1, (7.0, .914, 12.0), vol, hrs)[2]:.2f} NL/h",
        f"1 K at constant n: {(s1[0] + s1[1]) / k1 * 1000:.1f} mbar",
        f"flow in Pa m3/s at 0 C: {rate / 1000 / 3600 * 101325:.3f}; NL per mole {MOLE_NL:.4f}",
        f"night case 24 to 12 C, tight: gauge {(7.914) * k1 / k2 - .920:.3f}",
        f"limit 1 % in 12 h: {0.01 * n1 * MOLE_NL / 12:.1f} NL/h;"
        f" in 1 h: {0.01 * n1 * MOLE_NL:.0f}; in 24 h: {0.01 * n1 * MOLE_NL / 24:.1f}",
        f"10 % in 24 h, same volume: {0.1 * n1 * MOLE_NL / 24:.0f} NL/h",
        f"laminar 8 to 6 bar abs outlet 0.92: {(6**2 - .92**2) / (7.92**2 - .92**2):.4f}",
        f"cabinet with 1000 L/h fresh air: +{100 * .79 * rate / (1000 + rate):.2f} points O2",
    ])
    save_csv("ch36-leak.csv", ["t", "tight", "real"], [
        (x, tight(x, s1, k2), real(x, s1, s2, lost)) for x in [k * 0.25 for k in range(49)]])

    # g: how long ----------------------------------------------------------------
    us = share_uncertainty(7.92, 290.0, c("u_pressure"), c("u_temperature"))
    lim = 15.0
    r1, r2 = (7.00, .920, 12.0), (6.98, .921, 12.5)
    l2, dp2, q2 = leak(r1, r2, vol, 24)
    ucmp = [math.sqrt(2) * c("u_pressure") / 7.92, math.sqrt(2) * c("u_temperature") / 290]
    out("g_duration", [
        f"parts: pressure {100 * ucmp[0]:.4f} %, temperature {100 * ucmp[1]:.4f} %; us = {100 * us:.4f} %",
        f"= {us * n1 * MOLE_NL:.1f} NL; in 12 h {us * n1 * MOLE_NL / 12:.2f} NL/h;"
        f" doubled {2 * us * n1 * MOLE_NL / 12:.1f}",
        f"time for {lim} NL/h at k = 2: {test_hours(lim, n1, us):.2f} h",
        f"temperature good to 0.1 K: us {100 * share_uncertainty(7.92, 290, .005, .1):.4f} %,"
        f" time {test_hours(lim, n1, share_uncertainty(7.92, 290, .005, .1)):.2f} h",
        f"retest 24 h: lost {100 * l2:.3f} %, fall {1000 * dp2:.1f} mbar, {q2:.2f} NL/h;"
        f" U {200 * us:.3f} %; top {100 * (l2 + 2 * us):.3f} %",
        f"smallest leak told from the errors: 1 h {detectable_rate(1, n1, us):.1f}, 12 h"
        f" {detectable_rate(12, n1, us):.1f}, 24 h {detectable_rate(24, n1, us):.1f} NL/h",
        f"time to accept a leak of 3.1 NL/h: {accept_hours(lim, 3.1, n1, us):.1f} h",
        f"one thermometer reading 1 K wrong: share {100 / k1:.2f} %, both: {100 * (1 / k1 - 1 / k2):.3f} %",
        f"retest rate bound {q2 + 2 * us * n1 * MOLE_NL / 24:.1f} NL/h",
    ])
    save_csv("ch36-duration.csv", ["h", "coarse", "fine"], [
        (x, 2 * us * n1 * MOLE_NL / x,
         2 * share_uncertainty(7.92, 290, .005, .1) * n1 * MOLE_NL / x)
        for x in [1 + 0.1 * k for k in range(60)] + [7 + 0.5 * k for k in range(35)]])

    # h: sampling ----------------------------------------------------------------
    N, bad = 40, 4
    out("h_sampling", [
        f"N {N}, bad {bad}: n = 4 misses all {miss_all(N, bad, 4):.4f}; large lot {accept(.1, 4):.4f}",
        *[f"  n {n:2d}: {miss_all(N, bad, n):.4f}  large lot {accept(.1, n):.4f}" for n in (1, 2, 8, 12, 20, 21, 28)],
        f"n for 5 %: {sample_size(N, bad)} of {N}; bad 2: {sample_size(N, 2)}; bad 1: {sample_size(N, 1)}",
        f"large lot, p 0.10: n = {math.log(.05) / math.log(.9):.2f}",
        f"4 clean: share below {100 * upper_share(4):.1f} %; 59 clean: {100 * upper_share(59):.2f} %",
        f"N 40, 4 clean: largest D with chance above 5 %:"
        f" {max(b for b in range(37) if miss_all(N, b, 4) > .05)}",
        f"detection 0.7: miss {accept(.1, 4, .7):.4f}; n = {math.log(.05) / math.log(1 - .07):.1f}",
        f"detection 0.7, 40 welds, 4 bad: n = 29: {miss_all_pod(N, bad, 29, .7):.4f}, 30: {miss_all_pod(N, bad, 30, .7):.4f}",
        f"4 clean of 40: 20 bad {miss_all(40, 20, 4):.4f}, 21 bad {miss_all(40, 21, 4):.4f}",
        f"400 welds, 10 % = 40 checked: large lot {accept(.1, 40):.4f}, exact {miss_all(400, 40, 40):.4f}",
        f"rule of three n = 60: {3 / 60:.3f}, exact {upper_share(60):.4f}",
        f"exercise 100 welds 10 checked 5 bad: {miss_all(100, 5, 10):.4f}; n: {sample_size(100, 5)}",
    ])
    save_csv("ch36-oc.csv", ["p", "n4", "n12", "n28"], [
        (100 * b / N, *[100 * miss_all(N, b, n) for n in (4, 12, 28)]) for b in range(21)])

    # i: chain -------------------------------------------------------------------
    cur = 4 + 16 * 6.0 / 10
    good = c('copper_resistivity') * 10 / 6
    bond = (good, 230 / 200 - good)
    out("i_chain", [
        f"6.0 bar on 0-10: {cur:.2f} mA; panel 0-16 shows {(cur - 4) / 16 * 16:.2f} bar",
        f"alarm at 7.5 shown = {7.5 * 10 / 16:.2f} bar true",
        f"loop errors 0.05, 0.03, 0.02 bar: {math.sqrt(.05**2 + .03**2 + .02**2):.4f}",
        f"bond wire 10 m, 6 mm2: {c('copper_resistivity') * 10 / 6:.4f} ohm; 10 A: "
        f"{c('copper_resistivity') * 10 / 6 * 10:.3f} V; measured 0.35 ohm: 3.5 V",
        f"200 A fault: {200 * c('copper_resistivity') * 10 / 6:.1f} V and {200 * .35:.0f} V",
        "230 V, rest of the loop 230/200 - R: healthy {:.0f} A {:.1f} V; measured {:.0f} A {:.0f} V".format(
            *fault_voltage(230, *bond), *fault_voltage(230, .35, bond[1])),
        f"10 valves: {2**10} states, {math.comb(10, 2)} pairs",
        "dead time: close 0.05-0.35 s, open delay at least 0.10 s, margin 0.10: "
        f"{0.35 - 0.10 + 0.10:.2f} s",
        "insulation 50 loops of 100 Mohm in parallel: "
        f"{100 / 50:.1f} Mohm; one of 1 Mohm added: {1 / (1 / 2 + 1):.2f}",
    ])

    # j: retests -----------------------------------------------------------------
    b = 0.10
    out("j_retest", [
        *[f"k {k}: {1 - (1 - b)**k:.4f}" for k in (1, 2, 3, 5)],
        f"three in a row {b**3:.4f}",
        f"exercise 0.2, k 4: {1 - .8**4:.4f}",
    ])

    # examples ---------------------------------------------------------------------
    e1, e2 = (6.00, .895, 28.0), (5.72, .900, 16.0)
    x = leak(e1, e2, 0.85, 8)
    D2, t2 = 600.0, 6.0
    p2 = 1.43 * 9
    d3 = [sample_size(80, b3) for b3 in (8, 4)]
    w2 = sum(water_added(p2 * 1e5, .6, K, D2, t2, E, nu))
    out("m_examples", [
        f"2: energy of water and wall {p2 * 1e5 * w2 / 2:.0f} J; added {w2 * 1e3:.3f} L;"
        f" air instead {gas_energy(p2, .6) / 1e6:.3f} MJ",
        f"1: n1 {moles(*e1, .85):.3f} n2 {moles(*e2, .85):.3f} share {100 * x[0]:.3f} % rate {x[2]:.3f} NL/h;"
        f" gauge fell {100 * .28 / 6:.2f} %; tight gauge {(6.895) * 289.15 / 301.15 - .9:.3f}",
        f"   us {100 * share_uncertainty(6.895, 295, .005, .5):.3f} %",
        f"2: PT {p2:.2f} bar, head 2.5 m {head(2.5):.3f}, stress {hoop(p2 + head(2.5), D2, t2):.2f} MPa;"
        f" share {hoop(p2 + head(2.5), D2, t2) / 235:.3f}",
        f"   volume .6 m3 water {water_added(p2 * 1e5, .6, K, D2, t2, E, nu)[0] * 1e3:.3f} L shell"
        f" {water_added(p2 * 1e5, .6, K, D2, t2, E, nu)[1] * 1e3:.3f} L",
        f"3: 80 joints: n for 8 bad {d3[0]}, for 4 bad {d3[1]};"
        f" with n = 8 miss 8 bad {miss_all(80, 8, 8):.4f}",
        *[f"   bad {b3}, n {k}: {miss_all(80, b3, k):.4f}" for b3, k in ((8, 23), (8, 24), (4, 41), (4, 42))],
    ])

    rec = lambda v, u, n: dict(value=v, unit=u, note=n, tag="computed",      # noqa: E731
                               source="companion/ch36/factory.py", retrieved="2026-12-24")
    publish("ch36", {
        "example_leak_rate": rec(round(rate, 2), "NL/h", "first leak test of the example skid"),
        "example_leak_share_uncertainty": rec(round(us, 6), "", "standard uncertainty of the lost share"),
        "example_test_pressure": rec(round(pt, 2), "bar", "gauge hydrostatic test pressure, example vessel"),
        "example_gas_energy": rec(round(eg), "J", "air in the example vessel at the test pressure"),
    })


def air_volume(p, litres):
    """Extra water (L) pumped in when `litres` of air at 1 atm are trapped, isothermal."""
    return litres * (1 - PATM / (p + PATM))


def temperature(x, k1=285.15, k2=297.15, hours=12.0):
    """Hall temperature (K) between the two readings, smooth rise (illustration)."""
    return k1 + (k2 - k1) * (1 - math.cos(math.pi * x / hours)) / 2


def tight(x, s1, k2):
    return (s1[0] + s1[1]) * temperature(x) / (s1[2] + 273.15) - (s1[1] - .006 * x / 12)


def real(x, s1, s2, lost):
    return (s1[0] + s1[1]) * (1 - lost * x / 12) * temperature(x) / (s1[2] + 273.15) - (s1[1] - .006 * x / 12)


if __name__ == "__main__":
    main()
