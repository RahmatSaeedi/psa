"""Chapter 9: the formulas behind the short numbers of the text, each evaluated term by term.

    python companion/ch09/formulas.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import constant  # noqa: E402

import equilibrium as e  # noqa: E402

KB, NA = 1.380649e-23, 6.02214076e23          # exact by definition of the SI
YAR = constant("air_argon")


def standard_pressure(h):
    """p/p0 at height h (m): hydrostatics with a linear temperature (ussa1976, eq. 33a)."""
    t0, lapse, g, molar = 288.15, 0.0065, 9.80665, 0.0289644
    return (1 - lapse * h / t0) ** (g * molar / (e.R * lapse))


def one_site_through(p1, q1, p2, q2):
    """b and qmax of the Langmuir curve through two measured points."""
    s = q2 / q1
    b = (p2 - s * p1) / (p1 * p2 * (s - 1))
    return b, q2 * (1 + b * p2) / (b * p2)


def lost_share(high, low):
    """O2 desorbed with the waste / O2 fed with the removed N2, one temperature."""
    u, v = e.loadings(*high, e.T0), e.loadings(*low, e.T0)
    return (u[1] - v[1]) / ((u[0] - v[0]) * e.YO / e.YN)


def flux(p, molar=28.0134e-3, T=e.T0):
    """Molecules that hit 1 m2 in 1 s; p in Pa."""
    return p / math.sqrt(2 * math.pi * molar / NA * KB * T)


def swing_map(dT, cp=e.CP):
    """One pass of the heat balance: swing assumed -> (loadings hot, cold, swing found)."""
    po = 5 * e.YO / e.YN
    hot, cold = e.loadings(5, po, e.T0 + dT / 2), e.loadings(.8, .2, e.T0 - dT / 2)
    heat = e.HEAT["N2"] * (hot[0] - cold[0]) + e.HEAT["O2"] * (hot[1] - cold[1])
    return hot, cold, heat / 1000 / cp


def removal(purity=0.93):
    """mol of N2 to remove for 1 mol of product when no O2 is lost: balance of N2 + Ar."""
    return purity / e.YO * (e.YN + YAR) - (1 - purity)


def main() -> None:
    bn, bo = e.affinity("N2", e.T0), e.affinity("O2", e.T0)
    po = 5 * e.YO / e.YN
    d1 = swing_map(0)[2]
    hot, cold, d2 = swing_map(d1)
    k = (d1 - d2) / d1
    f = lambda b: b / ((1 + 5 * b) * (1 + .8 * b))                          # noqa: E731
    low91 = [a - b for a, b in zip(e.loadings(5, po, e.T0), e.loadings(.9, .1, e.T0))]
    terms = []
    for P in (.3, 1.0):
        x, y = e.YN * P, e.YO * P
        a, b = 1 + 13.5 * x + .28 * y, 1 + .7 * x + .28 * y
        top, bottom = 1.15 * 13.5 / a + 1.85 * .7 / b, .28 * (1.15 / a + 1.85 / b)
        terms.append(f"  {P} bar: pN {x:.4f}, pO {y:.4f}; D1 {a:.3f}, D2 {b:.3f}; {top:.3f}/{bottom:.4f}"
                     f" = {top / bottom:.2f}; strong sites full {13.5 * x / a:.3f}")
    eps = e.HEAT["N2"] - e.R * e.T0
    save = [
        f"b0 N2 {e.B0['N2']:.4e} 1/atm x exp({e.HEAT['N2'] / e.R / e.T0:.3f}) = {bn:.4f}",
        f"b0 O2 {e.B0['O2']:.4e} 1/atm x exp({e.HEAT['O2'] / e.R / e.T0:.3f}) = {bo:.4f}",
        f"1/T difference 23 to 33 C: {1 / 306.15 - 1 / 296.15:.4e} 1/K;"
        f" exponent N2 {e.HEAT['N2'] / e.R * (1 / 306.15 - 1 / 296.15):.3f}",
        f"  exponent O2 {e.HEAT['O2'] / e.R * (1 / 306.15 - 1 / 296.15):.3f}",
        f"f(b): ours {f(bn):.4f}, best {f(.5):.4f}, ten times {f(10 * bn):.4f}; ratio {f(bn) / f(.5):.3f}",
        f"O2 lost, gas 0.8/0.2: {lost_share((5, po), (.8, .2)):.4f}; 0.9/0.1:"
        f" {lost_share((5, po), (.9, .1)):.4f}, dq {low91[0]:.3f} and {low91[1]:.4f}",
        f"heat, pass 1: swing {d1:.3f}",
        f"heat, pass 2: {e.T0 + d1 / 2 - 273.15:.1f} and {e.T0 - d1 / 2 - 273.15:.1f} C;"
        f" b(N2) {e.affinity('N2', e.T0 + d1 / 2):.3f}, {e.affinity('N2', e.T0 - d1 / 2):.3f};"
        f" swing {d2:.2f}",
        f"  slope {k:.3f}; straight-line estimate {d1 / (1 + k):.2f} K;"
        f" cp doubled {d1 / 2 / (1 + k / 2):.2f} K",
        "two kinds of site, selectivity term by term", *terms,
        "one site through (0.3, 1.2445) and (1, 1.8335) bar: b {:.3f}, qmax {:.3f}".format(
            *one_site_through(.3, 1.2445, 1, 1.8335)),
        f"N2 to remove for 1 mol of product: {removal():.4f} mol; O2 half lost:"
        f" {2 * (removal() + .07) - .07:.4f}, N2 only {2 * .93 / e.YO * e.YN - (1 - .93 - .93 / e.YO * YAR):.3f}",
        f"Kabul, 1790 m: p/p0 {standard_pressure(1790):.4f}; exponent {9.80665 * .0289644 / e.R / .0065:.3f};"
        f" base {1 - .0065 * 1790 / 288.15:.4f}",
        f"flux of N2 at 1 atm, 23 C: {flux(101325):.3e} 1/(m2 s); mass of a molecule {28.0134e-3 / NA:.3e} kg",
        f"v_s: kT {KB * e.T0:.4e} J x b {bn / 101325:.4e} 1/Pa x exp(-{eps / e.R / e.T0:.3f})"
        f" = {KB * e.T0 * bn / 101325 * math.exp(-eps / e.R / e.T0) * 1e27:.5f} nm3",
        f"R T / P at 0 C, 1 atm: {e.R * 273.15 / e.ATM:.3f} L/mol; x 3.6 = {3.6 * e.R * 273.15 / e.ATM:.1f} m3/h",
    ]
    e.save("z_formulas", save)


if __name__ == "__main__":
    main()
