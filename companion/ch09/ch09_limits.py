"""Chapter 9: how far the main answers move when an assumption is changed, one at a time.

    python companion/ch09/ch09_limits.py

Measured points: NIST ISODB (public library), companion/ch09/data/*.csv. The first column of
each file names the sample, the last one the record.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import constant  # noqa: E402

import equilibrium as e  # noqa: E402
import formulas as f  # noqa: E402

HIGH, LOW = (5.0, 5.0 * e.YO / e.YN), (0.8, 0.2)
CP_GAS = 29.0                                 # J/(mol K), diatomic gas
VOID = 0.39 / 625 + 0.33 / (625 / (1 - 0.39))  # m3/kg: between and inside the pellets (sun2023)


def rows(name):
    with open(os.path.join(HERE, "data", name), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def pair(bn, bo, p):
    """Extended Langmuir loadings (mmol/g) for any two constants (1/atm)."""
    d = 1 + bn * p[0] + bo * p[1]
    return e.QMAX * bn * p[0] / d, e.QMAX * bo * p[1] / d


def loss(bn, bo, high=HIGH, low=LOW):
    """(dq_N, dq_O, share of the feed O2 lost from the surface) at one temperature."""
    u, v = pair(bn, bo, high), pair(bn, bo, low)
    dn, do = u[0] - v[0], u[1] - v[1]
    return dn, do, do / (dn * e.YO / e.YN)


def measured_alpha(row):
    y = float(row["y_N2"])
    return float(row["q_N2"]) / float(row["q_O2"]) / (y / (1 - y))


def pure_loading(sample, p_atm):
    """Linear interpolation between the two measured points around p_atm."""
    pts = [(float(r["p_bar"]) / 1.01325, float(r["q_mmol_g"])) for r in rows("pure_points.csv")
           if r["sample"] == sample]
    pts.sort()
    for (a, qa), (b, qb) in zip(pts, pts[1:]):
        if a <= p_atm <= b:
            return qa + (qb - qa) * (p_atm - a) / (b - a)
    raise ValueError((sample, p_atm))


def swing(alpha=None, gas=False, sorbed=False):
    """Heat balance by bisection. alpha: b_O = b_N/alpha at 23 C, same heat of O2.
    gas / sorbed: also warm the air of the cycle / the adsorbed gas."""
    k = 1.0 if alpha is None else e.affinity("N2", e.T0) / alpha / e.affinity("O2", e.T0)

    def ends(d):
        hot = pair(e.affinity("N2", e.T0 + d / 2), k * e.affinity("O2", e.T0 + d / 2), HIGH)
        cold = pair(e.affinity("N2", e.T0 - d / 2), k * e.affinity("O2", e.T0 - d / 2), LOW)
        return hot, cold

    def miss(d):
        h, c = ends(d)
        cap = 1000 * e.CP
        if gas:
            cap += (h[0] - c[0]) / e.YN * CP_GAS
        if sorbed:
            cap += (sum(h) + sum(c)) / 2 * CP_GAS
        return e.HEAT["N2"] * (h[0] - c[0]) + e.HEAT["O2"] * (h[1] - c[1]) - cap * d
    a, b = 0.0, 60.0
    for _ in range(80):
        m = (a + b) / 2
        a, b = (m, b) if miss(m) > 0 else (a, m)
    h, c = ends(a)
    return h[0] - c[0], h[1] - c[1], a


def bed_mass(dn, do, mol=None):
    """kg of zeolite with the lost O2 made good: net N2 removal is dn - do yN/yO."""
    mol = 30 * f.removal() if mol is None else mol
    return mol / (dn - do * e.YN / e.YO)


def three(tag, v):
    return f"{tag}: dq_N {v[0]:.4f}, dq_O {v[1]:.4f}, lost share {v[2]:.4f}"


def main() -> None:
    bn, bo = e.affinity("N2", e.T0), e.affinity("O2", e.T0)
    out = [f"total pressure of the feed {5 / e.YN:.3f} atm absolute"]
    for r in rows("mixture_points.csv"):
        y, p = float(r["y_N2"]), float(r["P_bar"]) / 1.01325
        q = e.loadings(y * p, (1 - y) * p, float(r["T_K"]))
        ours = e.affinity("N2", 303) / e.affinity("O2", 303)
        out.append(f"mixture {r['sample']}, y_N {y}: measured alpha {measured_alpha(r):.2f};"
                   f" our constants {q[0]:.3f}, {q[1]:.4f}, alpha {ours:.2f}")
    b43 = e.affinity("N2", 316.15), e.affinity("O2", 316.15)
    out += [three("this chapter", loss(bn, bo)),
            three("alpha 5.1", loss(bn, bn / 5.1)),
            three("alpha 3", loss(bn, bn / 3)),
            three(f"b_N 0.5, same b_O (alpha {.5 / bo:.2f})", loss(.5, bo)),
            f"  denominators {1 + .5 * 5 + bo * HIGH[1]:.3f} and {1 + .4 + bo * .2:.3f}",
            three(f"b_N 0.5, same alpha {bn / bo:.2f}", loss(.5, .5 * bo / bn)),
            three("gas after regeneration 0.9/0.1", loss(bn, bo, low=(.9, .1))),
            three("43 C, constants of 43 C", loss(*b43))]
    base, sorb, both = swing(), swing(sorbed=True), swing(gas=True, sorbed=True)
    mean = (sum(e.loadings(*HIGH, e.T0 + base[2] / 2)) + sum(e.loadings(*LOW, e.T0 - base[2] / 2))) / 2
    out += [f"heat balance: dq_N {base[0]:.4f}, dT {base[2]:.2f}; mean loading {mean:.2f} mmol/g,"
            f" its heat capacity {mean * CP_GAS / 1000 / e.CP:.3f} of the zeolite",
            f"  with the adsorbed gas: {sorb[0]:.4f}, {sorb[2]:.2f}; with the air too: {both[0]:.4f}, {both[2]:.2f}"]
    a5 = swing(alpha=5.1)
    out += [f"mass, lost O2 made good: {bed_mass(*base[:2]):.1f} kg; alpha 5.1: dq_N {a5[0]:.3f}, dq_O {a5[1]:.4f},"
            f" lost {a5[1] / (a5[0] * e.YO / e.YN):.3f}, {bed_mass(*a5[:2]):.0f} kg"]
    T = e.T0 + base[2] / 2, e.T0 - base[2] / 2
    void = [VOID * 101325 / e.R * (h / T[0] - c / T[1]) for h, c in zip(HIGH, LOW)]
    out.append(f"void gas {VOID:.2e} m3/kg: N2 {void[0]:.3f}, O2 {void[1]:.4f} mol/kg, ratio {void[1] / void[0]:.3f}"
               f" (air {e.YO / e.YN:.3f}); mass with it {bed_mass(base[0] + void[0], base[1] + void[1]):.1f} kg")
    feed = 2 * .93 / e.YO
    out.append(f"half the O2 lost: argon fed {feed * f.YAR:.3f} mol/s; N2 fed {feed * e.YN:.3f};"
               f" to remove {feed * e.YN - .07:.3f} to {feed * e.YN:.3f}; mass"
               f" {30 * (feed * e.YN - .07) / base[0]:.0f} to {30 * feed * e.YN / base[0]:.0f} kg")
    ours = e.loadings(5, 0, 303)[0] - e.loadings(.8, 0, 303)[0]
    for s in ("lilsx", "li100"):
        h, c = pure_loading(s, 5), pure_loading(s, .8)
        out.append(f"pure N2 at 303 K, {s}: q(5) {h:.2f}, q(0.8) {c:.2f}, difference {h - c:.2f};"
                   f" ours {ours:.2f}; ratio {(h - c) / ours:.2f}")
    ar = 5 * constant("air_argon") / e.YN
    out.append(f"argon {ar:.3f} atm counted as O2: q_N {e.loadings(5, HIGH[1] + ar, e.T0)[0]:.4f}"
               f" against {e.loadings(*HIGH, e.T0)[0]:.4f}")
    for P in (.3, 1.0, 3.0):
        x, y = e.YN * P, e.YO * P
        d1, d2 = 1 + 13.5 * x + .28 * y, 1 + .7 * x + .28 * y
        s, w = 1.15 * 13.5 / d1, 1.85 * .7 / d2
        o = .28 * (1.15 / d1 + 1.85 / d2)
        out.append(f"two kinds of site, air at {P} bar: pN {x:.3f}, pO {y:.4f}, D1 {d1:.2f}, D2 {d2:.3f},"
                   f" {s + w:.4f}/{o:.4f} = {(s + w) / o:.2f}; share of the N2 on strong sites {s / (s + w):.2f}")
    e.save("z_limits", out)


if __name__ == "__main__":
    main()
