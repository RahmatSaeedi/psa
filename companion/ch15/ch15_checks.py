"""Chapter 15: numbers that the reviews questioned, and hand estimates of the lessons,
recalculated from the constants.

    python companion/ch15/ch15_checks.py
"""
from __future__ import annotations

import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import constant, write_output  # noqa: E402
from ch09 import equilibrium as EQ  # noqa: E402
from ch15 import metrics as M  # noqa: E402

PH = constant("cycle_n2_pressure_high") / M.YN
LOW = (0.8, 0.2)


def loads(p, t, alpha=None):
    """Extended Langmuir. alpha: b_O = b_N / alpha at 23 C, same heat of O2."""
    bn, bo = EQ.affinity("N2", t), EQ.affinity("O2", t)
    if alpha:
        bo *= EQ.affinity("N2", EQ.T0) / EQ.affinity("O2", EQ.T0) / alpha
    d = 1 + bn * p[0] + bo * p[1]
    return EQ.QMAX * bn * p[0] / d, EQ.QMAX * bo * p[1] / d


def cycle(p_high=PH, low=LOW, alpha=None, dt=None):
    """Surface and void changes (mol/kg); the temperature swing by bisection of the
    heat balance (metrics.swing repeats guesses instead), or a fixed swing dt."""
    high = (M.YN * p_high, M.YO * p_high)

    def ends(d):
        return loads(high, EQ.T0 + d / 2, alpha), loads(low, EQ.T0 - d / 2, alpha)

    a, b = (0.0, 60.0) if dt is None else (dt, dt)
    for _ in range(80 if dt is None else 0):
        m = (a + b) / 2
        h, c = ends(m)
        heat = EQ.HEAT["N2"] * (h[0] - c[0]) + EQ.HEAT["O2"] * (h[1] - c[1])
        a, b = (m, b) if heat > 1000 * EQ.CP * m else (a, m)
    h, c = ends(a)
    gas = [M.gas_held(x, EQ.T0 + a / 2) - M.gas_held(y, EQ.T0 - a / 2) for x, y in zip(high, low)]
    return dict(h=h, c=c, dt=a, sn=h[0] - c[0], so=h[1] - c[1], vn=gas[0], vo=gas[1])


def psi(r, voids=True):
    return M.bed_balance(r["sn"] + voids * r["vn"], r["so"] + voids * r["vo"])[2]


def slopes(y_p, y_w):
    """d(psi)/d(y_W) and d(psi)/d(y_P) of the relation with three mole fractions."""
    d = M.YO * (y_p - y_w) ** 2
    return -y_p * (y_p - M.YO) / d, -y_w * (M.YO - y_w) / d


def main() -> None:
    out = ["selectivity at 23 C, P (atm): surface N2 O2; voids N2 O2; swing (K)",
           "      lost by surface, voids; recovery; recovery with voids left out"]
    for al, p in ((None, PH), (5.1, PH), (None, 4), (None, 10), (5.1, 4), (5.1, 10)):
        r = cycle(p, alpha=al)
        f = M.bed_balance(r["sn"] + r["vn"], r["so"] + r["vo"])[0] * M.YO
        ratio = (r["so"] + r["vo"]) / (r["sn"] + r["vn"])
        out += [f"{al or 11.3}, {p:.2f}: {r['sn']:.4f} {r['so']:.4f}; {r['vn']:.4f} {r['vo']:.4f}; {r['dt']:.2f}",
                f"      {r['so'] / f:.3f}, {r['vo'] / f:.3f}; {psi(r):.4f}; {psi(r, False):.4f};"
                f" ratio {ratio:.4f}, short form {1 - ratio * M.YN / M.YO:.4f}"]
    r = cycle()
    out += [f"end loadings N2 {r['h'][0]:.4f} {r['c'][0]:.4f}, O2 {r['h'][1]:.5f} {r['c'][1]:.5f}",
            f"  b_N, b_O hot {EQ.affinity('N2', EQ.T0 + r['dt'] / 2):.4f} {EQ.affinity('O2', EQ.T0 + r['dt'] / 2):.5f},"
            f" cold {EQ.affinity('N2', EQ.T0 - r['dt'] / 2):.4f} {EQ.affinity('O2', EQ.T0 - r['dt'] / 2):.5f}; qmax {EQ.QMAX}",
            f"  denominators {1 + EQ.affinity('N2', EQ.T0 + r['dt'] / 2) * PH * M.YN + EQ.affinity('O2', EQ.T0 + r['dt'] / 2) * PH * M.YO:.4f}"
            f" {1 + EQ.affinity('N2', EQ.T0 - r['dt'] / 2) * .8 + EQ.affinity('O2', EQ.T0 - r['dt'] / 2) * .2:.4f}",
            f"  surface only, short form {1 - r['so'] / r['sn'] * M.YN / M.YO:.4f}"]
    for p in (4, 10):
        out.append(f"  swing held at {r['dt']:.1f} K, {p} atm: {psi(cycle(p, dt=r['dt'])):.4f}")
    g = cycle(low=(.9, .1))
    ratio = (g["so"] + g["vo"]) / (g["sn"] + g["vn"])
    out.append(f"regeneration gas 0.9/0.1: ratio {ratio:.4f}, recovery {psi(g):.4f}, short {1 - ratio * M.YN / M.YO:.4f}")
    a, b = slopes(.93, .138)
    out += [f"slopes at y_P .93, y_W .138: {a:.3f}, {b:.4f}; times .002 {a * .002:.4f}, times .01 {b * .01:.5f}"]
    beta = (r["sn"] + r["vn"]) * M.YO / M.YN
    ell = r["so"] + r["vo"]
    out += [f"lesson f: beta {beta:.4f} mol/kg, fixed loss {ell:.4f}, relative {ell / beta:.4f};"
            f" (1+u)exp(-u) at 1.10 {2.1 * math.exp(-1.1):.4f}"]
    k = dict(M.FRONT)
    for name, t in (("tau 1.5", 26.56), ("tau 1.5", 26.6), ("tau 3", 19.4)):
        y, s = M.front(t, **dict(k, tau=float(name[4:])))
        out.append(f"front {name}, t_a {t}: purity {y:.4f}, recovery {s:.4f}")
    out.append(f"  10 to 90 % of X_F takes {2 * math.log(9):.3f} tau = {2 * math.log(9) * 1.5:.2f} s")
    out += [f"  t_s 27: purity at t_a {t}: {M.front(t, **dict(k, t_s=27.0))[0]:.4f}, recovery {M.front(t, **dict(k, t_s=27.0))[1]:.4f}"
            for t in (26.6, 23.2)]
    v20 = 100 * M.TN / 293.15
    ya = .94 / (1 + M.RA)
    out += ["offer A, one correction alone (offer B 0.95; per O2 1.0215):",
            f"  motor {.8 / .93:.4f}, loads {86 / 100:.4f}, reference state {80 / v20:.4f}, purity {.8 / ya:.4f}",
            f"offer B if its cubic metre were at 20 C: {.95 / .93 * 293.15 / M.TN:.4f}; A {(80 / .93 + 6) / v20 / ya:.4f}"]
    w = M.isothermal(6)
    out += [f"exercise 10: {w:.1f} J/mol; {w / M.YO * M.CN / M.KWH:.5f}; / .603 {w / M.YO * M.CN / M.KWH / .603:.5f};"
            f" with 0.21 {w / .21 * M.CN / M.KWH:.4f}; paper .2587 / .603 = {.2587 / .603:.4f}"]
    s = M.recovery_from_analyses(.92, .150, y_f=.2095)
    f = M.feed_needed(.92, 60, s, y_f=.2095)
    out += [f"example 2 with air O2 0.2095: recovery {s:.4f}, feed {f:.1f}, waste {f - 60:.1f}, O2 in {f * .2095:.2f} out {55.2 + (f - 60) * .150:.2f}",
            f"  93 % product read as 100 minus N2: {M.by_difference(.93):.5f}"]
    write_output(__file__, "z_checks", [w for r in out for w in textwrap.wrap(
        r, 78, subsequent_indent="      ", drop_whitespace=False, break_on_hyphens=False)])


if __name__ == "__main__":
    main()
