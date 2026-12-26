"""Chapter 10: entropy, chemical potential, the reduced grand potential, reciprocity,
ideal adsorbed solution theory (IAST), isosteric heat, and a test on measured mixtures.

    python companion/ch10/mixture_thermo.py

Pressures in bar (absolute), loadings in mmol/g = mol/kg, energies in J/mol.
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, write_output  # noqa: E402

R = constant("gas_constant")
ATM = 1.01325                       # bar
TODAY = "2026-12-24"
TYPO = ("10.1016095042149600014x.Isotherm8", 1.212)   # 0.951 in the table; 0.691 in the later figure


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in (textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False) or [""])])


# ---- data -------------------------------------------------------------------
def rows(name):
    with open(os.path.join(HERE, "data", name), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def pure_points(sample, gas, T):
    return np.array([(float(r["p_bar"]), float(r["q_mmol_g"])) for r in rows("pure.csv")
                     if (r["sample"], r["gas"], int(r["T_K"])) == (sample, gas, T)
                     and (r["nist_file"], float(r["p_bar"])) != TYPO])


def mixture_points(sample):
    return [tuple(float(r[k]) for k in ("P_bar", "y_N2", "q_N2", "q_O2"))
            for r in rows("mixtures.csv") if r["sample"] == sample]


# ---- pure isotherms: a list of sites (m, b); one site = Langmuir -------------
# [start: iast]
def loading(sites, p):
    """Loading of a pure gas: the sum of Langmuir terms."""
    return sum(m * b * p / (1 + b * p) for m, b in sites)


def potential(sites, p):
    """Reduced grand potential: the integral of q dp/p, term by term."""
    return sum(m * math.log1p(b * p) for m, b in sites)


def reference_pressure(sites, phi):
    """Pressure of the pure gas that gives the same reduced grand potential."""
    low, high = 0.0, 1.0
    while potential(sites, high) < phi:
        high *= 2
    for _ in range(100):
        mid = (low + high) / 2
        low, high = (mid, high) if potential(sites, mid) < phi else (low, mid)
    return high


def iast(n2, o2, p_n, p_o):
    """Loadings of two gases in an ideal adsorbed solution, and (phi, P_N, P_O)."""
    low, high = 0.0, 50.0
    for _ in range(100):
        phi = (low + high) / 2
        total = p_n / reference_pressure(n2, phi) + p_o / reference_pressure(o2, phi)
        low, high = (phi, high) if total > 1 else (low, phi)
    P_n, P_o = reference_pressure(n2, phi), reference_pressure(o2, phi)
    x = p_n / P_n
    q = 1 / (x / loading(n2, P_n) + (1 - x) / loading(o2, P_o))
    return x * q, (1 - x) * q, (phi, P_n, P_o)
# [end: iast]


def extended(n2, o2, p_n, p_o):
    """Extended Langmuir with a separate qmax for each gas (one site each)."""
    (Qn, bn), (Qo, bo) = n2[0], o2[0]
    d = 1 + bn * p_n + bo * p_o
    return Qn * bn * p_n / d, Qo * bo * p_o / d


# [start: sites]
def two_site(n2, o2, p_n, p_o):
    """Competition on each kind of site separately; both gases see the same sites."""
    q_n = q_o = 0.0
    for (m, b_n), (_, b_o) in zip(n2, o2):
        d = 1 + b_n * p_n + b_o * p_o
        q_n, q_o = q_n + m * b_n * p_n / d, q_o + m * b_o * p_o / d
    return q_n, q_o
# [end: sites]


def alpha(q_n, q_o, y_n):
    return q_n / q_o * (1 - y_n) / y_n


# ---- fits (least squares on the loading, every point with the same weight) ---
def fit_pure(points, sites):
    start = [3, .3] if sites == 1 else [1.5, 1.0, 2.5, .05]

    def unpack(t):
        e = np.exp(t)
        return [(e[2 * k], e[2 * k + 1]) for k in range(sites)]
    s = least_squares(lambda t: loading(unpack(t), points[:, 0]) - points[:, 1], np.log(start),
                      xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=5000)
    return unpack(s.x), float(np.sqrt(np.mean(s.fun**2)))


def fit_shared(n_pts, o_pts, free_o2=False, ratio=1.0):
    """Two kinds of sites with the same numbers for both gases. O2: one b for all sites,
    or (free_o2) its own b on each kind, or a fixed ratio b(strong)/b(ordinary)."""
    def unpack(t):
        e = np.exp(t)
        return ([(e[0], e[2]), (e[1], e[3])], [(e[0], e[4] * (1 if free_o2 else ratio)), (e[1], e[-1])])

    def miss(t):
        n, o = unpack(t)
        return np.r_[loading(n, n_pts[:, 0]) - n_pts[:, 1], loading(o, o_pts[:, 0]) - o_pts[:, 1]]
    start = [1.2, 3, 1, .1, .03] + ([.06] if free_o2 else [])
    s = least_squares(miss, np.log(start), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=5000)
    k = len(n_pts)
    return *unpack(s.x), float(np.sqrt(np.mean(s.fun[:k]**2))), float(np.sqrt(np.mean(s.fun[k:]**2)))


# ---- order of filling ---------------------------------------------------------
def routes(n2, o2, p_n, p_o):
    """Phi of the extended model from vacuum to (p_n, p_o): N2 first, and O2 first."""
    (Qn, bn), (Qo, bo) = n2[0], o2[0]
    x, y = bn * p_n, bo * p_o
    both = math.log1p(x + y)
    return (Qn * math.log1p(x) + Qo * (both - math.log1p(x)),
            Qo * math.log1p(y) + Qn * (both - math.log1p(y)))


# ---- heat -----------------------------------------------------------------------
def pressure_at(sites, q):
    low, high = 0.0, 1.0
    while loading(sites, high) < q:
        high *= 2
    for _ in range(100):
        mid = (low + high) / 2
        low, high = (mid, high) if loading(sites, mid) < q else (low, mid)
    return high


def isosteric(p1, T1, p2, T2):
    """Heat of adsorption (J/mol) from two pressures with the same loading."""
    return R * math.log(p2 / p1) / (1 / T1 - 1 / T2)


def fit_two_temperatures(a, Ta, b, Tb):
    """Dual-site N2 isotherm at two temperatures: common m1, m2; b_k = B_k exp[Q_k/R (1/T-1/Ta)]."""
    def unpack(t):
        m1, m2, b1, b2 = np.exp(t[:4])
        f = [math.exp(1000 * t[k] / R * (1 / Tb - 1 / Ta)) for k in (4, 5)]
        return [(m1, b1), (m2, b2)], [(m1, b1 * f[0]), (m2, b2 * f[1])], 1000 * t[4], 1000 * t[5]

    def miss(t):
        u, v, *_ = unpack(t)
        return np.r_[loading(u, a[:, 0]) - a[:, 1], loading(v, b[:, 0]) - b[:, 1]]
    s = least_squares(miss, [*np.log([.7, 2.8, 1, .1]), 25, 18], xtol=1e-14, ftol=1e-14, gtol=1e-14)
    return *unpack(s.x), float(np.sqrt(np.mean(s.fun**2)))


def two_site_heat(sites, Q1, Q2, p):
    """Isosteric heat of the dual-site model: average weighted with m th (1 - th)."""
    w = [m * b * p / (1 + b * p)**2 for m, b in sites]
    return (w[0] * Q1 + w[1] * Q2) / sum(w)


def least_work(product, feed, RT):
    """Least work (J per mol of product) to take a product of any purity from a large amount of feed
    at the same pressure and temperature: RT sum y_P ln(y_P/y_F)."""
    return RT * sum(y * math.log(y / f) for y, f in zip(product, feed) if y > 0)


def main() -> None:
    T = 303.0
    RT = R * T
    # lesson a, b
    s2 = R * math.log(2)
    Qn, T0 = constant("lilsx_n2_heat"), 296.15
    yo = constant("air_oxygen")
    wmin = RT * math.log(1 / yo)
    air = (yo, constant("air_argon"), constant("air_nitrogen"))
    work93 = least_work((.93, .04, .03), air, RT)
    save("a_entropy", [
        f"doubling the volume of 1 mol: R ln 2 = {s2:.3f} J/(mol K); reversible work at 303 K {RT * math.log(2):.0f} J",
        f"adsorbing 1 mol N2 at 23 C: Q/T = {Qn / T0:.1f} J/(mol K) = {Qn / T0 / s2:.1f} halvings",
        f"RT at 303 K = {RT:.1f} J/mol; mu(4 bar) - mu(0.8 bar) = {RT * math.log(5):.0f} J/mol",
        f"least work for 1 mol O2 from air to pure at the same pressure: {wmin:.0f} J/mol",
        f"  = {wmin * 101325 / (R * 273.15) / 3.6e6:.4f} kWh per m3 at 0 C and 1 atm",
        f"product 93 % O2, 4 % Ar, 3 % N2: {work93:.0f} J per mol of product, {work93 / .93:.0f} J per mol of O2 in it",
    ])

    # pure isotherms of the puzzle sample
    n_pts, o_pts = pure_points("li100", "N2", 303), pure_points("li100", "O2", 303)
    n1, en1 = fit_pure(n_pts, 1)
    n2, en2 = fit_pure(n_pts, 2)
    o1, eo1 = fit_pure(o_pts, 1)
    P, y, qn, qo = mixture_points("li100")[0]
    pn, po = P * y, P * (1 - y)
    sn, so, esn, eso = fit_shared(n_pts, o_pts)
    save("c_pure_fits", [
        f"li100, 303 K: {len(n_pts)} N2 points to {n_pts[-1, 0]} bar, {len(o_pts)} O2 points {o_pts[0, 0]} to {o_pts[-1, 0]} bar",
        f"N2 one site  qmax {n1[0][0]:.4f}  b {n1[0][1]:.4f}  rms {en1:.4f}",
        f"O2 one site  qmax {o1[0][0]:.4f}  b {o1[0][1]:.5f}  rms {eo1:.4f}",
        f"N2 two sites m {n2[0][0]:.4f} b {n2[0][1]:.4f}; m {n2[1][0]:.4f} b {n2[1][1]:.4f}  rms {en2:.4f}",
        f"shared sites m1 {sn[0][0]:.4f} m2 {sn[1][0]:.4f}; N2 b1 {sn[0][1]:.4f} b2 {sn[1][1]:.5f};",
        f"             O2 b {so[0][1]:.5f}; rms N2 {esn:.4f}, O2 {eso:.4f}",
        f"point: P {P} bar, y {y}: pN {pn:.3f}, pO {po:.3f} bar",
        f"Phi N2 at pN: {potential(n1, pn):.4f}; Phi O2 at pO: {potential(o1, po):.4f}",
        *[f"  Phi at {p:5.1f} bar: N2 {potential(n1, p):.3f}  O2 {potential(o1, p):.3f}" for p in (1, 2, 4, 8, 16, 24)],
    ])

    # lesson d
    r1, r2 = routes(n1, o1, 4, 4)
    X, Y = n1[0][1] * 4, o1[0][1] * 4
    q_e = extended(n1, o1, 4, 4)
    cross = X * Y / (1 + X + Y)**2
    save("d_reciprocity", [
        f"X = {X:.4f}, Y = {Y:.4f}; ln(1+X) {math.log1p(X):.4f}, ln(1+Y) {math.log1p(Y):.4f}, ln(1+X+Y) {math.log1p(X + Y):.4f}",
        f"to 4 + 4 bar: N2 first {r1:.4f}, O2 first {r2:.4f} mol/kg; difference {r2 - r1:.4f}",
        f"  work {RT * (r2 - r1):.0f} J/kg per cycle; for 100 kg {RT * (r2 - r1) / 10:.1f} kJ",
        f"  difference {100 * (r2 / r1 - 1):.1f} %",
        f"loadings there N2 {q_e[0]:.3f}, O2 {q_e[1]:.3f}",
        f"dqN/dlnpO = {-n1[0][0] * cross:.4f}; dqO/dlnpN = {-o1[0][0] * cross:.4f}",
    ])

    # lesson e: IAST by hand with the one-site fits
    a1 = iast(n1, o1, pn, po)
    a2 = iast(n2, o1, pn, po)
    ex = extended(n1, o1, pn, po)
    ts = two_site(sn, so, pn, po)
    lines = ["phi     P_N      P_O     pN/P_N  pO/P_O  sum"]
    for phi in (2.0, 3.0, 2.8, 2.83, round(a1[2][0], 3)):
        u, v = reference_pressure(n1, phi), reference_pressure(o1, phi)
        lines.append(f"{phi:.3f} {u:8.3f} {v:8.3f} {pn / u:8.4f} {po / v:7.4f} {pn / u + po / v:7.4f}")
    for name, z in (("one-site fits", a1), ("two-site N2 fit", a2)):
        f, u, v = z[2]
        n_, o_ = (n1 if z is a1 else n2), o1
        lines += [f"{name}: phi {f:.4f}, P_N {u:.3f}, P_O {v:.2f}, x_N {pn / u:.4f}",
                  f"  q0_N {loading(n_, u):.4f}, q0_O {loading(o_, v):.4f}; qN {z[0]:.4f}, qO {z[1]:.4f},"
                  f" alpha {alpha(z[0], z[1], y):.3f}"]
    same = iast(sn, so, pn, po)
    lines += [f"shared-site isotherms: phi {same[2][0]:.4f}, P_N {same[2][1]:.3f}, P_O {same[2][2]:.2f}, alpha {alpha(same[0], same[1], y):.3f}"]
    lines += [f"Henry ratio one-site {n1[0][0] * n1[0][1] / o1[0][0] / o1[0][1]:.2f};"
              f" two-site N2 {sum(m * b for m, b in n2) / o1[0][0] / o1[0][1]:.2f}"]
    for p in (.01, 1, 4, 10, 30):
        z, w = iast(n1, o1, p * y, p * (1 - y)), iast(n2, o1, p * y, p * (1 - y))
        s = two_site(sn, so, p * y, p * (1 - y))
        lines.append(f"P {p:5.2f} bar: alpha IAST one-site {alpha(*z[:2], y):.2f}, IAST {alpha(*w[:2], y):.2f},"
                     f" shared sites {alpha(*s, y):.2f}; P_O {w[2][2]:.1f} bar")
    save("e_iast", lines)

    # lesson f: test on measured mixtures
    lines = [f"measured li100 at {P} bar: qN {qn}, qO {qo}, alpha {alpha(qn, qo, y):.3f}",
             f"extended, own qmax : {ex[0]:.3f} {ex[1]:.4f} {alpha(*ex, y):.3f}",
             f"IAST, one-site fits: {a1[0]:.3f} {a1[1]:.4f} {alpha(a1[0], a1[1], y):.3f}",
             f"IAST, good fit     : {a2[0]:.3f} {a2[1]:.4f} {alpha(a2[0], a2[1], y):.3f}",
             f"shared two sites   : {ts[0]:.3f} {ts[1]:.4f} {alpha(*ts, y):.3f}",
             "", "sample      T    P     y_N2   meas   IAST  sites"]
    near, allp = {}, []
    names = ("li100", "li997", "bentonite", "graphite", "lilsx", "lilsx_hm", "zeolite5a")
    fits = {}
    for s in names:
        t = 296 if s == "zeolite5a" else 303
        dn, do = pure_points(s, "N2", t), pure_points(s, "O2", t)
        f2, _ = fit_pure(dn, 2)
        fo, _ = fit_pure(do, 1)
        g = fit_shared(dn, do)
        fits[s] = (f2, fo, g)
        for P_, y_, a, b in mixture_points(s):
            if y_ > .99 or b == 0:
                continue
            z, w = iast(f2, fo, P_ * y_, P_ * (1 - y_)), two_site(g[0], g[1], P_ * y_, P_ * (1 - y_))
            rec = (s, P_, y_, alpha(a, b, y_), alpha(z[0], z[1], y_), alpha(*w, y_))
            allp.append(rec)
            lines.append(f"{s:10s} {t} {P_:6.3f} {y_:6.3f} {rec[3]:6.2f} {rec[4]:6.2f} {rec[5]:6.2f}")
            if .7 < y_ < .9 and 3.9 < P_ < 9.3:
                near.setdefault(s, []).append(rec)
    lines.append("near air (0.7 < y_N2 < 0.9), mean of the points, 4 bar or 9.1 bar")
    for s, v in near.items():
        v = [r for r in v if r[1] < 4.1 or r[1] > 9]
        near[s] = [sum(r[k] for r in v) / len(v) for k in (3, 4, 5)]
        lines.append(f"  {s:10s} n={len(v)} measured {near[s][0]:.2f} IAST {near[s][1]:.2f} sites {near[s][2]:.2f}")
    for lab, sel in (("y_N2 > 0.7", lambda r: r[2] > .7), ("0.2 to 0.7", lambda r: .2 <= r[2] <= .7), ("below 0.2", lambda r: r[2] < .2)):
        v = [r for r in allp if sel(r)]
        lines.append(f"{lab}: {len(v)} points; mean of model/measured - 1: IAST {100 * np.mean([r[4] / r[3] - 1 for r in v]):+.0f} %,"
                     f" sites {100 * np.mean([r[5] / r[3] - 1 for r in v]):+.0f} %;")
        lines.append(f"    mean size of the error: IAST {100 * np.mean([abs(r[4] / r[3] - 1) for r in v]):.0f} %,"
                     f" sites {100 * np.mean([abs(r[5] / r[3] - 1) for r in v]):.0f} %")
    lines.append("poor in N2, by composition (model/measured - 1, %):")
    for lo_, hi_ in ((.2, .3), (.14, .2), (.05, .14), (0, .05)):
        v = [r for r in allp if lo_ <= r[2] < hi_]
        lines.append(f"  y_N2 {min(r[2] for r in v):.3f} to {max(r[2] for r in v):.3f}, {len(v)} points: IAST "
                     + " ".join(f"{100 * (r[4] / r[3] - 1):+.0f}" for r in v) + "; sites "
                     + " ".join(f"{100 * (r[5] / r[3] - 1):+.0f}" for r in v))
    v5 = [100 * (r[5] / r[3] - 1) for r in allp if r[0] == "zeolite5a"]
    top = [100 * (r[5] / r[3] - 1) for r in allp if r[0] == "zeolite5a" and r[1] > 5 and .7 < r[2] < .9]
    lines.append(f"5A, {len(v5)} points to 9.2 bar: mean size of the error of the shared sites {np.mean(np.abs(v5)):.1f} %;")
    lines.append(f"  near air above 5 bar: {' '.join(f'{x:+.0f}' for x in top)} %")
    lines.append("b_O(strong)/b_O(ordinary) held, the other constants fitted again:")
    for k in (.5, 1, 2):
        g = fit_shared(n_pts, o_pts, ratio=k)
        lines.append(f"  ratio {k}: rms N2 {g[2]:.4f} ({100 * (g[2] / esn - 1):+.0f} %), O2 {g[3]:.4f} ({100 * (g[3] / eso - 1):+.0f} %);"
                     f" alpha {alpha(*two_site(g[0], g[1], pn, po), y):.2f}")
    x_n = qn / (qn + qo)
    g_n, g_o = pn / (x_n * a2[2][1]), po / ((1 - x_n) * a2[2][2])
    lines.append(f"activity coefficients of the measured layer at the Phi of IAST: x_N {x_n:.4f}, N2 {g_n:.3f}, O2 {g_o:.3f}, ratio O2/N2 {g_o / g_n:.3f}")
    fr = fit_shared(n_pts, o_pts, True)
    lines.append(f"O2 with its own b on each kind of site: {fr[1][0][1]:.5f} and {fr[1][1][1]:.5f}; rms O2 {fr[3]:.4f}")
    lines.append(f"IAST with the pure isotherms of the shared-site model: {alpha(same[0], same[1], y):.2f} (sites {alpha(*ts, y):.2f})")
    lines.append(f"  the same at 0.01 bar: {alpha(*iast(sn, so, .01 * y, .01 * (1 - y))[:2], y):.2f}")
    # composition of the two kinds of sites in the near-air mixture
    for k in (0, 1):
        q_k = two_site(sn[k:k + 1], so[k:k + 1], pn, po)
        lines.append(f"site kind {k + 1}: qN {q_k[0]:.3f} qO {q_k[1]:.4f}, filled {sum(q_k) / sn[k][0]:.3f}, alpha {sn[k][1] / so[k][1]:.2f}, N2/O2 {q_k[0] / q_k[1]:.1f}")
    save("f_mixtures", lines)

    # lesson g: heat on 5A between 296 and 318 K
    A = {(g, t): pure_points("zeolite5a", g, t) for g in ("N2", "O2") for t in (296, 318)}
    sa, sb, Q1, Q2, eq = fit_two_temperatures(A["N2", 296], 296, A["N2", 318], 318)
    ia, _ = fit_pure(A["N2", 296], 2)
    ib, _ = fit_pure(A["N2", 318], 2)
    oa, _ = fit_pure(A["O2", 296], 1)
    ob, _ = fit_pure(A["O2", 318], 1)
    lines = [f"dual-site, both temperatures: m1 {sa[0][0]:.4f}, m2 {sa[1][0]:.4f}, b(296) {sa[0][1]:.4f}, {sa[1][1]:.5f};",
             f"  b(318) {sb[0][1]:.4f}, {sb[1][1]:.5f}; Q1 {Q1:.0f}, Q2 {Q2:.0f} J/mol; rms {eq:.4f}",
             f"1 % error in one pressure: {R * .01 / (1 / 296 - 1 / 318):.0f} J/mol",
             "q     p(296)  p(318)  Q separate fits  Q dual-site  | O2: p, p, Q"]
    for q in (.1, .2, .4, .6, .8, 1.0, 1.2, 1.5, 1.8, 2.0):
        u, v = pressure_at(ia, q), pressure_at(ib, q)
        tail = ""
        if q <= 1.4:
            c, d = pressure_at(oa, q), pressure_at(ob, q)
            tail = f" | {c:7.3f} {d:7.3f} {isosteric(c, 296, d, 318):7.0f}"
        lines.append(f"{q:.1f} {u:8.4f} {v:8.4f} {isosteric(u, 296, v, 318):8.0f} {two_site_heat(sa, Q1, Q2, pressure_at(sa, q)):8.0f}{tail}")
    def heat_between(lo, hi):                        # integral of Q dq along the dual-site curve
        qs = np.linspace(lo, hi, 401)
        v = [two_site_heat(sa, Q1, Q2, pressure_at(sa, x)) for x in qs]
        return float(np.trapezoid(v, qs)) if hasattr(np, "trapezoid") else float(np.trapz(v, qs))
    q0 = two_site_heat(sa, Q1, Q2, 1e-9)
    hh = heat_between(.5, 1.35) / 1000
    lines += [f"limit of zero loading {q0:.0f} J/mol",
              f"heat from q = 0.5 to 1.35: {hh:.2f} J/g; mean {hh / .85:.2f} J/mmol; with the zero-loading value {q0 * .85 / 1000:.2f} J/g"]
    th = [[b * p / (1 + b * p) for _, b in sa] for p in (pressure_at(sa, .5), pressure_at(sa, 1.35))]
    lines.append(f"  filled fractions at 0.5: {th[0][0]:.4f} {th[0][1]:.4f}; at 1.35: {th[1][0]:.4f} {th[1][1]:.4f};"
                 f" sum of Q m dtheta {sum(Qk * m * (th[1][k] - th[0][k]) for k, ((m, _), Qk) in enumerate(zip(sa, (Q1, Q2)))) / 1000:.2f} J/g")
    qs = np.linspace(.5, 1.35, 401)
    vs = np.array([isosteric(pressure_at(ia, x), 296, pressure_at(ib, x), 318) for x in qs])
    hs = float(np.sum((vs[1:] + vs[:-1]) / 2 * np.diff(qs))) / 1000
    s0 = isosteric(sum(m * b for m, b in ib), 296, sum(m * b for m, b in ia), 318)
    lines += [f"separate fits: zero loading {s0:.0f} J/mol; integral {hs:.2f} J/g; with the zero-loading value"
              f" {s0 * .85 / 1000:.2f} J/g ({100 * (s0 * .85 / 1000 / hs - 1):.0f} % more; joint fit {100 * (q0 * .85 / 1000 / hh - 1):.0f} %)"]
    save("g_heat", lines)

    # lesson h: the cycle of chapter 9 at 30 C, measured isotherms
    yn = constant("air_nitrogen")
    hi, lo = constant("cycle_n2_pressure_high") * ATM, constant("cycle_n2_pressure_low") * ATM
    high, low = (hi, hi * yo / yn), (lo, .2 * ATM)
    qm = constant("lilsx_saturation")
    b9 = [constant(f"lilsx_{g}_b0") * 100 * math.exp(constant(f"lilsx_{g}_heat") / RT) for g in ("n2", "o2")]
    nine = ([(qm, b9[0])], [(qm, b9[1])])

    def cycle(f):
        u, v = f(*high), f(*low)
        dn, do = u[0] - v[0], u[1] - v[1]
        return u[0], v[0], u[1], v[1], dn, do, 100 * do / (dn * yo / yn)
    models = {"chapter 9 constants": lambda a, b: extended(*nine, a, b),
              "li100 shared sites": lambda a, b: two_site(sn, so, a, b),
              "li100 IAST": lambda a, b: iast(n2, o1, a, b),
              "li997 shared sites": lambda a, b: two_site(*fits["li997"][2][:2], a, b),
              "bentonite shared": lambda a, b: two_site(*fits["bentonite"][2][:2], a, b),
              "graphite shared": lambda a, b: two_site(*fits["graphite"][2][:2], a, b)}
    lines = [f"high pN {high[0]:.3f} pO {high[1]:.3f}; low pN {low[0]:.4f} pO {low[1]:.4f} bar",
             f"chapter 9 at 303 K: b {b9[0]:.4f}, {b9[1]:.5f} 1/bar; alpha {b9[0] / b9[1]:.2f}",
             "model                qN hi  qN lo  qO hi  qO lo   dqN    dqO   lost%  alpha"]
    cyc = {}
    for k, f in models.items():
        c = cyc[k] = cycle(f)
        lines.append(f"{k:20s} " + " ".join(f"{v:6.3f}" for v in c[:4]) + f" {c[4]:6.3f} {c[5]:6.4f} {c[6]:6.1f} {c[0] / c[2] * high[1] / high[0]:7.2f}")
    kappa = (low[1] / low[0]) / (high[1] / high[0])
    lines.append(f"ratio of pO/pN at the two ends, low/high: {kappa:.3f}")
    for k, c in cyc.items():
        ah, al = c[0] / c[2] * high[1] / high[0], c[1] / c[3] * low[1] / low[0]
        lines.append(f"  {k:20s} alpha high {ah:.2f}, low {al:.2f}; lost from the two alphas {100 * (c[0] / ah - kappa * c[1] / al) / c[4]:.1f} %; 1/alpha high {100 / ah:.1f} %")
    lines.append(f"IAST reference pressure of O2 at the high end: {iast(n2, o1, *high)[2][2]:.1f} bar; Phi {iast(n2, o1, *high)[2][0]:.2f}")
    save("h_cycle", lines)

    # examples and exercises
    z = iast(n1, o1, 1.74, 2.26)
    lines = [f"ex1: pN 1.74 pO 2.26 bar (measured qN 1.302 qO 0.263): phi {z[2][0]:.4f} P_N {z[2][1]:.3f} P_O {z[2][2]:.3f}"
             f" qN {z[0]:.4f} qO {z[1]:.4f} alpha {alpha(z[0], z[1], .435):.3f}",
             f"  x_N {1.74 / z[2][1]:.4f} q0N {loading(n1, z[2][1]):.4f} q0O {loading(o1, z[2][2]):.4f}"]
    for phi in (1.5, 2.0, 1.97):
        u, v = reference_pressure(n1, phi), reference_pressure(o1, phi)
        lines.append(f"  phi {phi}: {u:.4f} {v:.4f} {1.74 / u:.4f} {2.26 / v:.4f} {1.74 / u + 2.26 / v:.4f}")
    for g, lab in (("N2", "N2"), ("O2", "O2")):
        fa, fb = (ia, ib) if g == "N2" else (oa, ob)
        for q in (.5, 1.0, 1.2):
            u, v = pressure_at(fa, q), pressure_at(fb, q)
            lines.append(f"heat {lab} q {q}: p {u:.3f} {v:.3f} Q {isosteric(u, 296, v, 318):.0f}")
    fb = [fit_pure(pure_points("bentonite", g, 303), 1)[0] for g in ("N2", "O2")]
    b1_, b2_ = routes(*fb, 6, 3)
    lines.append(f"ex3 beads: N2 {fb[0][0][0]:.4f} {fb[0][0][1]:.4f}; O2 {fb[1][0][0]:.4f} {fb[1][0][1]:.5f};"
                 f" 6 + 3 bar: {b1_:.4f} {b2_:.4f} work {RT * (b2_ - b1_):.0f} J/kg")
    mix = -sum(v * math.log(v) for v in (yn / (yn + yo), yo / (yn + yo)))
    lines += [f"x1: {RT * math.log(6.25):.0f} J/mol; x2: mixing N2/O2 of air {R * mix:.3f} J/(mol K), {RT * mix:.0f} J/mol",
              f"x3: Phi at bp=1 {n1[0][0] * math.log(2):.4f} at {1 / n1[0][1]:.3f} bar; O2 needs {reference_pressure(o1, n1[0][0] * math.log(2)):.2f} bar",
              f"x7: Q {isosteric(1.0, 293, 1.75, 313):.0f}, 2 % error {R * .02 / (1 / 293 - 1 / 313):.0f} J/mol",
              f"x: loss with dqN 1.2, dqO 0.06: {100 * .06 / (1.2 * yo / yn):.1f} %"]
    u = two_site(sn, so, 2.0, 0.5)
    lines.append(f"x10: shared sites at 2.0 + 0.5 bar: {u[0]:.4f} {u[1]:.4f} alpha {alpha(*u, .8):.3f}")
    save("m_examples", lines)

    # plots
    def table(name, header, body):
        with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(header)
            w.writerows([[f"{v:.5g}" for v in row] for row in body])
    grid = [0.01 * 1.09**k for k in range(94)]
    table("ch10-potential.csv", ("p", "n", "o"), [(p, potential(n1, p), potential(o1, p)) for p in [0] + grid])
    table("ch10-area.csv", ("p", "n"), [(p, loading(n1, p)) for p in grid])
    table("ch10-pure-n2.csv", ("p", "q"), n_pts)
    table("ch10-pure-o2.csv", ("p", "q"), o_pts)
    table("ch10-pure-fit.csv", ("p", "n", "o", "ns", "os"), [
        (p, loading(n1, p), loading(o1, p), loading(sn, p), loading(so, p)) for p in [i * .25 for i in range(101)]])
    table("ch10-mix.csv", ("y", "ext", "iast", "sites"), [
        (v, alpha(*extended(n1, o1, 4 * v, 4 - 4 * v), v), alpha(*iast(n2, o1, 4 * v, 4 - 4 * v)[:2], v),
         alpha(*two_site(sn, so, 4 * v, 4 - 4 * v), v)) for v in [.05 + .01 * k for k in range(90)]])
    table("ch10-mix-measured.csv", ("y", "a"), [(m[1], alpha(m[2], m[3], m[1])) for m in mixture_points("li100")])
    table("ch10-heat.csv", ("q", "sites", "sep"), [
        (q, two_site_heat(sa, Q1, Q2, pressure_at(sa, q)) / 1000,
         isosteric(pressure_at(ia, q), 296, pressure_at(ib, q), 318) / 1000) for q in [.05 + .05 * k for k in range(40)]])
    table("ch10-isosteres.csv", ("p", "a", "b"), [(p, loading(sa, p), loading(sb, p)) for p in [i * .1 for i in range(101)]])
    for t in (296, 318):
        table(f"ch10-5a-{t}.csv", ("p", "q"), [r for r in A["N2", t] if r[0] < 10.3])

    def rec(value, unit, note):
        return {"value": round(value, 5), "unit": unit, "tag": "computed", "retrieved": TODAY,
                "note": note, "source": "companion/ch10/mixture_thermo.py"}
    base = "laboratory sample of fully lithium-exchanged LSX, 303 K, fitted to the pure isotherms in NIST ISODB (Zanota et al. 2011)"
    publish("ch10", {
        "shared_sites_m1": rec(sn[0][0], "mmol/g", "number of strong sites; " + base),
        "shared_sites_m2": rec(sn[1][0], "mmol/g", "number of ordinary sites; " + base),
        "shared_sites_n2_b1": rec(sn[0][1], "1/bar", "N2 on strong sites; " + base),
        "shared_sites_n2_b2": rec(sn[1][1], "1/bar", "N2 on ordinary sites; " + base),
        "shared_sites_o2_b": rec(so[0][1], "1/bar", "O2 on both kinds of sites; " + base),
        "selectivity_measured_near_air_4bar": rec(alpha(qn, qo, y), "", "81.8 % N2, 4 bar, 303 K, measured mixture; same sample"),
        "selectivity_shared_sites_near_air_4bar": rec(alpha(*ts, y), "", "same state, predicted from pure isotherms"),
        "oxygen_lost_from_surface_isothermal": rec(cyc["li100 shared sites"][6], "%", "of the O2 fed; cycle of ch09 (A-001, A-004) at 303 K, one temperature"),
    })


if __name__ == "__main__":
    main()
