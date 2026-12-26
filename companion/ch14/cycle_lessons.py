"""Chapter 14, all lessons: numbers, tables and plot data of the four-step cycle.

    python companion/ch14/cycle_lessons.py        (a few minutes)

Amounts are per kg of adsorbent in ONE bed and per cycle; pressures are absolute, bar.
"""
from __future__ import annotations

import csv
import io
import math
import os
import sys
import textwrap

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402

import stage_model as sm  # noqa: E402

PH, PL = constant("ch14_high_pressure"), constant("ch14_low_pressure")
TARGET = 0.93
WANT = TARGET / sm.O2_IN_LIGHT            # light gas in a product with 93 % oxygen
AIR_L = 1 - sm.AIR_N                      # light gas (O2 + Ar) in air
TODAY = "2026-12-25"


# ---- lesson b: one stage loses pressure ------------------------------------
# [start: blowdown]
def blowdown(iso, y, P0, P1, parts=4000):
    """Composition of one closed stage while gas leaves and P falls from P0 to P1.
    Returns y, moles of gas and of nitrogen that left, by Heun steps in ln P."""
    left = left_n = 0.0
    r = (P1 / P0) ** (1 / parts)
    P = P0

    def slope(y, P):
        hy, hP, gy, gP = iso.slopes(y, P)
        return -(gP - y * hP) / (gy - y * hy)
    for _ in range(parts):
        dP = P * (r - 1)
        k1 = slope(y, P)
        k2 = slope(y + k1 * dP, P + dP)
        new = y + (k1 + k2) / 2 * dP
        out = iso.hold(y, P)[0] - iso.hold(new, P + dP)[0]
        left, left_n = left + out, left_n + out * (y + new) / 2
        y, P = new, P + dP
    return y, left, left_n
# [end: blowdown]


def blowdown_linear(beta, y0, ratio):
    """Exact result for straight isotherms: y/(1-y)^beta grows as ratio^(1-beta)."""
    goal = math.log(y0) - beta * math.log(1 - y0) + (1 - beta) * math.log(ratio)
    lo, hi = y0, 1 - 1e-15
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if math.log(mid) - beta * math.log(1 - mid) < goal else (lo, mid)
    return lo


# ---- lessons c and d: the ideal cycle ---------------------------------------
def chord(iso, P):
    """Straight lines through the holdings in air at pressure P: a_N, a_L (mol/kg/bar)."""
    tot, n = iso.hold(sm.AIR_N, P)
    return n / (P * sm.AIR_N), (tot - n) / (P * AIR_L)


def trace_purge(iso, P):
    """Purge that carries the last nitrogen out of one kilogram, mol/kg: slope of the held nitrogen at y = 0."""
    return float(iso.slopes(0.0, P)[2])


def ideal(a_n, a_l, high, low):
    """Straight isotherms, sharp front, complete purge, filling with product."""
    beta, r = a_l / a_n, high / low
    feed, purge = a_n * high, a_n * low
    effluent = feed * (1 - (1 - beta) * sm.AIR_N)
    fill = a_l * (high - low)
    net = effluent - purge - fill
    return dict(beta=beta, feed=feed, purge=purge, effluent=effluent, fill=fill, net=net,
                recovery=net / (feed * AIR_L), formula=(1 - beta) * (1 - 1 / (r * AIR_L)))


# ---- lesson f: cycles to the steady state -----------------------------------
def decay(log, key="y"):
    """Factor by which the distance to the final state shrinks in one cycle."""
    last = log[-1][key]
    d = [np.abs(x[key] - last).max() for x in log]
    k = max(i for i, v in enumerate(d) if v > 1e-6)
    j = max(1, k - 8)
    return (d[k] / d[j]) ** (1 / (k - j))


# ---- lesson h: time ---------------------------------------------------------
def used(x):
    """Share of the equilibrium swing that a pellet uses in the cyclic steady state (chapter 11);
    x = k t, two equal steps, linear driving force."""
    return math.tanh(x / 2)


def root(f, lo, hi):
    """Zero of a function that rises from below zero to above zero."""
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return lo


def best_time(loss, fixed=0.0):
    """x = k t that gives the most product per second when a share `loss` of the equilibrium
    effluent goes back into the beds: sinh x - loss (1 + cosh x) = x + fixed.
    fixed = k times the pressurisation time."""
    return root(lambda x: math.sinh(x) - loss * (1 + math.cosh(x)) - x - fixed, 0.0, 50.0)


def used_exact(t, D_over_R2, terms=20000):
    """The same share for diffusion in a sphere, series of chapter 11 (needed for very short steps)."""
    n = np.arange(1, terms + 1)
    return float(np.sum(6 / (math.pi * n) ** 2 * np.tanh((n * math.pi) ** 2 * D_over_R2 * t / 2)))


def work(ratio, T=sm.T0, k=1.4):
    """Isentropic work, kJ per mol of air compressed from 1 bar."""
    return k / (k - 1) * sm.R * T * (ratio ** ((k - 1) / k) - 1) / 1000


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def table(name, header, rows):
    path = os.path.join(ROOT, "diagrams", "data", name)
    new = io.StringIO()
    w = csv.writer(new, lineterminator="\n")
    w.writerow(header)
    w.writerows([[f"{v:.5g}" for v in row] for row in rows])
    if os.path.exists(path) and open(path, encoding="utf-8").read() == new.getvalue():
        return                                     # unchanged: the figure stays up to date
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(new.getvalue())


def main():
    iso = sm.lilsx()
    q = lambda y, P: (iso.hold(y, P)[1] - iso.void * P * y, iso.hold(y, P)[0] - iso.hold(y, P)[1] - iso.void * P * (1 - y))  # noqa: E731,E501

    # b
    y1, out, out_n = blowdown(iso, sm.AIR_N, PH, PL)
    y1o, _, _ = blowdown(iso, 1 - WANT, PH, PL)
    qa, qb = q(sm.AIR_N, PH), q(y1, PL)
    a_n, a_l = chord(iso, PH)
    lin = sm.Linear(a_n, a_l)
    yl = blowdown_linear(a_l / a_n, sm.AIR_N, PH / PL)
    save("b_blowdown", [
        f"b(N2) {iso.b_n:.4f}, b(O2) {iso.b_o:.5f} 1/bar; void gas {iso.void:.5f} mol/(kg bar)",
        f"nitrogen in air without water {sm.AIR_N:.4f}, light gas {AIR_L:.4f}; O2 in light {sm.O2_IN_LIGHT:.4f}",
        f"product 93 % O2: light gas {WANT:.4f}, nitrogen {1 - WANT:.4f}",
        f"stage in air at {PH:g} bar -> {PL:g} bar: y {sm.AIR_N:.4f} -> {y1:.4f}",
        f"  held: total {iso.hold(sm.AIR_N, PH)[0]:.4f} -> {iso.hold(y1, PL)[0]:.4f};"
        f" N2 {iso.hold(sm.AIR_N, PH)[1]:.4f} -> {iso.hold(y1, PL)[1]:.4f}",
        f"  surface: N2 {qa[0]:.4f} -> {qb[0]:.4f}, light {qa[1]:.4f} -> {qb[1]:.4f}",
        f"  void gas {iso.void * PH:.4f} -> {iso.void * PL:.4f}",
        f"  left the bed: {out:.4f} mol/kg with {out_n / out:.4f} nitrogen",
        f"  share of N2 that leaves: {out_n / iso.hold(sm.AIR_N, PH)[1]:.3f}",
        f"  first gas to leave has {sm.AIR_N:.3f}, last {y1:.3f} nitrogen",
        f"stage in 93 % product ({1 - WANT:.4f} N2): y -> {y1o:.4f}",
        f"chords at {PH:g} bar: a_N {a_n:.4f}, a_L {a_l:.4f}, beta {a_l / a_n:.4f};"
        f" exact y {yl:.4f}; stepped {blowdown(lin, sm.AIR_N, PH, PL)[0]:.4f}"])
    ys = [(P, blowdown(iso, sm.AIR_N, PH, P, 400)[0] if P < PH else sm.AIR_N,
           blowdown_linear(a_l / a_n, sm.AIR_N, PH / P)) for P in np.linspace(PH, PL, 51)]
    table("ch14-blowdown.csv", ("P", "y", "ylin"), ys)

    # c, d
    d = ideal(a_n, a_l, PH, PL)
    rows = [(r, max(ideal(a_n, a_l, r, 1)["formula"], 0), max(ideal(a_n, a_n * 0.05, r, 1)["formula"], 0))
            for r in np.linspace(1 / AIR_L, 20, 60)]
    table("ch14-ideal.csv", ("r", "ours", "low"), rows)
    save("d_ideal", [*(f"{k:9s} {v:.4f}" for k, v in d.items()),
                     f"purge / feed {d['purge'] / d['feed']:.4f}; lowest pressure ratio {1 / AIR_L:.3f}",
                     f"returned / effluent {(d['purge'] + d['fill']) / d['effluent']:.4f}",
                     f"feed of dry air volume per kg at PH: {d['feed'] * sm.R * sm.T0 / PH / 1e5 * 1e3:.3f} L;"
                     f" purge at PL {d['purge'] * sm.R * sm.T0 / PL / 1e5 * 1e3:.3f} L",
                     *(f"ratio {r}: recovery {ideal(a_n, a_l, r, 1)['formula']:.4f}" for r in (3, 4, 5, 6, 8, 10, 20)),
                     f"limit of high ratio {1 - a_l / a_n:.4f}",
                     f"curved isotherm: purge that carries out the last nitrogen {trace_purge(iso, PL):.4f} mol/kg"])

    # g, h: purge grid at 6 bar, and other pressures; the feed is adjusted to 93 %
    grid = np.array([.02, .03, .04, .05, .06, .08, .1, .12, .14, .16, .18, .2, .25, .3])
    more = {3: (.13, .16, .19, .22), 4: (.11, .14, .17, .20), 8: (.12, .15, .18, .21)}
    pur = np.concatenate([grid, *more.values()])
    high = np.concatenate([np.full(len(grid), PH), *(np.full(len(v), float(k)) for k, v in more.items())])
    first = np.interp(pur, [.02, .05, .1, .2, .3], [.052, .22, .42, .63, .74]) * (high / PH) ** 0.3
    r = sm.run(iso, first, pur, high, PL, target=TARGET, cycles=400, tol=1e-5)
    r["vol"] = r["purge"] / PL / (r["air"] / high[:, None])
    r["ret"] = r["purge"] / r["effluent"]
    r["close"] = r["air"] + r["purge"] - r["effluent"] - r["waste"]
    n6 = len(grid)
    keys = ("purge", "feed", "air", "effluent", "net", "o2", "recovery", "ret", "vol", "purity", "close")
    lines = [f"steady after {r['cycles']} cycles, largest change {r['change']:.1e}",
             " P_H " + " ".join(f"{k[:6]:>6s}" for k in keys)]
    lines += [f"{high[i]:4.0f} " + " ".join(f"{r[k][i, 0]:6.3f}" for k in keys) for i in range(len(pur))]

    def peak(x, v):
        """Largest value of a parabola through the best point and its neighbours."""
        i = min(max(int(np.argmax(v)), 1), len(v) - 2)
        c = np.polyfit(x[i - 1:i + 2], v[i - 1:i + 2], 2)
        p = -c[1] / 2 / c[0]
        return p, np.polyval(c, p)
    lines.append(" P_H  best purge   net    recovery there   air/product   work kJ/mol product")
    byP, at = [], 0
    for k, m in [(PH, n6), *((k, len(v)) for k, v in more.items())]:
        s = slice(at, at + m)
        at += m
        p, v = peak(pur[s], r["net"][s, 0])
        rec = np.interp(p, pur[s], r["recovery"][s, 0])
        ratio = np.interp(p, pur[s], (r["air"] / r["net"])[s, 0])
        byP.append((k, p, v, rec, ratio, ratio * work(k / PL), work(k / PL)))
        lines.append("%4.0f  %9.3f %8.4f %9.3f %14.2f %14.1f" % byP[-1][:6])
    save("g_purge", lines)
    table("ch14-purge.csv", ("purge", "net", "recovery", "ret"),
          [(r["purge"][i, 0], r["net"][i, 0], 100 * r["recovery"][i, 0], r["ret"][i, 0])
           for i in range(n6) if r["net"][i, 0] > 0])
    table("ch14-pressure.csv", ("P", "net", "recovery", "work"),
          [(b[0], b[2], 100 * b[3], b[5]) for b in sorted(byP)])
    g_best = constant("ch14_purge")
    ib = int(np.argmin(np.abs(grid - g_best)))
    f_best = float(r["feed"][ib, 0])

    # the chosen cycle: balance and profiles
    keep = []
    c = sm.run(iso, f_best, g_best, PH, PL, target=TARGET, cycles=300, tol=1e-6)
    f_best = float(c["feed"][0, 0])
    _, last = sm.cycle(iso, c["y"], c["y_eff"], c["feed"], np.array([[g_best]]),
                       np.array([[PH]]), np.array([[PL]]), keep=keep)
    v = {k: float(x[0, 0]) for k, x in c.items() if isinstance(x, np.ndarray) and x.shape == (1, 1)}
    N = c["y"].shape[1]
    load = [[(q(k[0, i], P)[0]) for i in range(N)] for k, P in zip(keep, (PH, PH, PL, PL))]
    table("ch14-profiles.csv", ("z", "press", "ads", "blow", "purge", "ypress", "yads", "yblow", "ypurge"),
          [((i + .5) / N, *(a[i] for a in load), *(k[0, i] for k in keep)) for i in range(N)])
    means = [sum(a) / N for a in load]
    eq_top = float(q(sm.AIR_N, PH)[0])
    # pressure after joining the two beds, each keeping its composition
    top, bottom = keep[1][0], keep[3][0]
    total = iso.hold(top, PH)[0].mean() + iso.hold(bottom, PL)[0].mean()
    lo, hi = PL, PH
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if (iso.hold(top, mid)[0].mean() + iso.hold(bottom, mid)[0].mean()) < total else (lo, mid)
    p_eq = lo
    moved = iso.hold(top, PH)[0].mean() - iso.hold(top, p_eq)[0].mean()
    dump = iso.hold(top, PH)[0].mean() - iso.hold(top, PL)[0].mean()
    fill = iso.hold(bottom, PH)[0].mean() - iso.hold(bottom, PL)[0].mean()
    save("e_cycle", [
        *(f"{k:13s} {x:.4f}" for k, x in v.items()),
        f"closure {v['air'] + v['purge'] - v['effluent'] - v['waste']:.1e} mol/kg",
        "mean N2 loading after pressurise, adsorb, blow down, purge: " + " ".join(f"{x:.3f}" for x in means),
        f"working in the cycle {means[1] - means[3]:.4f}; equilibrium with air at PH {eq_top:.4f}",
        f"N2 fraction at the product end after the four steps: " + " ".join(f"{k[0, -1]:.4f}" for k in keep),
        f"N2 fraction at the feed end: " + " ".join(f"{k[0, 0]:.4f}" for k in keep),
        f"adsorbent for 1 mol/s of product, cycle of 80 s: {80 / 2 / v['net']:.0f} kg in each bed",
        f"purge volume at PL / air volume at PH {v['purge'] * PH / PL / v['air']:.3f}",
        f"joined beds meet at {p_eq:.3f} bar (mean {(PH + PL) / 2}); moved {moved:.4f}, whole blowdown {dump:.4f},",
        f"  share kept {moved / dump:.3f}; fill {fill:.4f}, share of the fill {moved / fill:.3f}"])

    # e: one stage by hand: the last stage (product end) when the purge starts
    y_s, dn = float(keep[2][0, -1]), 0.1
    hy, _, gy, _ = (float(x) for x in iso.slopes(y_s, PL))
    s_y = gy - y_s * hy
    dy = (v["y_eff"] - y_s) * dn / s_y
    move = sm.rates(iso, np.array([[y_s]]), PL, np.array([[v["y_eff"]]]), np.array([[dn]]), 0.0)
    save("e_one_stage", [
        f"stage at the product end after blowdown: y {y_s:.4f}, purge gas {v['y_eff']:.4f}, P {PL:g} bar",
        f"s = {1 + iso.b_n * PL * y_s + iso.b_o * PL * (1 - y_s):.4f}; dNt/dy {hy:.4f}, dNn/dy {gy:.4f}, S_y {s_y:.4f} mol/kg",
        f"{dn} mol per kg of the stage enters: dy {dy:.5f}, leaves {dn - hy * dy:.5f} mol/kg",
        f"program: dy {float(move[0][0, 0]):.5f}, leaves {float(move[2][0, 0]):.5f}"])

    # h: two changes with everything else kept, for the table of aims
    lines = ["feed at PH, purge: purity, recovery, net product, all air, air/product"]
    for ff, gg in ((f_best, g_best), (0.62, g_best), (f_best, 0.20)):
        w1 = sm.run(iso, ff, gg, PH, PL, cycles=400, tol=1e-7)
        o = [float(w1[k][0, 0]) for k in ("purity", "recovery", "net", "air")]
        lines.append(f"  {ff:.4f} {gg:.2f}: {o[0]:.4f} {o[1]:.4f} {o[2]:.4f} {o[3]:.4f} {o[3] / o[2]:.2f}")
    save("h_changes", lines)

    # f: cycles to the steady state, two beds half a cycle apart
    hist = {}
    for name, g, start in (("light", g_best, "light"), ("air", g_best, "air"), ("closed", 0.0, "light")):
        hist[name] = sm.pair(iso, f_best, g, PH, PL, start=start, cycles=40)
    pu = {k: [float(x["purity"][0, 0]) for x in h] for k, h in hist.items()}
    table("ch14-css.csv", ("n", *pu), [(i + 1, *(100 * p[i] for p in pu.values())) for i in range(40)])
    lam = {k: decay(h) for k, h in hist.items() if k != "closed"}
    dist = [abs(p - pu["light"][-1]) for p in pu["air"]]
    other = {f"purge from the {'same' if same else 'previous'} cycle of one bed": decay(
        sm.run(iso, f_best, g_best, PH, PL, cycles=60, history=True, same=same)[1]) for same in (False, True)}
    save("f_steady", [
        "two beds half a cycle apart; purity of the first bed",
        "cycle  " + " ".join(f"{k:>8s}" for k in pu),
        *(f"{i + 1:5d}  " + " ".join(f"{pu[k][i]:8.4f}" for k in pu) for i in (*range(10), 14, 19, 29, 39)),
        *(f"factor per cycle, start {k}: {x:.4f}; cycles for a factor of 1000: {math.log(1e-3) / math.log(x):.1f}"
          for k, x in lam.items()),
        *(f"factor per cycle, {k}: {x:.4f}" for k, x in other.items()),
        f"start with air: purity within 0.001 after {next(i + 1 for i, x in enumerate(dist) if x < 1e-3)} cycles"])

    # a, g: purge valve closed, and a fixed net product
    fs = np.array([.002, .03, .1, .2, .3, .4, f_best])
    z = sm.run(iso, fs, 0.0, PH, PL, cycles=200, tol=1e-5)
    end = z["y"][-1]                     # without a purge the bed keeps this gas
    gs = np.array([0, .01, .02, .03, .04, .06, .08, .1, .13, .16, .2, .25, .3, .35])
    w = sm.run(iso, .1 + .9 * gs, gs, PH, PL, net=0.15, cycles=150, tol=1e-5)
    table("ch14-fixed.csv", ("purge", "purity"), [(g, 100 * p) for g, p in zip(gs, w["purity"][:, 0])])
    save("g_closed", [
        f"nitrogen after blowdown, valve closed, feed at PH {f_best:.3f}: product end {end[-1]:.4f}, feed end {end[0]:.4f}",
        f"purge closed ({z['cycles']} cycles): feed at PH, net product, purity",
        *(f"  {f:.3f}  {n:.4f}  {p:.4f}" for f, n, p in zip(fs, z["net"][:, 0], z["purity"][:, 0])),
        f"net product fixed at 0.15 mol/kg ({w['cycles']} cycles): purge, purity, feed at PH",
        *(f"  {g:.3f}  {p:.4f}  {f:.4f}" for g, p, f in zip(gs, w["purity"][:, 0], w["feed"][:, 0]))])

    # e: number of stages; straight isotherms with a partial purge
    lines = []
    for N, gg in ((15, (.12, .16, .2, .24)), (45, (.12, .15, .18)), (60, (.10, .13, .16))):
        s = sm.run(iso, .45, np.array(gg), PH, PL, N=N, target=TARGET, cycles=400, tol=1e-5)
        p, x = peak(np.array(gg), s["net"][:, 0])
        lines.append(f"{N} stages: best purge {p:.3f}, net {x:.4f}, recovery {np.interp(p, gg, s['recovery'][:, 0]):.3f},"
                     f" g {p / (p + x):.3f},"
                     f" change {s['change']:.0e}")
    gl = np.array([.09, .12, .15, .2, .3, a_n * PL])
    s = sm.run(lin, .5, gl, PH, PL, target=TARGET, cycles=400, tol=1e-5)
    lines += [f"straight isotherms, purge {g:.3f}: net {n:.4f}, recovery {x:.4f}"
              for g, n, x in zip(gl, s["net"][:, 0], s["recovery"][:, 0])]
    gp = np.array([.09, .11, .13, .15])            # is the curvature the cause of the limit in pressure?
    for high_p in (6.0, 8.0):
        s = sm.run(lin, .5 * high_p / 6, gp, high_p, PL, target=TARGET, cycles=400, tol=1e-5)
        at_p, x = peak(gp, s["net"][:, 0])
        lines.append(f"straight isotherms, {high_p:g} bar: best purge {at_p:.3f}, net {x:.4f},"
                     f" recovery {np.interp(at_p, gp, s['recovery'][:, 0]):.4f}")
    fine = sm.run(iso, f_best, g_best, PH, PL, target=TARGET, cycles=200, tol=1e-5, fine=2.0)
    lines.append(f"steps halved: net {float(fine['net'][0, 0]):.5f} against {v['net']:.5f}")
    save("e_stages", lines)

    # h: time
    loss = v["ret"] if "ret" in v else v["purge"] / v["effluent"]
    x = best_time(loss)
    net = lambda t: (v["effluent"] * used(t) - v["purge"]) / v["net"]                # noqa: E731
    big = net(x) / x
    zero = 2 * math.atanh(loss)
    table("ch14-time.csv", ("x", "rate", "amount"), [
        (i * .05, 100 * net(i * .05) / (i * .05) / big, 100 * net(i * .05)) for i in range(1, 161) if net(i * .05) > 0])
    k2, k05 = (read("ch11", f"ldf_n2_pellet_{d}") for d in ("2mm", "0p5mm"))
    D = read("ch11", "effective_pore_diffusivity_feed") / read("ch11", "pellet_storage_ratio") / 1e-3**2
    t_p, t_a = 8.0, 32.0
    xp = best_time(loss, k2 * t_p)
    t_short = xp / k2
    n_short = v["net"] * net(xp)
    save("h_time", [
        f"share returned {loss:.4f}; no net product below k t = {zero:.3f}",
        f"best k t = {x:.3f}: capture {used(x):.3f}; net product {net(x):.3f} of equilibrium",
        *(f"k t = {t:g}: rate {net(t) / t / big:.3f} of the best, amount {net(t):.3f}" for t in (1.5, 2, 3, 4, 6, 8)),
        *(f"k = {k:.3f} 1/s: best {x / k:.2f} s, no product below {zero / k:.3f} s, 0.3 s is x = {.3 * k:.2f}"
          for k in (k2, k05)),
        f"2 mm, 0.3 s: share used, exact sphere {used_exact(.3, D):.3f}, linear {used(.3 * k2):.3f};"
        f" exact share {loss:.2f} needs {root(lambda t: used_exact(t, D, 4000) - loss, .01, 5):.2f} s",
        f"example cycle: x = {t_a * k2:.1f}",
        f"with {t_p:g} s to pressurise: x_p {k2 * t_p:.2f}, best x {xp:.3f}, time {t_short:.2f} s,"
        f" cycle {2 * (t_p + t_short):.1f} s, used {used(xp):.4f}, net {n_short:.4f},"
        f" mass for 1 mol/s {(t_p + t_short) / n_short:.0f} kg against {(t_p + t_a) / v['net']:.0f}"])

    # worked examples and exercises
    e1 = ideal(.5, .05, 10, 1)
    p_kab = 1.01325 * (1 - 2.25577e-5 * 1790) ** 5.25588
    p_sea = 1.01325
    e2 = {n: ideal(a_n, a_l, h, l) for n, h, l in (("sea", 6, p_sea), ("kabul abs", 6, p_kab),
                                                   ("kabul gauge", 6 - p_sea + p_kab, p_kab))}
    save("m_examples", [
        "1: " + " ".join(f"{k} {x_:.4f}" for k, x_ in e1.items()),
        f"2: Kabul {p_kab:.4f} bar",
        *(f"   {n}: purge {e['purge']:.4f}, net {e['net']:.4f}, recovery {e['recovery']:.4f}" for n, e in e2.items()),
        f"3: lambda .92: cycles to 1/1000 = {math.log(1e-3) / math.log(.92):.1f}, at 80 s {math.log(1e-3) / math.log(.92) * 80 / 60:.0f} min",
        f"ex: beta .1, y = .9 reached at ratio {((.9 / .1 ** .1) / (sm.AIR_N / AIR_L ** .1)) ** (1 / .9):.3f}",
        f"ex: loss .3: best k t {best_time(.3):.3f}; loss .6: {best_time(.6):.3f}",
        f"Skarstrom 1960: returned {.195 / (.195 + .11):.3f}; two equalisations: "
        + " ".join(f"{PL + (3 - j) / 3 * (PH - PL):.2f}" for j in (1, 2))])

    def rec(value, unit, note):
        return {"value": round(value, 4), "unit": unit, "tag": "computed", "retrieved": TODAY,
                "note": note, "source": "companion/ch14/cycle_lessons.py"}
    tail = "; 6 to 1 bar, 23 C, 30 stages, equilibrium, 93 % O2"
    publish("ch14", {
        "purge_returned_share": rec(loss, "", "purge / gas leaving the product end" + tail),
        "net_product": rec(v["net"], "mol/kg", "net product per kg in one bed and per cycle" + tail),
        "recovery": rec(v["recovery"], "", "oxygen recovery, no equalisation" + tail),
        "purge_volume_ratio": rec(v["purge"] * PH / PL / v["air"], "", "purge volume at P_L / air volume at P_H" + tail),
        "ideal_recovery_complete_purge": rec(d["formula"], "", "straight isotherms, complete purge, product filling, 6 to 1 bar"),
        "lowest_ratio_complete_purge": rec(1 / AIR_L, "", "pressure ratio below which a complete purge leaves no product")})


if __name__ == "__main__":
    main()
