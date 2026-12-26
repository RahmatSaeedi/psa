"""Chapter 41: every number of operation and maintenance.

    python companion/ch41/upkeep.py

Times are in months unless a name says otherwise. All inputs of the running example are
teaching assumptions of this chapter (see ledger), not values of the hospital project.
The values of the project (output p_project) are read by name from companion/design.
"""
from __future__ import annotations

import csv
import math
import os
import random
import sys
import textwrap
from statistics import NormalDist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import publish, read, write_output  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(HERE))
PLOT = os.path.join(ROOT, "diagrams", "data")
PHI = NormalDist().cdf
MONTH_DAYS = 365.25 / 12

# ---- the running example of the chapter (assumed for teaching) ----
CYCLES, CYCLE_S = 1.0e6, 60.0              # mean life in cycles, one stroke per 60 s
MEAN = CYCLES * CYCLE_S / 86400 / MONTH_DAYS
BETA, KAPPA, VALVES = 3.0, 8.0, 4          # shape, cost of failure / planned, main valves
PURITY, SD, LIMIT, DRIFT = 94.0, 0.2, 92.0, 0.02   # %, %, %, % per day
FAILED = [9, 16, 20, 24, 29]
RUNNING = [6, 10, 12, 15, 20, 24, 26]


# ---- a: rounds ----
def seen(window, every, p):
    """Chance that a fault visible for `window` is found by rounds `every` apart."""
    n = int(window / every + 1e-9)
    part = window / every - n
    return 1 - (1 - p) ** n * (1 - part * p)


def rounds_needed(goal, p):
    """Whole rounds that must fit in the window for a chance of at least `goal`."""
    return math.log(1 - goal) / math.log(1 - p)


# ---- b: baseline ----
def at_reference(dp, flow_ratio, n=2.0, density_ratio=1.0):
    """Pressure drop moved to reference flow; ratios are actual / reference."""
    return dp * density_ratio / flow_ratio ** n


def power_per_bar(p, p1=1.01325, gamma=1.4):
    """Relative rise of isentropic compression power per bar of discharge pressure."""
    k, r = (gamma - 1) / gamma, p / p1
    return k * r ** k / (r ** k - 1) / p


def filter_interval(price, per_bar_month, rise):
    return math.sqrt(2 * price / (per_bar_month * rise))


# ---- c, d: trends ----
def run_length_shewhart(shift, z=3.0):
    """Mean days to a point below mean - z s, after a fall of `shift` s."""
    return 1 / PHI(shift - z)


# [start: cusum]
def cusum(values, mean, delta):
    """One-sided CUSUM for a FALL of the mean; delta is the fall to be found."""
    c, out = 0.0, []
    for y in values:
        c = max(0.0, c + (mean - y) - delta / 2)
        out.append(c)
    return out
# [end: cusum]


def run_length_cusum(shift, h=4.0, k=0.5, m=150):
    """Mean run length (Brook and Evans): Markov chain on m cells, lengths in s."""
    w = 2 * h / (2 * m - 1)
    # state i covers i*w - w/2 .. i*w + w/2; x = fall in s, mean `shift`
    P = [[0.0] * m for _ in range(m)]
    for i in range(m):
        edge = [PHI(j * w + w / 2 + k - i * w - shift) for j in range(m)]
        P[i][0] = edge[0]
        for j in range(1, m):
            P[i][j] = edge[j] - edge[j - 1]
    # solve (I - P) L = 1 by Gaussian elimination
    A = [[(1.0 if i == j else 0.0) - P[i][j] for j in range(m)] + [1.0] for i in range(m)]
    for i in range(m):
        piv = A[i][i]
        for r in range(i + 1, m):
            f = A[r][i] / piv
            if f:
                ri, rr = A[i], A[r]
                for c in range(i, m + 1):
                    rr[c] -= f * ri[c]
    L = [0.0] * m
    for i in reversed(range(m)):
        L[i] = (A[i][m] - sum(A[i][j] * L[j] for j in range(i + 1, m))) / A[i][i]
    return L[0]


def days_to_signal(rule, slope, runs=4000, seed=41):
    """Mean day of the first signal under a steady drift (slope in s per day)."""
    rng, total = random.Random(seed), 0
    for _ in range(runs):
        c, d = 0.0, 0
        while True:
            d += 1
            x = slope * d + rng.gauss(0, 1)          # fall below the mean, in s
            c = max(0.0, c + x - 0.5)
            if (rule == "cusum" and c > 4) or (rule == "point" and x > 3):
                break
        total += d
    return total / runs


def days_to_false_alarm(rule, rho, runs=3000, seed=11):
    """Mean days to a false alarm of a healthy plant whose neighbouring days have
    correlation `rho`; the scatter of one day stays s, whatever rho is."""
    rng, total, fresh = random.Random(seed), 0, math.sqrt(1 - rho * rho)
    for _ in range(runs):
        c, d, x = 0.0, 0, rng.gauss(0, 1)            # x = fall below the mean, in s
        while True:
            d += 1
            c = max(0.0, c + x - 0.5)
            if (rule == "cusum" and c > 4) or (rule == "point" and x > 3):
                break
            x = rho * x + fresh * rng.gauss(0, 1)
        total += d
    return total / runs


def spread_of_run_length(days=40, runs=20000, seed=12):
    """True mean days to a false alarm when mean and s come from `days` healthy days:
    5 %, 50 % and 95 % points over many such plants."""
    rng, out = random.Random(seed), []
    for _ in range(runs):
        x = [rng.gauss(0, 1) for _ in range(days)]
        m = sum(x) / days
        s = math.sqrt(sum((v - m) ** 2 for v in x) / (days - 1))
        out.append(1 / PHI(m - 3 * s))
    out.sort()
    return [out[int(q * runs)] for q in (.05, .5, .95)]


def purity_series(days=100, start=40, seed=7):
    rng = random.Random(seed)
    return [PURITY - DRIFT * max(0, d - start) + rng.gauss(0, SD) for d in range(1, days + 1)]


# ---- e: life ----
def scale(mean, beta):
    return mean / math.gamma(1 + 1 / beta)


def failed(t, t0, beta):
    """F(t): fraction failed by age t."""
    return -math.expm1(-(t / t0) ** beta)


def hazard(t, t0, beta):
    return beta / t0 * (t / t0) ** (beta - 1)


def lived(t, t0, beta, n=2000):
    """Mean time in service up to age t: integral of 1 - F (Simpson)."""
    h = t / n
    y = [1 - failed(i * h, t0, beta) for i in range(n + 1)]
    return h / 3 * (y[0] + y[-1] + 4 * sum(y[1:-1:2]) + 2 * sum(y[2:-1:2]))


# ---- f: record ----
def fit(bad, good):
    """Maximum-likelihood shape and scale; `good` have not failed yet."""
    every = bad + good
    r, ml = len(bad), sum(map(math.log, bad)) / len(bad)

    def g(b):
        s = [t ** b for t in every]
        return 1 / b + ml - sum(a * math.log(t) for a, t in zip(s, every)) / sum(s)
    lo, hi = 0.05, 50.0
    for _ in range(100):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    return lo, scale_from_record(bad, good, lo)


def scale_from_record(bad, good, beta):
    return (sum(t ** beta for t in bad + good) / len(bad)) ** (1 / beta)


def loglik(bad, good, beta, t0=None):
    t0 = t0 or scale_from_record(bad, good, beta)
    return (sum(math.log(beta / t0) + (beta - 1) * math.log(t / t0) for t in bad)
            - sum((t / t0) ** beta for t in bad + good))


def shape_interval(bad, good, drop=3.841 / 2):
    best, _ = fit(bad, good)
    top = loglik(bad, good, best)
    ends = []
    for a, z in ((0.05, best), (50.0, best)):
        for _ in range(80):
            mid = (a + z) / 2
            a, z = (mid, z) if top - loglik(bad, good, mid) > drop else (a, mid)
        ends.append(a)
    return tuple(ends)


def scale_interval(bad, good, drop=3.841 / 2):
    """Same rule for t0: for each t0 the best shape is used."""
    b, s = fit(bad, good)
    top = loglik(bad, good, b, s)
    kept = [t / 10 for t in range(150, 600)
            if top - max(loglik(bad, good, x / 20, t / 10) for x in range(20, 200)) <= drop]
    return min(kept), max(kept)


# ---- g: replacement ----
# [start: replace]
def cost_rate(age, t0, beta, kappa):
    """Mean cost per month; the cost of one planned replacement is 1."""
    f = failed(age, t0, beta)
    return ((1 - f) + kappa * f) / lived(age, t0, beta)


def best_age(t0, beta, kappa):
    """Age at which hazard * lived - F reaches 1/(kappa - 1); None if never."""
    def left(t):
        return hazard(t, t0, beta) * lived(t, t0, beta) - failed(t, t0, beta)
    lo, hi, goal = 1e-6 * t0, 6 * t0, 1 / (kappa - 1)
    if beta <= 1 or left(hi) < goal:
        return None
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if left(mid) < goal else (lo, mid)
    return lo
# [end: replace]


def over_accepted_pairs(age, kappa, drop=3.841 / 2):
    """All pairs (shape, t0) that the record accepts: smallest and largest best age,
    and the largest extra cost of replacing at `age`."""
    b, s = fit(FAILED, RUNNING)
    top, ages, extra = loglik(FAILED, RUNNING, b, s), [], []
    for i in range(12, 80):
        for j in range(36, 90):
            x, t = i / 10, j / 2
            if top - loglik(FAILED, RUNNING, x, t) <= drop:
                lo, hi, goal = 1.0, 60.0, 1 / (kappa - 1)
                for _ in range(20):
                    mid = (lo + hi) / 2
                    left = hazard(mid, t, x) * lived(mid, t, x, 40) - failed(mid, t, x)
                    lo, hi = (mid, hi) if left < goal else (lo, mid)
                ages.append(lo)
                extra.append(cost_rate(age, t, x, kappa) / cost_rate(lo, t, x, kappa) - 1)
    return min(ages), max(ages), max(extra)


def renewals(t, t0, beta, n=1200):
    """Mean number of failures of one seal position in time t, failed seals renewed."""
    h = t / n
    f = [failed(i * h, t0, beta) for i in range(n + 1)]
    m = [0.0]
    for i in range(1, n + 1):                        # M = F + integral of M(t - x) dF(x)
        m.append(f[i] + sum(m[i - j] * (f[j] - f[j - 1]) for j in range(1, i + 1)))
    return m[-1]


def short_age(t0, beta, kappa):
    return t0 * ((beta - 1) * (kappa - 1)) ** (-1 / beta)


# ---- h: spares ----
def poisson(j, nu):
    return math.exp(-nu) * nu ** j / math.factorial(j)


def on_shelf(stock, nu):
    """Chance that a failed part finds a spare: fewer than `stock` failures in the lead time.
    One part is ordered on the day of every failure, also when the shelf is empty."""
    return sum(poisson(j, nu) for j in range(stock))


def on_shelf_plant_waits(stock, nu):
    """The same if the whole plant stands still, without new failures, until the part comes:
    never more than stock + 1 orders under way, the Poisson terms keep their ratios."""
    return 1 - poisson(stock, nu) / sum(poisson(j, nu) for j in range(stock + 1))


# ---- i: receiver ----
def normal_volume(v, p, t_c):
    return v * p / 1.01325 * 273.15 / (273.15 + t_c)


def flush_time(tau, start, final):
    return tau * math.log(start / final)


def gap_after_fill(gap, p, p_start=1.01325):
    """Distance from product purity after a receiver of air at `p_start` is filled to `p`."""
    return gap * p_start / p


def purity_at(t, tau, p, product=94.0, start=20.95, p_start=1.01325):
    """Receiver purity at time t: first the filling at constant flow, then the flushing."""
    share, t_fill = p_start / p, tau * (1 - p_start / p)
    if t <= t_fill:
        return product - (product - start) * share / (share + t / tau)
    return product - (product - start) * share * math.exp(-(t - t_fill) / tau)


def main() -> None:
    t0 = scale(MEAN, BETA)
    def out(program, name, lines):
        write_output(program, name, [s for line in lines for s in
                                     (textwrap.wrap(line, 78, subsequent_indent="    ") if len(line) > 78 else [line])])
    out(__file__, "a_rounds", [
        "window 48 h, chance per look 0.8",
        *[f"round every {d:3d} h: found with probability {seen(48, d, .8):.4f}" for d in (8, 24, 72, 168)],
        f"goal 0.95, chance per look 0.8: at least {rounds_needed(.95, .8):.2f} rounds in the window -> 2, every 24 h",
        "case with 5 h, p 0.7, window 12: " + f"{seen(12, 5, .7):.4f}"])
    fr = power_per_bar(8.0)
    iso = 1 / (8 * math.log(8 / 1.01325))
    w = 30 * fr * 8766 / 12 * 0.10
    ti = filter_interval(150, w, 0.05)
    out(__file__, "b_baseline", [
        f"0.24 bar at 110 % flow -> {at_reference(.24, 1.1):.4f} (n=2), {at_reference(.24, 1.1, 1):.4f} (n=1)",
        f"0.20 bar at 85 % flow  -> {at_reference(.20, .85):.4f} (n=2), {at_reference(.20, .85, 1):.4f} (n=1)",
        f"analyser: drift 0.15 %/month, allowed 1.0, uncertainty 0.4 -> {(1.0 - .4) / .15:.2f} months",
        f"power per bar at 8 bar abs: isentropic {100 * fr:.2f} %, isothermal {100 * iso:.2f} %",
        f"DOE rule 1 % per 2 psi = {1 / (2 * .0689476):.2f} % per bar",
        f"filter: 30 kW, 0.10 per kWh, {8766 / 12:.1f} h/month: {w:.1f} per bar and month",
        f"price 150, rise 0.05 bar/month: change after {ti:.2f} months, at +{.05 * ti:.3f} bar",
        f"cost per month then {150 / ti + w * .05 * ti / 2:.2f}; at 12 months {150 / 12 + w * .05 * 6:.2f};"
        f" at 3 months {150 / 3 + w * .05 * 1.5:.2f}",
        f"extra electricity in one interval {w * .05 * ti ** 2 / 2:.1f}"])

    p3 = PHI(-3)
    z336 = -NormalDist().inv_cdf(1 / 336)
    arl = {s: run_length_cusum(s) for s in (0, .5, 1, 2, 3)}
    out(__file__, "cd_trend", [
        f"one-sided 3s: p = {p3:.5f}, one false alarm in {1 / p3:.0f} days; two-sided {1 / (2 * p3):.0f}",
        f"limit {PURITY - 3 * SD:.1f} %",
        f"p after a fall of 1 s: {PHI(-2):.4f} -> {1 / PHI(-2):.1f} days",
        f"z with one false alarm in 336 days: {z336:.3f}, limit {PURITY - z336 * SD:.2f}",
        "fall/s   3s point   equal-alarm point   CUSUM (delta = s, limit 4 s)",
        *[f"{s:4.1f} {run_length_shewhart(s):10.1f} {run_length_shewhart(s, z336):14.1f} {arl[s]:16.2f}"
          for s in arl],
        "hand estimate CUSUM, 4 s / (fall - 0.5 s): " + ", ".join(f"{s} s: {4 / (s - .5):.1f}" for s in (1, 2, 3)),
        "limits from 40 healthy days: true mean days to a false alarm, 5 / 50 / 95 % points: "
        + " / ".join(f"{v:.0f}" for v in spread_of_run_length()),
        *[f"correlation of neighbouring days {r}: false alarm of the 3s point {days_to_false_alarm('point', r):.0f},"
          f" of CUSUM {days_to_false_alarm('cusum', r):.0f} days" for r in (0, .3, .5, .7)],
        f"evidence at the limit: exp(4) = {math.exp(4):.1f}",
        f"drift {DRIFT} %/day = {DRIFT / SD:.2f} s/day; limit {LIMIT} reached in {(PURITY - LIMIT) / DRIFT:.0f} days",
        f"mean day of signal: point {days_to_signal('point', DRIFT / SD):.1f},"
        f" CUSUM {days_to_signal('cusum', DRIFT / SD):.1f}",
        f"hand estimate CUSUM without noise: {.5 / .1 + math.sqrt(2 * 4 / .1):.1f} days"])
    ser = purity_series()
    cu = cusum(ser, PURITY, SD)
    first_p = next(i for i, y in enumerate(ser, 1) if y < PURITY - 3 * SD)
    first_c = next(i for i, c in enumerate(cu, 1) if c > 4 * SD)
    demo = [94.1, 93.8, 93.7, 93.9, 93.5, 93.6, 93.6]
    out(__file__, "cd_series", [
        f"drift starts after day 40; first point below the limit: day {first_p}",
        f"CUSUM over 0.8: day {first_c}; last day at zero before it:"
        f" {max(i for i, c in enumerate(cu[:first_c], 1) if c == 0)}",
        f"max CUSUM in the first 40 days {max(cu[:40]):.2f}; lowest of first 40 {min(ser[:40]):.2f}",
        f"purity on day {first_c}: line {PURITY - DRIFT * (first_c - 40):.2f}",
        "hand table  y : " + " ".join(f"{y:5.1f}" for y in demo),
        "            C : " + " ".join(f"{c:5.2f}" for c in cusum(demo, PURITY, SD))])

    f_mean = failed(MEAN, t0, BETA)
    out(__file__, "e_life", [
        f"mean life {CYCLES:.0f} cycles of {CYCLE_S:.0f} s = {CYCLES / 1440:.1f} days = {MEAN:.2f} months",
        f"Gamma(1 + 1/3) = {math.gamma(4 / 3):.4f}; t0 = {t0:.2f} months",
        f"failed at the mean life: Weibull {f_mean:.4f}, exponential {1 - math.exp(-1):.4f}",
        *[f"F({t:4.1f}) = {failed(t, t0, BETA):.4f}  hazard {hazard(t, t0, BETA):.4f}/month"
          f"  exponential F {1 - math.exp(-t / MEAN):.4f}" for t in (3, 6, 12, 18, MEAN)],
        f"one in ten failed at {t0 * (-math.log(.9)) ** (1 / BETA):.2f} months",
        f"next month, given 3 / 18 months survived: Weibull"
        f" {1 - (1 - failed(4, t0, BETA)) / (1 - failed(3, t0, BETA)):.4f} /"
        f" {1 - (1 - failed(19, t0, BETA)) / (1 - failed(18, t0, BETA)):.4f}, exponential {1 - math.exp(-1 / MEAN):.4f}",
        f"{VALVES} valves: mean first failure {MEAN / VALVES ** (1 / BETA):.2f} months;"
        f" 4^(1/3) = {VALVES ** (1 / BETA):.4f}",
        f"at least one of {VALVES} in 12 months: {1 - (1 - failed(12, t0, BETA)) ** VALVES:.4f}"])

    b, s0 = fit(FAILED, RUNNING)
    lo, hi = shape_interval(FAILED, RUNNING)
    allt = FAILED + RUNNING
    rows = [f"shape {x:5.2f}: scale {scale_from_record(FAILED, RUNNING, x):6.2f}, mean "
            f"{scale_from_record(FAILED, RUNNING, x) * math.gamma(1 + 1 / x):6.2f}, best age "
            + (f"{best_age(scale_from_record(FAILED, RUNNING, x), x, KAPPA):.2f}"
               if best_age(scale_from_record(FAILED, RUNNING, x), x, KAPPA) else "none")
            for x in (lo, BETA, b, hi)]
    out(__file__, "f_record", [
        f"{len(FAILED)} failed {FAILED}, {len(RUNNING)} not failed {RUNNING}",
        f"total time {sum(allt)} months; exponential mean {sum(allt) / len(FAILED):.1f};"
        f" mean of the failed only {sum(FAILED) / len(FAILED):.1f}",
        f"shape 3: sum t^3 = {sum(t ** 3 for t in allt)}, failed part {sum(t ** 3 for t in FAILED)}",
        f"fit: shape {b:.3f}, scale {s0:.2f}, mean {s0 * math.gamma(1 + 1 / b):.2f}",
        f"95 % likelihood interval of the shape: {lo:.2f} to {hi:.2f}",
        "same rule for the scale: {:.0f} to {:.0f} months".format(*scale_interval(FAILED, RUNNING)),
        *rows,
        f"fit without the running parts: shape {fit(FAILED, [])[0]:.2f}, scale {fit(FAILED, [])[1]:.2f}"])

    a = best_age(t0, BETA, KAPPA)
    never = KAPPA / MEAN
    pairs, m12 = over_accepted_pairs(12, KAPPA), renewals(12, t0, BETA)
    out(__file__, "g_replace", [
        f"best age {a:.2f} months; short formula {short_age(t0, BETA, KAPPA):.2f}",
        f"F at best age {failed(a, t0, BETA):.4f}, lived {lived(a, t0, BETA):.3f}, hazard {hazard(a, t0, BETA):.5f}",
        "age    F       lived   cost/month   against best",
        *[f"{t:5.1f} {failed(t, t0, BETA):.4f} {lived(t, t0, BETA):7.3f} {cost_rate(t, t0, BETA, KAPPA):9.4f}"
          f" {100 * (cost_rate(t, t0, BETA, KAPPA) / cost_rate(a, t0, BETA, KAPPA) - 1):+8.1f} %"
          for t in (6, 9, a, 12, 15, 18, MEAN)],
        f"only after failure: {never:.4f} ({100 * (never / cost_rate(a, t0, BETA, KAPPA) - 1):+.1f} %)",
        f"exponential, replaced at 12: {cost_rate(12, MEAN, 1, KAPPA):.4f}, never: {KAPPA / MEAN:.4f}",
        *[f"kappa {k:4.1f}: best {best_age(t0, BETA, k):.2f}, 12 months costs"
          f" {100 * (cost_rate(12, t0, BETA, k) / cost_rate(best_age(t0, BETA, k), t0, BETA, k) - 1):.1f} % more"
          for k in (2, 3, 4, 8, 16)],
        "all pairs (shape, scale) accepted by the record: best age {:.1f} to {:.1f} months,".format(*pairs[:2])
        + f" 12 months costs at most {100 * pairs[2]:.0f} % more than the best",
        f"all seals renewed at every yearly service: {m12:.4f} failures per seal in 12 months,"
        f" cost {(1 + KAPPA * m12) / 12:.4f} per month against {cost_rate(12, t0, BETA, KAPPA):.4f}"
        f" ({100 * ((1 + KAPPA * m12) / 12 / cost_rate(12, t0, BETA, KAPPA) - 1):.1f} % more)",
        *[f"shape {x}: best {best_age(scale(MEAN, x), x, KAPPA):.2f}" for x in (1.5, 2, 3, 4)],
        f"failures of {VALVES} valves per year: at 12 {12 * VALVES * failed(12, t0, BETA) / lived(12, t0, BETA):.3f},"
        f" at mean life {12 * VALVES * failed(MEAN, t0, BETA) / lived(MEAN, t0, BETA):.3f},"
        f" only after failure {12 * VALVES / MEAN:.3f}"])

    nu, nuv = 12 * 4 / 120, VALVES * failed(12, t0, BETA) / lived(12, t0, BETA) * 3
    nuw = VALVES * (failed(12, t0, BETA) - failed(9, t0, BETA))
    out(__file__, "h_spares", [
        f"12 pilot valves, 1 per 120 months each, lead 4 months: nu = {nu:.2f}",
        *[f"  taken {j}: {poisson(j, nu):.4f}   stock {j + 1}: a spare is there {on_shelf(j + 1, nu):.4f}" for j in range(4)],
        "plant waits for the part, no new failures meanwhile: "
        + ", ".join(f"{j}: {on_shelf_plant_waits(j, nu):.3f}" for j in (1, 2, 3)),
        f"seal kits: {VALVES} valves replaced at 12 months, lead 3 months: nu = {nuv:.4f}",
        *[f"  stock {j}: {on_shelf(j, nuv):.4f}" for j in (1, 2, 3)],
        f"last 3 months before a common service: nu = {nuw:.3f}: "
        + ", ".join(f"{on_shelf(j, nuw):.3f}" for j in (1, 2, 3)),
        f"no plan, failures only: nu = {VALVES / MEAN * 3:.3f}: "
        + ", ".join(f"{on_shelf(j, VALVES / MEAN * 3):.3f}" for j in (1, 2, 3)),
        f"lead time doubled, nu 0.8: " + ", ".join(f"{on_shelf(j, .8):.4f}" for j in (1, 2, 3, 4))])

    vn = normal_volume(2, 5, 30)
    tau = vn / 40 * 60
    share = 1.01325 / 5
    gap = gap_after_fill(94 - 20.95, 5)
    t1, t2 = tau * (1 - share), flush_time(tau, gap, .1)
    n = math.log((94 - 20.95) / .1) / math.log(5 / 1.01325)
    out(__file__, "i_service", [
        f"2 m3 at 5 bar abs, 30 C: {vn:.3f} Nm3; flow 40 Nm3/h: tau {tau:.2f} min",
        f"filling from 1.013 to 5 bar: {t1:.1f} min, purity then {94 - gap:.1f} % ({gap:.2f} below product),"
        f" product used {vn * (1 - share):.1f} Nm3",
        f"flushing {gap:.1f} to 0.1 points: {t2:.1f} min, product {40 * t2 / 60:.1f} Nm3;"
        f" together {t1 + t2:.0f} min and {40 * (t1 + t2) / 60:.1f} Nm3",
        f"after 30 min: {purity_at(30, tau, 5):.1f} %; after 5 min {purity_at(5, tau, 5):.1f} %",
        f"fill and vent: ratio {5 / 1.01325:.3f}, n = {n:.2f} -> 5; gas {5 * vn * (1 - 1.01325 / 5):.1f} Nm3"])

    # ---- the hospital project: read by name ----
    def d(name):
        return read("design", name)
    cycle, lines = d("cycle_time"), []
    for turns in (1, 2):                                 # openings of the valve in one cycle
        for part in (1, .5):                         # part of the year that the train runs
            mean = CYCLES * cycle / turns / part / 86400 / MONTH_DAYS
            best = best_age(scale(mean, BETA), BETA, KAPPA)
            more = cost_rate(12, scale(mean, BETA), BETA, KAPPA) / cost_rate(best, scale(mean, BETA), BETA, KAPPA) - 1
            lines.append(f"{turns} opening(s) a cycle, train runs {part:.1f} of the year: mean {mean:.1f} months,"
                         f" best age {best:.1f}, 12 months {100 * more:.0f} % more")
    b10, shape10 = 3.0e6, 2                          # assumed by Ch 25 (A-198)
    count, each, high = d("oxygen_tank_count"), d("oxygen_tank_volume_each"), d("oxygen_tank_start")
    low, pure = d("site_herat_pressure_standard") / 100, 100 * d("product_purity")
    full = each * high / 1.01325 * 273.15 / 293.15
    exact = math.log((pure - 20.95) / .1) / math.log(high / low)
    fills = math.ceil(exact)
    gas = fills * full * (1 - low / high)
    spare1 = d("train_capacity") - d("demand_design_average")
    spare2 = spare1 + d("train_capacity")
    out(__file__, "p_project", [
        f"cycle {cycle:.0f} s; seals with the mean life of the example, {CYCLES:.0f} openings:", *lines,
        f"best age in openings: {CYCLES * best_age(t0, BETA, KAPPA) / MEAN:.0f}",
        f"assumption of Ch 25: 10 % failed after 3 million openings, shape 2: valve with"
        f" {d('valve_openings_twice'):.0f} openings a year fails in the first year with"
        f" probability {1 - .9 ** ((d('valve_openings_twice') / b10) ** shape10):.4f}",
        f"delivery booster: ratio {d('delivery_booster_ratio'):.2f}",
        f"delivery tank: {count} x {each} m3, empty in {d('oxygen_tank_time_peak'):.1f} min at the design peak,"
        f" one alone in {d('oxygen_tank_time_peak') / count:.1f} min"
        f" ({d('oxygen_tank_time_average') / count:.1f} at the design-day mean); restart {d('plant_restart_time'):.0f} min",
        f"one tank, {high:.0f} bar abs, 20 C: {full:.2f} Nm3; outdoor pressure {low:.3f} bar",
        f"fill and vent to 0.1 points of {pure:.0f} %: ratio {high / low:.2f}, n = {exact:.2f} -> {fills};"
        f" gas {gas:.1f} Nm3",
        f"spare product on the design day: one train {spare1:.2f}, two trains {spare2:.2f} Nm3/h;"
        f" time {gas / spare1:.1f} h or {gas / spare2:.1f} h",
        f"outlet of the boosters on the hot day: delivery {d('delivery_booster_temperature'):.0f} C,"
        f" filling {d('filling_booster_temperature'):.0f} C;"
        f" set pressure without delivery booster {d('pipeline_set_fallback'):.2f} bar gauge"])

    tb = scale(4500, 2) / 1000
    ab = best_age(tb, 2, 5)
    nu5 = 10 * 1 / 50 * 6
    vn3 = normal_volume(1, 6, 20)
    out(__file__, "m_examples", [
        f"rings: mean 4500 h, shape 2: scale {1000 * tb:.0f} h; kappa 5: short {1000 * short_age(tb, 2, 5):.0f},"
        f" exact {1000 * ab:.0f} h; F exact {failed(ab, tb, 2):.3f}",
        f"  F at 3000 h {failed(3, tb, 2):.3f}, F at 4500 h {failed(4.5, tb, 2):.3f}",
        f"  cost rate at 3000 h against best {cost_rate(3, tb, 2, 5) / cost_rate(ab, tb, 2, 5):.4f}",
        f"sensors: 10 pieces, 50 months, lead 6: nu {nu5:.2f}; "
        + ", ".join(f"{j}: {on_shelf(j, nu5):.4f}" for j in (1, 2, 3, 4))])

    e4 = scale(30, 2.5)
    out(__file__, "x_exercises", [
        f"1: window 6 h, every 4 h, p 0.9: {seen(6, 4, .9):.4f}; every 2 h {seen(6, 2, .9):.4f}",
        f"2: 0.30 bar at 120 %: {at_reference(.3, 1.2):.4f}; with density ratio 0.9: {at_reference(.3, 1.2, 2, .9):.4f}",
        "3: C = " + " ".join(f"{c:.2f}" for c in cusum([93.6, 93.9, 93.4, 93.5, 93.3], 93.8, .3)),
        f"4: 2-of-3 beyond 2 s: p = {3 * PHI(-2) ** 2 * (1 - PHI(-2)) + PHI(-2) ** 3:.5f}",
        f"5: exponential 40 months: F(40) {1 - math.exp(-1):.3f}, F(10) {1 - math.exp(-.25):.3f}",
        f"6: mean 30, shape 2.5: scale {e4:.2f}, F(30) {failed(30, e4, 2.5):.3f}, 10 % at"
        f" {e4 * (-math.log(.9)) ** (1 / 2.5):.1f}",
        f"7: same, kappa 6: short {short_age(e4, 2.5, 6):.1f}, exact {best_age(e4, 2.5, 6):.1f}",
        f"8: 20 parts, 1 per 100 months, lead 5: nu 1: " + ", ".join(f"{j}: {on_shelf(j, 1):.3f}" for j in range(1, 6)),
        f"9: 1 m3 at 6 bar abs, 20 C: {vn3:.2f} Nm3, 20 Nm3/h: tau {vn3 / 20 * 60:.1f} min;"
        f" from 60 % to 93 % (94 fed): {flush_time(vn3 / 20 * 60, 34, 1):.0f} min",
        f"4: ten charts: one false alarm in {1 / (1 - (1 - PHI(-3)) ** 10):.0f} days",
        f"10: F at the best age {failed(a, t0, BETA):.4f} against 1/14 = {1 / 14:.4f}",
        "11: two seals, kappa 8",
        *[f"  mean {m}, shape {x}: best age {best_age(scale(m, x), x, KAPPA):.1f},"
          f" cost {cost_rate(best_age(scale(m, x), x, KAPPA), scale(m, x), x, KAPPA):.3f},"
          f" only after failure {KAPPA / m:.3f}" for m, x in ((22.8, 3), (27, 1.3))]])

    # ---- plot data ----
    def table(name, head, rows_):
        with open(os.path.join(PLOT, f"ch41-{name}.csv"), "w", newline="\n", encoding="utf-8") as fh:
            csv.writer(fh, lineterminator="\n").writerows([head, *rows_])
    table("purity", ["day", "y", "c"], [[i, f"{y:.3f}", f"{c:.4f}"] for i, (y, c) in enumerate(zip(ser, cu), 1)])
    table("life", ["t", "w", "e"], [[t / 2, f"{failed(t / 2, t0, BETA):.5f}", f"{1 - math.exp(-t / 2 / MEAN):.5f}"]
                                    for t in range(0, 101)])
    table("cost", ["t", "w", "e"], [[t / 4, f"{cost_rate(t / 4, t0, BETA, KAPPA):.5f}",
                                     f"{cost_rate(t / 4, MEAN, 1, KAPPA):.5f}"] for t in range(8, 161)])
    table("poisson", ["j", "p", "cum"], [[j, f"{poisson(j, nu):.5f}", f"{on_shelf(j + 1, nu):.5f}"] for j in range(5)])
    table("flush", ["t", "y"], [[t, f"{purity_at(t, tau, 5):.4f}"] for t in
                                sorted([*range(0, 101), round(t1, 3)])])
    rng, rows_ = random.Random(3), []
    for d in range(0, 181, 6):                       # filter: clean until day 90, then fouling
        fl = 1 + .15 * math.sin(d / 14) + rng.uniform(-.03, .03)
        true = .20 + (.0012 * max(0, d - 90))
        rows_.append([d, f"{true * fl ** 2:.4f}", f"{true:.4f}", f"{fl:.3f}"])
    table("filter", ["day", "raw", "ref", "flow"], rows_)

    def rec(v, u, note):
        return {"value": round(v, 4), "unit": u, "note": note, "tag": "computed",
                "source": "companion/ch41/upkeep.py (assumed inputs)", "retrieved": "2026-12-24"}
    publish("ch41", {
        "seal_replacement_age": rec(12, "month", "planned replacement of main-valve seals, example plant of Ch 41"),
        "seal_failures_per_year": rec(12 * VALVES * failed(12, t0, BETA) / lived(12, t0, BETA), "1/year",
                                      "unplanned seal failures of 4 main valves with planned replacement at 12 months"),
        "compressor_power_per_bar": rec(fr, "1/bar", "relative rise of isentropic power per bar at 8 bar absolute")})


if __name__ == "__main__":
    main()
