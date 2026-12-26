"""Appendix A: every number and curve of the mathematics and units appendix.

    python companion/app_a/app_a_math.py
"""
from __future__ import annotations

import csv
import math
import os
import random
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, write_output  # noqa: E402

V = constant("app_a_vessel_volume")
P0, P1, PF = (constant("app_a_pressure_" + k) for k in ("start", "read", "target"))
T1 = constant("app_a_time_read")
UP, UT = constant("app_a_pressure_uncertainty"), constant("app_a_time_uncertainty")
R = constant("gas_constant")
ATM = constant("unit_atm")
TEMP = 293.15                      # K, the vessel stays at 20 C (assumed)


# ---- the vessel -------------------------------------------------------------
def time_to(pf, p0=P0, p1=P1, t1=T1):
    """Minutes until the pressure is pf, from two readings p0 (t = 0) and p1 (t = t1)."""
    return t1 * math.log(p0 / pf) / math.log(p0 / p1)


TAU = T1 / math.log(P0 / P1)       # min


def pressure(t):
    return P0 * math.exp(-t / TAU)


# ---- numerical tools ----------------------------------------------------------
def trapezoid(ys, h):
    return h * (sum(ys) - (ys[0] + ys[-1]) / 2)


def euler(f, y, dt, steps):
    out = [y]
    for _ in range(steps):
        y = y + dt * f(y)
        out.append(y)
    return out


def newton(g, dg, x, tol=1e-12):
    path = [x]
    for _ in range(50):
        x = x - g(x) / dg(x)
        path.append(x)
        if abs(path[-1] - path[-2]) < tol:
            break
    return path


# [start: thomas]
def thomas(low, main, up, rhs):
    """Solve a tridiagonal system. low[0] and up[-1] are not used."""
    n, d, y = len(main), list(main), list(rhs)
    for i in range(1, n):                      # elimination, from the top down
        w = low[i] / d[i - 1]
        d[i] -= w * up[i - 1]
        y[i] -= w * y[i - 1]
    x = [0.0] * n
    x[-1] = y[-1] / d[-1]
    for i in range(n - 2, -1, -1):             # back substitution, from the bottom up
        x[i] = (y[i] - up[i] * x[i + 1]) / d[i]
    return x
# [end: thomas]


def matvec(a, x):
    return [sum(p * q for p, q in zip(row, x)) for row in a]


def two_vessels(t, p1, p2, a1, a2):
    """Pressures of two connected vessels from the two modes."""
    mean, diff = (a2 * p1 + a1 * p2) / (a1 + a2), (p1 - p2) * math.exp(-(a1 + a2) * t)
    return mean + a1 / (a1 + a2) * diff, mean - a2 / (a1 + a2) * diff


# ---- probability ----------------------------------------------------------------
def within(k):
    """Probability that a normal quantity lies within k standard deviations."""
    return math.erf(k / math.sqrt(2))


def normal(z):
    return math.exp(-z * z / 2) / math.sqrt(2 * math.pi)


def mean_of_uniform(z, n):
    """Density of the standardised mean of n uniform numbers (exact, Irwin-Hall)."""
    s = math.sqrt(n / 12)
    x = z * s + n / 2
    if not 0 <= x <= n:
        return 0.0
    return s * sum((-1) ** k * math.comb(n, k) * (x - k) ** (n - 1)
                   for k in range(int(math.floor(x)) + 1)) / math.factorial(n - 1) if n > 1 else s


def poisson(k, m):
    return math.exp(-m) * m**k / math.factorial(k)


def shelf(stock, m):
    """Probability that a part is on the shelf: fewer than `stock` were taken in the last lead time."""
    return sum(poisson(k, m) for k in range(stock))


def shelf_empty_simulated(rate, stock, lead=.25, stops=False, n=200000, seed=2):
    """Share of failures that find an empty shelf; every part taken is ordered the same day.

    stops=True: one single valve, which cannot fail again while it waits for its part."""
    rng, t, arrive, empty = random.Random(seed), 0.0, [0.0] * stock, 0
    for _ in range(n):
        t += rng.expovariate(rate)
        ready = arrive.pop(0)                 # the part that reaches (or reached) the shelf first
        arrive.append(t + lead)
        if ready > t:
            empty += 1
            t = ready if stops else t
    return empty / n


def within_t(k, n):
    """Probability that a further reading lies within k s of the true mean, s from n readings."""
    f = n - 1
    c = math.gamma((f + 1) / 2) / math.sqrt(f * math.pi) / math.gamma(f / 2)
    return trapezoid([c * (1 + (k * (2 * i / 4000 - 1)) ** 2 / f) ** (-(f + 1) / 2) for i in range(4001)], 2 * k / 4000)


def valve(p, xt=.70, outside=ATM / 1e5):
    """Relative flow of a valve at the pressure p, from the relation of chapter 6."""
    x = min(1 - outside / p, xt)
    return p * math.sqrt(x) * (1 - x / 3 / xt)


def valve_time(pf, n=4000):
    """Minutes to pf with that valve, scaled so that 6 to 5 bar takes 10 minutes."""
    def area(a, b):
        h = (a - b) / n
        return sum(h / valve(b + (i + .5) * h) for i in range(n))
    return T1 * area(P0, pf) / area(P0, P1)


def sensitivities(pf=PF, p0=P0, p1=P1, t1=T1):
    """Partial derivatives of time_to with respect to p0, p1, pf and t1."""
    a, t = math.log(p0 / p1), time_to(pf, p0, p1, t1)
    return {"p0": (t1 - t) / (p0 * a), "p1": t / (p1 * a), "pf": -t1 / (pf * a), "t1": t / t1}


def monte_carlo(n=200000, seed=1, shared=False):
    rng, out = random.Random(seed), []
    for _ in range(n):
        if shared:
            e = rng.gauss(0, UP)
            es = (e, e, e)
        else:
            es = tuple(rng.gauss(0, UP) for _ in range(3))
        out.append(time_to(PF + es[2], P0 + es[0], P1 + es[1], T1 + (0 if shared else rng.gauss(0, UT))))
    m = sum(out) / n
    return out, m, math.sqrt(sum((x - m) ** 2 for x in out) / (n - 1))


# ---- output -----------------------------------------------------------------------
def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def table(name, header, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([[f"{v:.6g}" for v in row] for row in rows])


def main():
    # a: derivative
    exact = -pressure(10) / TAU
    b = constant("lilsx_n2_b0") * 101.325 * math.exp(constant("lilsx_n2_heat") / R / 296.15)
    qm = constant("lilsx_saturation")
    slope = lambda p: qm * b / (1 + b * p) ** 2                                # noqa: E731
    save("a_derivative", [
        *[f"interval {h:4g} min: P(10+h) = {pressure(10 + h):.5f} bar; slope {(pressure(10 + h) - pressure(10)) / h:.5f} bar/min"
          for h in (20, 10, 5, 1, .1)],
        f"derivative at 10 min: {exact:.5f} bar/min",
        *[f"h = {h}: forward error {(pressure(10 + h) - pressure(10)) / h - exact:+.6f},"
          f" central {(pressure(10 + h) - pressure(10 - h)) / 2 / h - exact:+.7f}" for h in (2, 1)],
        f"Langmuir slope at 0.8 atm {slope(.8):.4f}, at 5 atm {slope(5):.4f} mmol/(g atm); ratio {slope(.8) / slope(5):.1f}",
    ])

    # b: exponential and logarithm
    save("b_exponential", [
        *[f"(1 + 1/{n})^{n} = {(1 + 1 / n) ** n:.5f}" for n in (1, 10, 100, 1000)], f"e = {math.e:.5f}",
        f"ln(6/5) = {math.log(1.2):.5f}; time constant {TAU:.3f} min = {TAU * 60:.0f} s; half-life {TAU * math.log(2):.3f} min",
        *[f"t = {t:3d}: P = {pressure(t):.3f}, ln P = {math.log(pressure(t)):.4f}" for t in (0, 10, 20, 30, 40)],
        f"6^(0.4/1.4) = exp({0.4 / 1.4:.4f} x {math.log(6):.4f}) = {6 ** (0.4 / 1.4):.4f}",
        f"ln 10 = {math.log(10):.4f}",
        *[f"after {k} time constants: {100 * math.exp(-k):.2f} % left" for k in (1, 2, 3, 5)],
    ])

    # c: integral. n = PV/RT, flow = n / tau
    n0 = P0 * 1e5 * V / R / TEMP
    reads = [pressure(t) for t in (0, 10, 20, 30, 40)]
    area = TAU * (P0 - pressure(40))
    left, right, trap = 10 * sum(reads[:-1]), 10 * sum(reads[1:]), trapezoid(reads, 10)
    per = V * 1e5 / R / TEMP / TAU                                          # mol per bar min
    half = trapezoid([pressure(5 * i) for i in range(9)], 5)
    save("c_integral", [
        f"n at start {n0:.2f} mol; at 40 min {n0 * pressure(40) / P0:.2f} mol; left the vessel {n0 * (1 - pressure(40) / P0):.2f}",
        f"valve: flow = {per:.4f} mol/(min bar) x P; at start {per * P0:.4f} mol/min ="
        f" {per * P0 / 60:.5f} mol/s = {per * P0 * 60 * R * 273.15 / ATM:.3f} Nm3/h",
        f"area under P, 0 to 40 min: left {left:.3f}, right {right:.3f}, trapezoid {trap:.3f}, exact {area:.3f} bar min",
        f"trapezoid error {trap - area:+.3f} ({100 * (trap / area - 1):+.2f} %); estimate h^2/12 (P'(40)-P'(0)) = "
        f"{100 / 12 * (P0 - pressure(40)) / TAU:+.3f}; with 5 min {half - area:+.3f}",
        f"gas from the area: {per * trap:.2f} mol; mean pressure {area / 40:.3f} bar; plain mean of the ends {(P0 + reads[-1]) / 2:.3f}",
    ])

    # d: differential equation
    line = T1 * (P0 - PF) / (P0 - P1)
    e1 = euler(lambda p: -p / TAU, P0, 10, 4)
    fine = {dt: euler(lambda p: -p / TAU, P0, dt, round(40 / dt))[-1] for dt in (10, 5, 1)}
    save("d_ode", [
        f"straight line says {line:.1f} min; exponential says {time_to(PF):.3f} min; pressure at 30 min {pressure(30):.3f} bar",
        f"valve constant G = V/(R T tau) = {V / (R * TEMP * TAU * 60):.4e} mol/(s Pa) = {V * 1e5 / (R * TEMP * TAU * 60):.5f} mol/(s bar)",
        f"choked down to {ATM / 1e5 / (2 / 2.4) ** (1.4 / .4):.3f} bar (critical ratio {(2 / 2.4) ** (1.4 / .4):.4f})",
        f"valve with x_T = 0.70 (chapter 6): choked down to {ATM / 1e5 / .3:.3f} bar; flow below proportional at 3 bar"
        f" {100 * (1 - valve(3) / valve(6) * 2):.2f} %, at 2 bar {100 * (1 - valve(2) / valve(6) * 3):.2f} %;"
        f" time to 3 bar {valve_time(3):.2f} min, to 2 bar {valve_time(2):.2f} min",
        *[f"  at {p} bar: x = {1 - ATM / 1e5 / p:.4f}, flow / proportional flow = {valve(p) / p / (valve(6) / 6):.4f}" for p in (3, 2)],
        f"straight line reaches 0 bar at {T1 * P0 / (P0 - P1):.0f} min; exponential then {pressure(60):.3f} bar",
        "Euler, step 10 min: " + ", ".join(f"{p:.3f}" for p in e1) + f"; exact at 40 {pressure(40):.4f}",
        *[f"  step {dt:2d} min: P(40) = {v:.4f}, error {v - pressure(40):+.4f}" for dt, v in fine.items()],
        f"filling with 0.030 mol/s: final pressure {0.030 / (V * 1e5 / (R * TEMP * TAU * 60)):.3f} bar",
        f"  from 1 bar, at 60 min: {(lambda f: f + (1 - f) * math.exp(-60 / TAU))(0.030 / (V * 1e5 / (R * TEMP * TAU * 60))):.3f} bar",
    ])

    # e: Taylor
    def err(x):                     # relative error of 1 - x against exp(-x)
        return 1 - (1 - x) * math.exp(x)
    lo, hi = 0.0, 0.5
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if err(mid) < .01 else (lo, mid)
    chord = 10.0
    while (P0 - chord * (P0 - P1) / T1) / pressure(chord) > .99:
        chord += .001
    re = 1e5
    path = newton(lambda x: x + 2 * math.log10(x) - 2 * math.log10(re) + .8,
                  lambda x: 1 + 2 / (x * math.log(10)), 5.0)
    save("e_taylor", [
        *[f"x = {x}: exp(-x) = {math.exp(-x):.6f}; 1-x = {1 - x:.6f}; +x2/2 {1 - x + x * x / 2:.6f};"
          f" -x3/6 {1 - x + x * x / 2 - x**3 / 6:.6f}" for x in (.1, .5, 1, 2)],
        f"1 - x is within 1 % while x < {lo:.4f}, that is {lo * TAU:.1f} min",
        f"the chord through 0 and 10 min is 1 % too low at {chord:.1f} min",
        f"ln(1.2) = {math.log(1.2):.5f}: x {.2:.4f}, x - x2/2 {.2 - .02:.4f}, + x3/3 {.2 - .02 + .008 / 3:.5f}",
        f"first step from x = 5: g = {5 + 2 * math.log10(5) - 10 + .8:.4f}, g' = {1 + 2 / (5 * math.log(10)):.4f}",
        "Newton for x = 1/sqrt(f), Re = 1e5: " + ", ".join(f"{x:.6f}" for x in path) + f"; f = {1 / path[-1]**2:.5f}",
    ])

    # f: matrices
    low, main_, up, rhs = [0, -1, -1], [3, 3, 3], [-1, -1, 0], [120, 20, 40]
    x = thomas(low, main_, up, rhs)
    save("f_matrix", [
        "T = " + ", ".join(f"{v:.4f}" for v in x),
        "check A T = " + ", ".join(f"{v:.6f}" for v in matvec([[3, -1, 0], [-1, 3, -1], [0, -1, 3]], x)),
        "pivots 3, 8/3 = 2.6667, 21/8 = 2.6250; right side 120, 60, 62.5",
        f"operations, n = 1000: full (2/3) n^3 = {2 / 3 * 1e9:.2e}, tridiagonal 8 n = 8e3, ratio {2 / 3 * 1e9 / 8e3:.0f}",
        "steady: " + ", ".join(f"{v:.1f}" for v in thomas([0, -1, -1], [2, 2, 2], [-1, -1, 0], [100, 0, 20])),
    ])

    # g: eigenvalues
    a1, a2 = 0.1, 0.5
    k = a1 + a2
    ex = lambda dt, n: euler(lambda d: -k * d, 5.0, dt, n)                     # noqa: E731
    save("g_modes", [
        f"rates: 0 and {-k:.2f} 1/min; time constant {1 / k:.3f} min; final pressure {(a2 * 6 + a1 * 1) / k:.4f} bar",
        *[f"t = {t}: P1 = {two_vessels(t, 6, 1, a1, a2)[0]:.4f}, P2 = {two_vessels(t, 6, 1, a1, a2)[1]:.4f}" for t in (0, 1, 2, 5)],
        f"largest stable step {2 / k:.3f} min",
        *[f"step {dt}: factor {1 - k * dt:+.2f}; difference " + ", ".join(f"{v:.3f}" for v in ex(dt, 5)) for dt in (1, 3, 4)],
        f"implicit, step 4: factor {1 / (1 + 4 * k):.4f}: " + ", ".join(f"{5 / (1 + 4 * k)**i:.3f}" for i in range(4)),
    ])

    # h: distribution
    xs = [93.1, 92.8, 93.0, 93.4, 92.9, 93.2, 92.9, 93.1]
    m = sum(xs) / len(xs)
    ss = sum((x_ - m) ** 2 for x_ in xs)
    s = math.sqrt(ss / 7)
    save("h_distribution", [
        f"mean {m:.3f}; sum of squares {ss:.4f}; s = {s:.4f}; with n instead of n-1 {math.sqrt(ss / 8):.4f}; of the mean {s / math.sqrt(8):.4f}",
        *[f"normal, within {q} s: {100 * within(q):.2f} %" for q in (1, 1.96, 2, 3)],
        f"s known from 8 readings only: within 2 s {100 * within_t(2, 8):.1f} %, within 2.365 s {100 * within_t(2.365, 8):.1f} %,"
        f" that is {2.365 * s:.2f}",
        f"one side beyond 2 s: {50 * (1 - within(2)):.2f} %",
        *[f"mean of {n} uniform numbers, within 2 s: "
          f"{100 * min(1, trapezoid([mean_of_uniform(-2 + 4 * i / 4000, n) for i in range(4001)], .001)):.2f} %" for n in (1, 2, 4)],
    ])

    # i: events in time
    save("i_events", [
        f"rate 2 per year, 3 months: mean 0.5; none {poisson(0, .5):.4f}, one {poisson(1, .5):.4f}, two or more {1 - poisson(0, .5) - poisson(1, .5):.4f}",
        *[f"shelf with {n_} part(s): filled {shelf(n_, .5):.4f}, empty {1 - shelf(n_, .5):.4f};"
          f" simulated {shelf_empty_simulated(2, n_):.3f}" for n_ in (1, 2, 3)],
        f"one valve that stops while it waits, one part: empty m/(1+m) = {.5 / 1.5:.3f}; simulated {shelf_empty_simulated(2, 1, stops=True):.3f}",
        f"one year: none {poisson(0, 2):.4f}, one {poisson(1, 2):.4f}, two {poisson(2, 2):.4f}, three {poisson(3, 2):.4f}, four or more"
        f" {1 - sum(poisson(j, 2) for j in range(4)):.4f}",
        f"binomial 12 months, p = 2/12: none {(1 - 2 / 12) ** 12:.4f}; 365 days {(1 - 2 / 365) ** 365:.4f}",
        f"alive after the mean time: {math.exp(-1):.3f}; median time {math.log(2) / 2 * 12:.2f} months",
        f"2 of 3 machines, each ready with probability 0.95: {3 * .95**2 * .05 + .95**3:.5f}; all 3 {.95**3:.4f}",
    ])

    # j: uncertainty
    d = sensitivities()
    parts = {q: d[q] * (UT if q == "t1" else UP) for q in d}
    uc = math.sqrt(sum(v * v for v in parts.values()))
    sample, mm, ms = monte_carlo()
    _, _, mshared = monte_carlo(shared=True)
    offset = (d["p0"] + d["p1"] + d["pf"]) * UP
    p20, d20 = pressure(20), None
    d20 = sensitivities(p1=p20, t1=20)
    u20 = math.sqrt(sum((d20[q] * (UT if q == "t1" else UP)) ** 2 for q in d20))
    rel = math.sqrt(.02**2 + .03**2 + .10**2)
    save("j_uncertainty", [
        *[f"{q}: derivative {d[q]:+.3f}, contribution {parts[q]:+.3f} min, share {100 * parts[q]**2 / uc**2:.0f} %" for q in d],
        f"u_c = {uc:.3f} min; 2 u_c = {2 * uc:.2f}; t = {time_to(PF):.2f}",
        f"Monte Carlo, 200000 draws: mean {mm:.2f}, s {ms:.3f} min; within 2 u_c of t: "
        f"{100 * sum(abs(v - time_to(PF)) < 2 * uc for v in sample) / len(sample):.1f} %",
        f"one shared offset of the gauge: {offset:+.4f} min by derivatives; Monte Carlo {mshared:.4f} min",
        f"gas 2 K colder at the second reading: P1 {-P1 * 2 / TEMP:+.4f} bar, time {time_to(PF, p1=P1 * (1 - 2 / TEMP)) - time_to(PF):+.2f} min",
        f"second reading at 20 min ({p20:.3f} bar): u_c = {u20:.3f} min",
        "  contributions: " + ", ".join(f"{q} {d20[q] * (UT if q == 't1' else UP):+.3f}" for q in d20),
        f"product of three with 2, 3 and 10 %: {100 * rel:.2f} %; without the 3 %: {100 * math.hypot(.02, .10):.2f} %",
    ])

    # k: units
    molar = lambda T, P=ATM: R * T / P * 1000                                  # noqa: E731   L/mol
    nm3h = 1000 / molar(273.15) / 3600
    cfm = constant("unit_cubic_foot") * 60
    units = {"bar": 1e5, "kPa": 1e3, "atm": ATM, "psi": constant("unit_psi"), "mmHg": constant("unit_mmhg"),
             "cmH2O": constant("unit_cmh2o")}
    save("k_units", [
        f"molar volume at 1 atm: 0 C {molar(273.15):.4f}, 15 C {molar(288.15):.4f}, 20 C {molar(293.15):.4f}, 25 C {molar(298.15):.4f} L/mol",
        f"1 Nm3/h = {nm3h:.6f} mol/s = {nm3h * 3600:.3f} mol/h; O2 {nm3h * 3600 * 31.9988 / 1000:.4f} kg/h",
        f"1 Nm3/h = {1000 / 60:.3f} L/min at 0 C, {1000 / 60 * 293.15 / 273.15:.3f} L/min at 20 C, 1 atm",
        f"10 L/min at 20 C, 1 atm = {10 * 60 / 1000 * 273.15 / 293.15:.4f} Nm3/h = {10 / 60 / molar(293.15):.6f} mol/s",
        f"1 ft3/min = {cfm:.4f} m3/h (same T and P); ft3/min at 60 F, 1 atm = {cfm * 273.15 / 288.7056:.4f} Nm3/h",
        "pressure  " + " ".join(f"{u:>10s}" for u in units),
        *[f"1 {u:6s}  " + " ".join(f"{a / v:10.5g}" for v in units.values()) for u, a in units.items()],
        f"4 bar gauge at 0.805 atm outside: {4 + .805 * 1.01325:.3f} bar absolute; at 1 atm {4 + 1.01325:.3f}",
        f"b = 1 1/atm = {1 / 101.325:.6f} 1/kPa = {1 / 1.01325:.5f} 1/bar",
        f"1 kWh = 3.6 MJ = {3.6e6 / constant('unit_btu'):.1f} Btu; 1 hp = {constant('unit_horsepower') / 1000:.4f} kW;"
        f" 1 lb = {constant('unit_pound'):.4f} kg",
        f"0.5 kWh/Nm3 = {.5 * 3.6e6 / (1000 / molar(273.15)) / 1000:.1f} kJ/mol",
    ])

    # worked examples and exercises
    tc = 20 / math.log(10)
    save("m_examples", [
        f"1: time constant {tc:.3f} s; 93 to 82 with alarm at 90: {tc * math.log(11 / 8):.2f} s; reading after 20 s {82 + 11 * .1:.2f}",
        f"   half time constant: {tc / 2 * math.log(11 / 8):.2f} s",
        f"2: mass {6.90 * 30 / .60:.1f} kg; relative {100 * math.sqrt(.02**2 + .01**2 + .08**2):.2f} %, "
        f"{6.90 * 30 / .60 * math.sqrt(.02**2 + .01**2 + .08**2):.1f} kg; with 4 %: {100 * math.sqrt(.02**2 + .01**2 + .04**2):.2f} %; flow exact: {100 * math.hypot(.01, .08):.2f} %",
        f"3: mean 4 x 1.5 x 0.25 = 1.5; P(0) {poisson(0, 1.5):.4f} P(1) {poisson(1, 1.5):.4f} P(2) {poisson(2, 1.5):.4f} P(3) {poisson(3, 1.5):.4f}"
        f" P(4) {poisson(4, 1.5):.4f}; shelf empty with 4 parts {1 - shelf(4, 1.5):.4f}, with 5 parts {1 - shelf(5, 1.5):.4f}",
    ])
    x4 = newton(lambda y: y + 2 * math.log10(y) - 2 * math.log10(1e4) + .8, lambda y: 1 + 2 / (y * math.log(10)), 5.0)
    save("x_exercises", [
        f"2: time to 2 bar {time_to(2):.2f} min; line {T1 * 4:.0f}",
        f"3: 8 bar.. tau from 7.0 to 6.3 in 15: {15 / math.log(7 / 6.3):.1f}; to 5: {15 * math.log(7 / 5) / math.log(7 / 6.3):.1f} min",
        f"4: trapezoid 0,20,40: {trapezoid([pressure(0), pressure(20), pressure(40)], 20):.3f}, error {trapezoid([pressure(0), pressure(20), pressure(40)], 20) - area:+.3f}",
        f"5: LDF 0.1 1/s: 95 % after {math.log(20) / .1:.1f} s; share in 30 s {1 - math.exp(-3):.4f}",
        f"6: Newton at Re 1e4: {', '.join(f'{v:.4f}' for v in x4[:5])}; f = {1 / x4[-1]**2:.4f}",
        "7: " + ", ".join(f"{v:.3f}" for v in thomas([0, -1, -1], [3, 3, 3], [-1, -1, 0], [80, 20, 40])),
        f"8: 3 bar and 1 bar, equal vessels a = 0.2: difference below 0.05 bar at {math.log(2 / .05) / .4:.2f} min; step limit {2 / .4:.1f}",
        f"9: n for 0.02 from s 0.2: {(.2 / .02) ** 2:.0f}",
        f"10: 6 failures a year, 2 months: none {math.exp(-1):.4f}, more than 2 {1 - sum(poisson(j, 1.0) for j in range(3)):.4f}",
        f"11: 50 psi gauge at 1 atm: {(50 * constant('unit_psi') + ATM) / 1e5:.3f} bar abs; 120 ft3/min at 20 C, 1 atm ="
        f" {120 * cfm:.1f} m3/h = {120 * cfm * 273.15 / 293.15:.1f} Nm3/h",
        f"12: P 5.6 +- .02, 5.0+-.02 in 6 min: ln ratio {math.log(5.6 / 5):.4f}, u {math.hypot(.02 / 5.6, .02 / 5):.5f},"
        f" relative {100 * math.hypot(.02 / 5.6, .02 / 5) / math.log(5.6 / 5):.2f} %, tau {6 / math.log(5.6 / 5):.1f} min",
    ])

    # least squares line through ln P with small reading errors
    ts, ps = (0, 10, 20, 30, 40), (6.00, 5.02, 4.15, 3.49, 2.88)
    ys = [math.log(p) for p in ps]
    ws = [p * p / sum(q * q for q in ps) for p in ps]
    tw, yw = sum(w * t for w, t in zip(ws, ts)), sum(w * y for w, y in zip(ws, ys))
    slw = sum(w * (t - tw) * (y - yw) for w, t, y in zip(ws, ts, ys)) / sum(w * (t - tw) ** 2 for w, t in zip(ws, ts))
    tb, yb = sum(ts) / 5, sum(ys) / 5
    sxx = sum((t - tb) ** 2 for t in ts)
    sl = sum((t - tb) * (y - yb) for t, y in zip(ts, ys)) / sxx
    ic = yb - sl * tb
    sr = math.sqrt(sum((y - ic - sl * t) ** 2 for t, y in zip(ts, ys)) / 3)
    save("z_fit", [
        "ln P: " + ", ".join(f"{y:.4f}" for y in ys) + f"; means {tb:.0f}, {yb:.4f}; Sxx {sxx:.0f}",
        f"Sxy {sl * sxx:.4f}",
        f"slope {sl:.6f} 1/min, intercept {ic:.4f} (P0 = {math.exp(ic):.3f}); tau {-1 / sl:.2f} min; time to 3 bar {(ic - math.log(3)) / -sl:.2f}",
        f"weights P^2: tau {-1 / slw:.2f} min; time to 3 bar {tw + (math.log(3) - yw) / slw:.2f} min;"
        f" u(ln P) {.02 / ps[0]:.4f} to {.02 / ps[-1]:.4f}",
        f"scatter {sr:.4f}; u(slope) {sr / math.sqrt(sxx):.6f}; relative {100 * sr / math.sqrt(sxx) / -sl:.2f} %",
    ])

    # curves
    grid = [i * .5 for i in range(141)]
    table("app-a-vessel.csv", ("t", "p", "line", "lnp"), [(t, pressure(t), P0 - t / 10, math.log(pressure(t))) for t in grid])
    table("app-a-taylor.csv", ("x", "f", "t1", "t2", "t3"), [
        (x_, math.exp(-x_), 1 - x_, 1 - x_ + x_ * x_ / 2, 1 - x_ + x_ * x_ / 2 - x_**3 / 6) for x_ in (i * .02 for i in range(126))])
    table("app-a-modes.csv", ("t", "p1", "p2"), [(t, *two_vessels(t, 6, 1, a1, a2)) for t in (i * .05 for i in range(161))])
    for dt in (1, 4):
        table(f"app-a-euler{dt}.csv", ("t", "d"), [(i * dt, v) for i, v in enumerate(ex(dt, 16 // dt))])
    table("app-a-diff.csv", ("t", "d"), [(t, 5 * math.exp(-k * t)) for t in (i * .1 for i in range(161))])
    zs = [-3.5 + .02 * i for i in range(351)]
    table("app-a-clt.csv", ("z", "n1", "n2", "n4", "normal"), [
        (z, *(mean_of_uniform(z, n) for n in (1, 2, 4)), normal(z)) for z in zs])
    table("app-a-poisson.csv", ("k", "half", "two"), [(j, poisson(j, .5), poisson(j, 2)) for j in range(8)])
    table("app-a-survival.csv", ("t", "s"), [(.02 * i, math.exp(-2 * .02 * i)) for i in range(101)])
    width, start = .5, 32.0
    counts = [0] * 26
    for v in sample:
        j = int((v - start) // width)
        if 0 <= j < 26:
            counts[j] += 1
    table("app-a-mc.csv", ("t", "density"), [
        (start + (j + .5) * width, c / len(sample) / width) for j, c in enumerate(counts)])
    table("app-a-mcn.csv", ("t", "normal"), [
        (t, normal((t - time_to(PF)) / uc) / uc) for t in (32 + .1 * i for i in range(121))])


if __name__ == "__main__":
    main()
