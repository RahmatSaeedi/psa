"""Chapter 39: contaminant balance from intake to product, frost point, sampling line,
guard band, false acceptance, test frequency and flushing of the buffer tank.

    python companion/ch39/quality.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, write_output  # noqa: E402

R = constant("gas_constant")
Y_OF, Y_ARF = constant("air_oxygen"), constant("air_argon")
PATM, PN, T0C = 101325.0, 101325.0, 273.15          # Pa, Pa, K
TT, PT = 273.16, 611.657                            # triple point of water, IAPWS R14-08
ICE_A = (-21.2144006, 27.3203819, -6.10598130)
ICE_B = (0.00333333333, 1.20666667, 1.70333333)

# ---- the teaching example (assumptions A-..., data section of the chapter) ----
Y_OP, PSI = 0.934, 0.40                             # product purity, oxygen recovery
CO_LIMIT, CO2_LIMIT, WATER_LIMIT = (constant(f"oxygen93_{c}_limit") for c in ("co", "co2", "water"))
CO2_AIR = constant("air_carbon_dioxide_2025")       # ppm, like the limits
CO_READ, CO_INTAKE, CO_CLEAN = 4.2, 7.0, 0.9        # ppm
S_REP, U_CAL = 0.40, 0.45                           # ppm: scatter, tube batch and pump
K95 = 1.645                                         # one-sided 5 %
PRIOR_MEAN, PRIOR_SD = 3.0, 1.0                     # ppm, population of days
TANK_V, TANK_P, TANK_T, FLOW = 2.0, 6.0e5, 293.15, 30.0   # m3, Pa, K, Nm3/h


def save(name, lines):
    write_output(__file__, name, [w for s in lines for w in textwrap.wrap(
        s, 78, subsequent_indent="    ", drop_whitespace=False, break_on_hyphens=False)])


def write_csv(name, head, rows):
    with open(os.path.join(ROOT, "diagrams", "data", name), "w", newline="\n") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{v:.6g}" for v in r] for r in rows])


# ---- lesson a --------------------------------------------------------------
def mass_conc(ppm, molar_mass, T=293.15, P=PATM):
    """mg/m3 of a gas at `ppm` (mole) in gas at T, P."""
    return ppm * 1e-6 * molar_mass * 1e3 * P / (R * T)


# ---- lesson b --------------------------------------------------------------
def enrichment(beta, y_op=Y_OP, psi=PSI, y_of=Y_OF):
    """Mole fraction in the product over mole fraction in the feed."""
    return beta / psi * y_op / y_of


def penetration(ratio, y_op=Y_OP, psi=PSI, y_of=Y_OF):
    """Fraction of the contaminant of the feed that reaches the product."""
    return ratio * psi * y_of / y_op


# ---- lesson c --------------------------------------------------------------
def p_ice(T):
    """Sublimation pressure of ice (Pa), IAPWS R14-08(2011) Eq. 6."""
    x = T / TT
    return PT * math.exp(sum(a * x**b for a, b in zip(ICE_A, ICE_B)) / x)


def sublimation_heat():
    """J/mol at the triple point: R T^2 d ln p / dT of the same equation, exactly."""
    return R * TT * sum(a * (b - 1) for a, b in zip(ICE_A, ICE_B))


def p_ice_cc(T):
    """Clausius-Clapeyron with a constant heat of sublimation."""
    return PT * math.exp(-sublimation_heat() / R * (1 / T - 1 / TT))


def frost_cc(p_w):
    """Frost point (K) of a water partial pressure p_w (Pa), closed form."""
    return 1 / (1 / TT - R / sublimation_heat() * math.log(p_w / PT))


def frost(p_w):
    """Frost point (K) from the IAPWS equation, by bisection."""
    lo, hi = 150.0, TT
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if p_ice(mid) < p_w else (lo, mid)
    return (lo + hi) / 2


# ---- lesson d --------------------------------------------------------------
def line_delay(length, bore, q_norm, P, T=293.15):
    """Seconds of plug flow in a sample line; q_norm in normal L/min."""
    volume = math.pi / 4 * bore**2 * length * 1e3                       # L
    return volume / (q_norm * PN / P * T / T0C) * 60


def purge_volumes(start, target):
    return math.log(start / target)


# ---- lessons e, f ----------------------------------------------------------
# [start: decide]
def Phi(z):
    """Standard normal distribution function."""
    return 0.5 * math.erfc(-z / math.sqrt(2))


def u_mean(n):
    """Standard uncertainty of the mean of n readings with one batch of tubes."""
    return math.sqrt(S_REP**2 / n + U_CAL**2)


def risk_of(x, u, limit=CO_LIMIT):
    """Probability that the true value is above the limit when x was read."""
    return Phi((x - limit) / u)


def acceptance(k, u, limit=CO_LIMIT):
    return limit - k * u


def global_risks(A, u, m=PRIOR_MEAN, s=PRIOR_SD, limit=CO_LIMIT, steps=4000):
    """(accepted and out of limits, rejected and within), as fractions of all tests."""
    def share(lo, hi, chance):              # midpoint rule; the limit is a cell edge
        h = (hi - lo) / steps
        ys = [lo + (i + 0.5) * h for i in range(steps)]
        return sum(math.exp(-0.5 * ((y - m) / s)**2) * chance(y) for y in ys) \
            * h / (s * math.sqrt(2 * math.pi))
    out = share(limit, limit + 9 * s, lambda y: Phi((A - y) / u))
    within = share(m - 9 * s, limit, lambda y: Phi((y - A) / u))
    return out, within
# [end: decide]


def acceptance_low(k, u, limit):
    """Acceptance limit at a lower specification limit."""
    return limit + k * u


def posterior(x, u, m=PRIOR_MEAN, s=PRIOR_SD):
    """Mean and standard deviation of the true value after reading x."""
    w = 1 / u**2 + 1 / s**2
    return (x / u**2 + m / s**2) / w, math.sqrt(1 / w)


# ---- lesson g --------------------------------------------------------------
def bad_share_bound(n, alpha=0.05):
    """Largest share of days out of limits that still gives n clean random tests with chance alpha."""
    return 1 - alpha**(1 / n)


def false_alarms(k_a, n_d, j=1):
    """Mean number of false alarms per day: j readings in a row, k_a uncertainties away."""
    return n_d * Phi(-k_a)**j


def mean_undetected(interval, p_detect, answer):
    """Mean time (h) from the start of a lasting fault to its detection."""
    return interval * (1 / p_detect - 0.5) + answer


# ---- lesson h --------------------------------------------------------------
def tank_content(V=TANK_V, P=TANK_P, T=TANK_T):
    return V * P / PN * T0C / T                                         # Nm3


def flush_time(y0, y_in, y_end, flow=FLOW):
    return tank_content() / flow * math.log((y0 - y_in) / (y_end - y_in))    # h


def main():
    E1 = enrichment(1.0)
    beta = penetration(CO_READ / CO_INTAKE)
    u1 = u_mean(1)
    A = acceptance(K95, u1)
    save("a_specification", [
        f"5 ppm CO at 20 C, 1 atm            {mass_conc(5, 28.010):.2f} mg/m3",
        f"loss of O2 reading from 5 ppm      {93.4 * 5e-6:.5f} percentage points",
    ])
    lines = [f"y_OP {Y_OP}, recovery {PSI}, ratio y_OP/y_OF     {Y_OP / Y_OF:.3f}",
             f"enrichment with beta = 1           {E1:.2f}",
             f"argon, beta = psi: product         {100 * Y_ARF * enrichment(PSI):.2f} %",
             f"nitrogen by difference             {100 - 93.4 - 100 * Y_ARF * enrichment(PSI):.2f} %",
             f"CO read {CO_READ} for intake {CO_INTAKE}: beta     {beta:.4f}, ratio {CO_READ / CO_INTAKE:.3f}",
             f"94 % as moles: ratio {enrichment(.06):.3f}; product {7 * enrichment(.06):.2f} ppm",
             f"94 % as concentration: product {7 * .06:.2f} ppm, beta {penetration(.06):.5f}",
             f"allowed intake CO for A = {A:.2f}     {A / enrichment(beta):.2f} ppm",
             f"allowed intake CO for 5 ppm        {5 / enrichment(beta):.2f} ppm",
             f"CO2 427.35 ppm: beta = psi {CO2_AIR * enrichment(PSI):.0f} ppm; allowed beta "
             f"{penetration(CO2_LIMIT / CO2_AIR):.4f}",
             f"oil 0.01 mg/m3, beta = 1           {0.01 * E1:.3f} mg/m3",
             f"intake 2.0 ppm: product             {2 * enrichment(beta):.2f} ppm",
             f"clean intake {CO_CLEAN} ppm: product       {CO_CLEAN * enrichment(beta):.2f} ppm"]
    for t, P in ((-40, 7e5), (-20, 7e5)):
        y = p_ice_cc(T0C + t) / P * 1e6
        lines.append(f"dryer {t} C at 7 bar abs: {y:.1f} ppm; beta = 1 gives {y * E1:.0f} ppm; "
                     f"allowed beta {penetration(WATER_LIMIT / y):.3f}")
    save("b_balance", lines)
    L = sublimation_heat()
    lines = [f"heat of sublimation                {L / 1000:.2f} kJ/mol; L/R {L / R:.0f} K"]
    for P in (101325.0, 5e5):
        pw = WATER_LIMIT * 1e-6 * P
        lines.append(f"67 ppm at {P / 1e5:.3f} bar: p_w {pw:.2f} Pa; frost {frost_cc(pw) - T0C:.1f} C "
                     f"(IAPWS {frost(pw) - T0C:.2f} C)")
    p40, c40 = p_ice(T0C - 40), p_ice_cc(T0C - 40)
    lines += [f"ice at -40 C: {p40:.2f} Pa; Clausius-Clapeyron {c40:.2f} Pa",
              f"-40 C at 1 atm {c40 / PATM * 1e6:.0f} ppm; at 5 bar abs {c40 / 5e5 * 1e6:.1f} ppm",
              f"-46 C {p_ice(T0C - 46):.2f} Pa; CC {p_ice_cc(T0C - 46):.2f} Pa"]
    save("c_water", lines)
    lines_p = []
    room = 0.4 * 2339 / PATM * 1e6
    for x in (92.65, 92.7, 92.75):
        lam = (93.4 - x) / (93.4 - 100 * Y_OF)
        lines_p.append(f"O2 reading {x:.2f} %: leaked air {lam:.4f}; water 20 -> "
                       f"{(1 - lam) * 20 + lam * room:.1f} ppm")
    save("d_sample", [
        f"line 10 m x 4 mm: {math.pi / 4 * 16 * 10:.1f} mL",
        f"delay at 5 bar abs {line_delay(10, .004, .5, 5e5):.0f} s; at 1.05 bar abs "
        f"{line_delay(10, .004, .5, 1.05e5):.0f} s",
        f"room air 20 C, 40 % humidity       {room:.0f} ppm water",
        f"volumes to leave 5 ppm of it       {purge_volumes(room, 5):.2f}",
        *lines_p,
    ])
    lines = [f"u of one tube {u1:.3f} ppm; z {(5 - CO_READ) / u1:.3f}; risk {risk_of(CO_READ, u1):.4f}",
             f"acceptance limit, one tube         {A:.3f} ppm"]
    for n in (3, 10, 10**9):
        lines.append(f"mean of {n}: u {u_mean(n):.3f}; limit {acceptance(K95, u_mean(n)):.3f}")
    lines += [f"mean of 3 = 4.3: risk              {risk_of(4.3, u_mean(3)):.3f}",
              f"O2, u = 0.4: {acceptance_low(K95, .4, 90):.2f} to {96 - K95 * .4:.2f} %"]
    for mean in (4.2, 4.3):
        room_u = ((5 - mean) / K95)**2 - U_CAL**2
        lines.append(f"tubes for a mean of {mean}: u up to {(5 - mean) / K95:.4f}; " + (
            f"n at least {S_REP**2 / room_u:.2f}" if room_u > 0 else "no number is enough"))
    save("e_guard", lines)
    lines = ["  k     A      accepted out   rejected within"]
    rows = []
    for i in range(0, 61):
        k = i / 20
        bad, good = global_risks(acceptance(k, u1), u1)
        rows.append([k, 100 * bad, 100 * good])
        if i % 10 == 0:
            lines.append(f"{k:4.1f}  {acceptance(k, u1):5.2f}  {100 * bad:8.3f} %  {100 * good:8.2f} %")
    bad, good = global_risks(A, u1)
    lines.append(f"1.645 {A:.3f} {100 * bad:8.4f} % {100 * good:8.2f} %; all out {100 * Phi(-2):.2f} %")
    bad0, good0 = global_risks(5.0, u1)
    lines.append(f"no band: {1e4 * bad0:.1f} and {1e4 * good0:.1f} of 10000; band: {1e4 * bad:.1f} and "
                 f"{1e4 * good:.1f}; share of the out days {bad0 / Phi(-2):.3f}")
    lines.append(f"ratio of losses above which the band is cheaper: {(good - good0) / (bad0 - bad):.1f}")
    for a, b in ((5, 5.25), (5.25, 5.5), (5.5, 6), (6, 6.5)):
        g = Phi(b - 3) - Phi(a - 3)
        mid = (a + b) / 2
        lines.append(f"cell {a}-{b}: share {100 * g:.3f} %; k=0 {Phi((5 - mid) / u1):.4f}"
                     f" -> {100 * g * Phi((5 - mid) / u1):.3f}; k=1.645 {Phi((A - mid) / u1):.4f}"
                     f" -> {100 * g * Phi((A - mid) / u1):.4f}")
    for u in (0.3, 0.6):
        bad, good = global_risks(acceptance(K95, u), u)
        lines.append(f"u {u}: A {acceptance(K95, u):.2f}; accepted out {100 * bad:.3f} %; "
                     f"rejected within {100 * good:.1f} %")
    m, s = posterior(CO_READ, u1)
    lines.append(f"known days: posterior {m:.2f}, sd {s:.3f}, risk {Phi((m - 5) / s):.4f}")
    save("f_risks", lines)
    write_csv("ch39-risk.csv", ["k", "bad", "good"], rows)
    save("g_frequency", [
        *[f"{n} clean tests: share of days out of limits up to {100 * bad_share_bound(n):.1f} %; 3/n "
          f"{300 / n:.1f} %" for n in (10, 12, 30, 100, 300)],
        f"monthly, p 0.95, 24 h answer: {mean_undetected(720, .95, 24):.0f} h",
        f"daily, p 0.95, 1 h answer: {mean_undetected(24, .95, 1):.1f} h",
        f"every 1 min, p 0.95: {60 * mean_undetected(1 / 60, .95, 0):.2f} min",
        f"2 h event, one test in 720 h: {100 * .95 * 2 / 720:.2f} %",
        f"false alarm k=3: {Phi(-3):.5f}; per day {false_alarms(3, 1440):.2f}; three in a row, per year "
        f"{365 * false_alarms(3, 1440, 3):.4f}",
    ])
    pred = CO_CLEAN * enrichment(beta)
    save("h_flush", [
        f"tank content {tank_content():.2f} Nm3; time constant {60 * tank_content() / FLOW:.1f} min",
        f"4.2 -> 1.0 ppm with inlet {pred:.2f}: {60 * flush_time(4.2, pred, 1.0):.0f} min, "
        f"{math.log((4.2 - pred) / (1 - pred)):.2f} time constants",
    ])
    y35 = {t: p_ice_cc(T0C + t) / 4.5e5 * 1e6 for t in (-35, -31.7)}
    leak = (93.4 - 92.0) / (93.4 - 20.9476)
    save("x_exercises", [
        f"CO2 180 ppm: ratio {180 / CO2_AIR:.4f}, beta {penetration(180 / CO2_AIR):.4f}, "
        f"limit {CO2_LIMIT - K95 * 20:.0f}; recovery 0.5: "
        f"{CO2_AIR * enrichment(penetration(180 / CO2_AIR), psi=.5):.0f} ppm",
        f"4.5 bar abs: -35 C {p_ice_cc(T0C - 35):.1f} Pa {y35[-35]:.1f} ppm; -31.7 C "
        f"{p_ice_cc(T0C - 31.7):.1f} Pa {y35[-31.7]:.1f} ppm",
        f"clean tests for 5 %: {math.log(.05) / math.log(.95):.1f}; for 1 %: "
        f"{math.log(.05) / math.log(.99):.0f}",
        f"1 NO2 2 ppm at 20 C: {mass_conc(2, 46.006):.2f} mg/m3",
        f"2 oil 0.1 mg/m3 in the feed: beta up to {penetration(1.0):.3f}",
        f"3 recovery 0.6: {enrichment(1, psi=.6):.2f}",
        f"4 67 ppm at 8 bar abs: {67e-6 * 8e5:.1f} Pa, {frost_cc(67e-6 * 8e5) - T0C:.1f} C",
        f"5 leak {leak:.4f}; water {9234 * leak:.0f} ppm",
        f"6 k 2.326: A {5 - 2.326 * u1:.2f}; risk of 3.8 {risk_of(3.8, u1):.4f}",
        f"7 O2 90.5: {Phi(-.5 / .4):.3f}",
        f"8 seven tests at 5 %: {1 - .95**7:.3f}",
        f"9 share {4 / 168:.4f}; one test {.95 * 4 / 168:.4f}; twelve "
        f"{1 - (1 - .95 * 4 / 168)**12:.3f}",
    ])
    write_csv("ch39-frost.csv", ["t", "atm", "bar5", "bar7"],
              [[t, *(p_ice(T0C + t) / P * 1e6 for P in (PATM, 5e5, 7e5))] for t in
               [-70 + 0.5 * i for i in range(101)]])
    pdf = lambda x: math.exp(-0.5 * ((x - CO_READ) / u1)**2) / (u1 * math.sqrt(2 * math.pi))  # noqa: E731
    write_csv("ch39-bell.csv", ["x", "p"], [[x, pdf(x)] for x in [2 + 0.02 * i for i in range(251)]])
    write_csv("ch39-tail.csv", ["x", "p"], [[x, pdf(x)] for x in [5 + 0.02 * i for i in range(101)]])


if __name__ == "__main__":
    main()
