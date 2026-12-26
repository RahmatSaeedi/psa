"""Chapter 38: every number of commissioning and of the performance test.

    python companion/ch38/commissioning.py

Checks without a failure, alarm and reserve times, steady state, length of
the record, uncertainty of recovery and of specific energy, correction to the
contract conditions, decision near a limit; at the end the acceptance limits
of one train of the project (companion/design). The sample plant is invented.
Flows are dry, in Nm3/h; pressures absolute, in kPa unless a name says bar.
The simulator runs are in startup38.py and sensitivity38.py; this program only
reads their CSV files.
"""
from __future__ import annotations

import csv
import math
import os
import sys
from statistics import NormalDist

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read, write_output        # noqa: E402

R = constant("gas_constant")
Y_AIR = constant("air_oxygen")
PN, TN = 101.325, 273.15
KAPPA = 0.4 / 1.4
PHI = NormalDist()
K95 = 1.645
DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams",
                    "data")

# ---- the sample plant (all invented, A-ledger) --------------------------
LIMIT_FLOW, LIMIT_ENERGY = 42.0, 1.35          # Nm3/h at 93 %; kWh/Nm3
REF = dict(T=313.15, P=90.0, pw=1.3, y=0.93, Tb=35.0)   # contract conditions
P_OUT = 800.0                                  # compressor outlet, kPa abs
DAY1 = dict(T=285.15, P=90.6, pw=0.8, y=0.934, Tb=22.0, flow=44.8, power=54.6,
            feed=482.0, yw=0.1320)
DAY2 = dict(T=307.15, P=90.1, pw=1.1, y=0.931, Tb=33.0, flow=43.5, power=54.4)
U_FLOW = 0.025 / math.sqrt(3)                  # limit 2.5 % of reading
U_FEED = 0.035 / math.sqrt(3)                  # limit 3.5 % of reading
U_REFMETER = 0.005                             # calibrated meter, day 2
U_Y, U_YW, U_Y2 = 0.0035, 0.0020, 0.0015        # mole fraction
U_T = 0.3                                      # K, inlet air
U_POWER = math.hypot(0.01, 0.005) / math.sqrt(3)   # meter 1 %, CT 0.5 %
PRESSURE = dict(limit=5.0, read=5.21, error=0.10)  # delivery, bar gauge
SPREAD, THETA = 0.015, 12.0                    # flow record: s, min
HOURS1, HOURS2 = 24.0, 6.0


# ---- checks without a failure -------------------------------------------
def p_upper(n, alpha=0.05):
    """Largest failure chance per trial still possible after n successes."""
    return 1 - alpha**(1 / n)


def trials(p, alpha=0.05):
    return math.ceil(math.log(alpha) / math.log(1 - p))


def mtbf_lower(hours, alpha=0.05):
    """Smallest mean time between failures left by a run without failure."""
    return -hours / math.log(alpha)


# ---- a closed volume that feeds the hospital ----------------------------
def reserve_minutes(volume, p1, p2, flow, celsius):
    """m3, bar, bar, Nm3/h, C."""
    return volume * (p1 - p2) * 100 / PN * TN / (celsius + 273.15) / flow * 60


def reserve_no_heat(p1, p2, gamma=1.4):
    """Time of the reserve without any heat from the wall / isothermal time.

    The gas that stays expands isentropically: moles left go as P^(1/gamma).
    """
    return (1 - (p2 / p1)**(1 / gamma)) / (1 - p2 / p1)


def tank_time_hot(minutes, celsius, hot):
    """Time of the same emptying at another start temperature: t ~ 1/T."""
    return minutes * (celsius + TN) / (hot + TN)


def pressure_dip(volume, flow, seconds, celsius):
    """bar lost while `volume` (m3) alone carries `flow` (Nm3/h)."""
    return flow * seconds / 3600 * PN / 100 * (celsius + 273.15) / TN / volume


def alarm_delay(dead, tau, start, gas, setting):
    return dead + tau * math.log((start - gas) / (setting - gas))


# ---- steady state -------------------------------------------------------
def final_value(y1, y2, y3):
    """End of one exponential from three readings at equal intervals."""
    return (y1 * y3 - y2 * y2) / (y1 + y3 - 2 * y2)


def time_constant(y1, y2, y3, step):
    return step / math.log((y2 - y1) / (y3 - y2))


def wait(tau, gap, allowed):
    return tau * math.log(gap / allowed)


# ---- length of the record -----------------------------------------------
def u_mean(spread, theta, length):
    """Standard uncertainty of the mean; theta and length in one unit."""
    x = length / theta
    return spread * math.sqrt(2 / x * (1 - (1 - math.exp(-x)) / x))


def record_length(spread, theta, target):
    return 2 * theta * (spread / target)**2


# [start: test]
def recovery_flows(d):
    return d["y"] * d["flow"] / (Y_AIR * d["feed"])


def recovery_fractions(d):
    y, w = d["y"], d["yw"]
    return y * (Y_AIR - w) / (Y_AIR * (y - w))


def correction(d, slope_t, slope_y, ref=REF):
    """Factors (air, recovery, purity) from the test to the contract."""
    air = (ref["P"] - ref["pw"]) / (d["P"] - d["pw"]) * d["T"] / ref["T"]
    rec = 1 + slope_t * (ref["Tb"] - d["Tb"])
    pur = 1 + slope_y * (ref["y"] - d["y"]) * 100
    return air, rec, pur


def power_factor(d, ref=REF, p_out=P_OUT):
    """Shaft power, constant intake volume: P1 (r^kappa - 1) / the same."""
    f = lambda p: p * ((p_out / p)**KAPPA - 1)
    return f(ref["P"]) / f(d["P"])
# [end: test]


def u_recovery_flows(psi, u_flow=U_FLOW, u_feed=U_FEED, y=0.934):
    return psi * math.sqrt(u_flow**2 + u_feed**2 + (U_Y / y)**2)


def u_recovery_fractions(d):
    y, w = d["y"], d["yw"]
    c_w = -y * (y - Y_AIR) / (Y_AIR * (y - w)**2)
    c_y = -w * (Y_AIR - w) / (Y_AIR * (y - w)**2)
    return math.hypot(c_w * U_YW, c_y * U_Y), c_w, c_y


def weighted(x1, u1, x2, u2):
    w1, w2 = u1**-2, u2**-2
    return (w1 * x1 + w2 * x2) / (w1 + w2), (w1 + w2)**-0.5


def budget(d, slope_t, slope_y, u_flow, u_y, hours, ref=REF):
    """Relative standard uncertainties of the corrected flow, by cause."""
    return dict(
        meter=u_flow,
        purity=abs(slope_y) * 100 * u_y,
        spread=u_mean(SPREAD, THETA / 60, hours),
        inlet=U_T / d["T"],
        recovery=abs(slope_t * (ref["Tb"] - d["Tb"])) / math.sqrt(3),
        slope=0.5 * abs(slope_y * (ref["y"] - d["y"])) * 100 / math.sqrt(3))


def corrected(d, u_flow, u_y, hours, u_power=U_POWER):
    """(flow, u, energy, u, factors, budget) at the contract conditions."""
    st, sy = slopes()
    c = correction(d, st, sy)
    b = budget(d, st, sy, u_flow, u_y, hours)
    rel = math.sqrt(sum(x * x for x in b.values()))
    v = d["flow"] * math.prod(c)
    e = d["power"] * power_factor(d) / v
    return v, v * rel, e, e * math.hypot(rel, u_power), c, b


# ---- decision -----------------------------------------------------------
def chance_meets(x, u, limit):
    return PHI.cdf((x - limit) / u)


def decide(x, u, limit, k=K95):
    if x - k * u >= limit:
        return "accept"
    return "reject" if x + k * u < limit else "undecided"


def chance_accept(true, u, limit, k=K95):
    return PHI.cdf((true - limit) / u - k)


def risk_with_repeats(k, tests):
    """Chance that a plant exactly at the limit is accepted at last, if an
    undecided test may be repeated until `tests` tests are done."""
    one = PHI.cdf(-k)
    between = 1 - 2 * one
    return one * sum(between**i for i in range(tests))


def corrected_with_lag(d, u_flow, u_y, hours, lag):
    """(flow, u) if the beds may still be `lag` kelvin from their final
    temperature: slope x lag enters as a limit of error."""
    v, u = corrected(d, u_flow, u_y, hours)[:2]
    return v, math.hypot(u, v * slopes()[0] * lag / math.sqrt(3))


# ---- simulator results --------------------------------------------------
def table(name):
    with open(os.path.join(HERE, "expected", name), encoding="utf-8") as fh:
        return [{k: float(v) for k, v in r.items()}
                for r in csv.DictReader(fh)]


def slopes():
    """(recovery per K, product per point of purity), both relative."""
    s = table("sensitivity.csv")
    get = {(r["T"], round(r["y"], 3)): r for r in s}
    a, b = get[15, .93], get[45, .93]
    lo, hi = get[25, .92], get[25, .94]
    mid = get[25, .93]
    return (math.log(b["recovery"] / a["recovery"]) / 30,
            (hi["product"] - lo["product"]) / 2 / mid["product"])


# ---- output -------------------------------------------------------------
def plot_data(name, head, rows):
    with open(os.path.join(DATA, f"ch38-{name}.csv"), "w", encoding="utf-8",
              newline="\n") as fh:
        out = csv.writer(fh, lineterminator="\n")
        out.writerow(head)
        out.writerows([[f"{x:.6g}" for x in r] for r in rows])


def lesson_b():
    delay = alarm_delay(6, 8, 93.4, 85, 90)
    a = reserve_minutes(3, 7.0, 4.5, 30, 25)
    b = reserve_minutes(3, 7.0, 4.5, 40, 25)
    write_output(__file__, "b_checks", [
        f"alarm expected after {delay:.1f} s",
        f"reserve at 30 and 40 Nm3/h: {a:.1f} and {b:.1f} min",
        f"return of the product: {20 / 60 + 2 + 8:.2f} min",
        f"without heat from the wall: factor {reserve_no_heat(7, 4.5):.3f}"
        f" = {1 - (4.5 / 7)**(1 / 1.4):.3f}/{1 - 4.5 / 7:.3f},"
        f" {a * reserve_no_heat(7, 4.5):.1f} min",
        f"dip of a 0.8 m3 pipeline, 30 Nm3/h, 4 s:"
        f" {pressure_dip(0.8, 30, 4, 25):.3f} bar"])
    plot_data("power", ["t", "p30", "p40"],
              [(t / 4, 7 - 2.5 * t / 4 / a, 7 - 2.5 * t / 4 / b)
               for t in range(61)])


def lesson_c():
    goal = read("design", "train_mtbf")
    write_output(__file__, "c_nofailure", [
        "n successes: largest failure chance left (95 %)"]
        + [f"  {n:4d}  {100 * p_upper(n):5.1f} %   3/n {300 / n:5.1f} %"
           for n in (3, 5, 10, 20, 30, 59, 299)]
        + [f"trials for 10, 5 and 1 %: {trials(.1)}, {trials(.05)},"
           f" {trials(.01)}",
           f"MTBF left by 24, 72, 3000 h: {mtbf_lower(24):.1f},"
           f" {mtbf_lower(72):.1f}, {mtbf_lower(3000):.0f} h",
           f"run for the project MTBF of {goal:.0f} h:"
           f" {-goal * math.log(.05):.0f} h"])
    plot_data("nofailure", ["n", "p95"],
              [(n, 100 * p_upper(n)) for n in range(1, 61)])


def at(rows, hour, key):
    """Linear between two rows of the start-up record."""
    for a, b in zip(rows, rows[1:]):
        if a["h"] <= hour <= b["h"]:
            x = (hour - a["h"]) / (b["h"] - a["h"])
            return a[key] + x * (b[key] - a[key])
    return rows[-1][key]


def lesson_e():
    lines = ["  h   spread %  with meter %  with reference meter %"]
    rows = []
    for h in (1, 3, 6, 12, 24, 72):
        s = u_mean(SPREAD, THETA / 60, h)
        lines.append(f"{h:4d} {100 * s:8.2f} {100 * math.hypot(s, U_FLOW):10.2f}"
                     f" {100 * math.hypot(s, U_REFMETER):14.2f}")
    for i in range(61):
        h = 0.5 * (200)**(i / 60)
        s = u_mean(SPREAD, THETA / 60, h)
        rows.append((h, 100 * math.hypot(s, U_FLOW),
                     100 * math.hypot(s, U_REFMETER), 100 * s))
    lines.append(f"length for 0.2 %:"
                 f" {record_length(SPREAD, THETA, .002) / 60:.1f} h")
    write_output(__file__, "e_record", lines)
    plot_data("record", ["h", "plant", "better", "spread"], rows)


def lesson_f():
    d = DAY1
    p1, p2 = recovery_flows(d), recovery_fractions(d)
    u1 = u_recovery_flows(p1)
    u2, cw, cy = u_recovery_fractions(d)
    m, um = weighted(p1, u1, p2, u2)
    shift = .04 * p1 / math.hypot(u1, u2)
    write_output(__file__, "f_recovery", [
        f"from flows      {p1:.4f}  u {u1:.4f} ({100 * u1 / p1:.2f} %)",
        f"from fractions  {p2:.4f}  u {u2:.4f}  slopes {cw:.2f} {cy:.3f}",
        f"difference      {p1 - p2:.4f}  u {math.hypot(u1, u2):.4f}"
        f"  ratio {abs(p1 - p2) / math.hypot(u1, u2):.2f}",
        f"weighted mean   {m:.4f}  u {um:.4f}",
        "product flowmeter 4 % low:"
        f" psi_1 {.96 * p1:.4f}, ratio"
        f" {(p2 - .96 * p1) / math.hypot(.96 * u1, u2):.2f},"
        f" shift alone {shift:.2f}",
        "  chance to pass 2 if the difference is random:"
        f" {100 * (1 - PHI.cdf(2 - shift) + PHI.cdf(-2 - shift)):.0f} %"])
    plot_data("recovery", ["n", "x", "u2"],
              [(3, p1, 2 * u1), (2, p2, 2 * u2), (1, m, 2 * um)])


def lesson_g():
    import random
    d = DAY1
    e = d["power"] / d["flow"]
    ue = math.hypot(U_POWER, U_FLOW)
    write_output(__file__, "g_energy", [
        f"specific energy {e:.3f} kWh/Nm3, u {100 * ue:.2f} % = {e * ue:.3f}",
        f"power {100 * U_POWER:.2f} %, flow {100 * U_FLOW:.2f} %,"
        f" share of the flowmeter {100 * (U_FLOW / ue)**2:.0f} %",
        f"correlation of flow and energy {-U_FLOW / ue:.2f}"])
    rng = random.Random(38)
    rows = []
    for _ in range(1000):
        f = d["flow"] * (1 + rng.gauss(0, U_FLOW))
        rows.append((f, d["power"] * (1 + rng.gauss(0, U_POWER)) / f))
    plot_data("shared", ["flow", "e"], rows)


def lesson_h():
    st, sy = slopes()
    lines = [f"recovery {100 * st:+.3f} % per K of the feed (simulator)",
             f"product  {100 * sy:+.2f} % per point of purity (simulator)"]
    for name, d, um, uy, h in (("day 1", DAY1, U_FLOW, U_Y, HOURS1),
                               ("day 2", DAY2, U_REFMETER, U_Y2, HOURS2)):
        v, u, e, ue, c, b = corrected(d, um, uy, h)
        lines += [f"{name}: read {d['flow']} Nm3/h; factors"
                  f" {c[0]:.4f} {c[1]:.4f} {c[2]:.4f} = {math.prod(c):.4f}",
                  "  %: " + ", ".join(f"{k} {100 * x:.2f}"
                                    for k, x in list(b.items())[:3]),
                  "     " + ", ".join(f"{k} {100 * x:.2f}"
                                      for k, x in list(b.items())[3:]),
                  f"  flow   {v:.2f}  u {u:.2f} ({100 * u / v:.2f} %)",
                  f"  energy {e:.3f}  u {ue:.3f}; power factor"
                  f" {power_factor(d):.4f}, read {d['power'] / d['flow']:.3f}"]
    v1, u1 = corrected(DAY1, U_FLOW, U_Y, HOURS1)[:2]
    c = correction(DAY1, st, sy)
    lines.append(f"steps of day 1: {DAY1['flow']:.1f}"
                 f" {DAY1['flow'] * c[0]:.2f}"
                 f" {DAY1['flow'] * c[0] * c[1]:.2f} {v1:.2f}")
    # what the slope of purity contains, and what the budget leaves out
    s = {(r["T"], round(r["y"], 3)): r for r in table("sensitivity.csv")}
    rel = lambda key: (math.log(s[25, .94][key] / s[25, .92][key]) / 2 * 100)
    gain = lambda a, b: 100 * math.log(s[b, .93]["recovery"]
                                       / s[a, .93]["recovery"])
    lines += [f"slope of purity, % per point: purity {-100 / 93:.2f},"
              f" recovery {rel('recovery'):.2f}, air {rel('feed'):.2f}",
              f"recovery gained: 25-35 C {gain(25, 35):.2f} %,"
              f" 35-45 C {gain(35, 45):.2f} %"]
    full, less = table("air.csv")
    lines.append(f"10 % less air at 35 C: feed {less['feed'] / full['feed']:.3f},"
                 f" recovery {full['recovery']:.4f} -> {less['recovery']:.4f}"
                 f" ({100 * (less['recovery'] / full['recovery'] - 1):+.2f} %)")
    pd = 90.1 - 1.1
    ps = 0.61094 * math.exp(17.625 * 34 / (34 + 243.04))
    v2, u2 = corrected(DAY2, U_REFMETER, U_Y2, HOURS2)[:2]
    all_in = math.hypot(u2 / v2, .1 / pd / 3**.5, .03 * ps / pd / 3**.5)
    lines += [f"left out, day 2: 0.1 kPa {10 / pd:.2f} %; 3 points of"
              f" humidity {.03 * ps:.2f} kPa,",
              f"  {3 * ps / pd:.2f} %; with both the total is"
              f" {100 * all_in:.2f} %"]
    c1 = math.prod(correction(DAY1, st, sy))
    soft = power_factor(DAY1, p_out=P_OUT)
    w = lambda p, q: p * ((q / p)**KAPPA - 1)
    fall = w(REF["P"], .9 * P_OUT) / w(DAY1["P"], P_OUT)
    lines.append(f"outlet 10 % lower on the hot day: power"
                 f" {fall:.3f} (held {soft:.4f}), energy"
                 f" {DAY1['power'] / DAY1['flow'] * fall / c1:.3f}")
    write_output(__file__, "h_correction", lines)
    rows = []
    for t in range(5, 46):
        T = t + TN
        rows.append((t, 100 * 285.15 / T, 100 * T / 285.15, 100))
    plot_data("power-heat", ["T", "moles", "work", "power"], rows)
    f = DAY1["flow"]
    plot_data("correction", ["n", "v"], [(1, f), (2, f * c[0]),
              (3, f * c[0] * c[1]), (4, v1)])


def lesson_i():
    lines = []
    res = []
    for name, d, um, uy, h in (("day 1", DAY1, U_FLOW, U_Y, HOURS1),
                               ("day 2", DAY2, U_REFMETER, U_Y2, HOURS2)):
        v, u, e, ue, _, _ = corrected(d, um, uy, h)
        res.append((v, u))
        lines += [f"{name} flow {v:.2f} u {u:.2f}: {v - K95 * u:.2f} to"
                  f" {v + K95 * u:.2f}, chance of meeting"
                  f" {100 * chance_meets(v, u, LIMIT_FLOW):.1f} %,"
                  f" {decide(v, u, LIMIT_FLOW)}",
                  f"  energy {e:.3f} u {ue:.3f}: upper {e + K95 * ue:.3f},"
                  f" {'accept' if e + K95 * ue <= LIMIT_ENERGY else 'no'}",
                  f"  acceptance limit {LIMIT_FLOW + K95 * u:.2f};"
                  f" flow for 90 %: {LIMIT_FLOW + (K95 + 1.282) * u:.2f}"]
    (v1, u1), (v2, u2) = res
    m, um = weighted(v1, u1, v2, u2)
    lines += [f"difference {v2 - v1:.2f}, u {math.hypot(u1, u2):.2f}, ratio"
              f" {abs(v2 - v1) / math.hypot(u1, u2):.2f}",
              f"weighted {m:.2f} u {um:.2f}",
              f"u needed to accept day 1: {(v1 - LIMIT_FLOW) / K95:.2f}"]
    for t in (42.0, 43.0, 44.0, 45.0):
        lines.append(f"true {t}: chance of acceptance"
                     f" {100 * chance_accept(t, u1, LIMIT_FLOW):.0f} and"
                     f" {100 * chance_accept(t, u2, LIMIT_FLOW):.0f} %")
    v, s = corrected_with_lag(DAY2, U_REFMETER, U_Y2, HOURS2, 4.0)
    lines.append(f"beds still 4 K away on day 2: u {s:.2f}, lower bound"
                 f" {v - K95 * s:.2f}")
    lines.append(f"plant at the limit, one repeat: accepted"
                 f" {100 * risk_with_repeats(K95, 2):.1f} % with k 1.645,"
                 f" {100 * risk_with_repeats(1.96, 2):.1f} % with 1.96")
    lines.append(f"  day 2, lower bound with 1.96: {v2 - 1.96 * u2:.2f}")
    lines.append(f"purity as its own clause: {93.1 - K95 * .15:.2f}; reading"
                 f" needed {93 + K95 * .15:.2f}; chance"
                 f" {100 * chance_meets(93.1, .15, 93):.0f} %")
    up = PRESSURE["error"] / math.sqrt(3)
    lines.append(f"delivery pressure {PRESSURE['read']} bar g, u {up:.3f}:"
                 f" lower bound {PRESSURE['read'] - K95 * up:.1f}, limit"
                 f" {PRESSURE['limit']}")
    write_output(__file__, "i_decision", lines)
    plot_data("decision", ["n", "x", "k"], [(2, v1, K95 * u1),
                                            (1, v2, K95 * u2)])
    plot_data("oc", ["v", "poor", "good"],
              [(v / 10, 100 * chance_accept(v / 10, u1, LIMIT_FLOW),
                100 * chance_accept(v / 10, u2, LIMIT_FLOW))
               for v in range(400, 481)])


def lesson_d():
    # tank of the sample plant: 3 m3, 7 bar, 25 C, 44.8 Nm3/h
    tau = 3 * 700 / PN * TN / 298.15 / DAY1["flow"] * 60
    y = [90.00, 91.85, 92.69]
    heat = 1515 * 1172.0                       # J/(K m2), beds of the simulator
    rows = table("startup.csv")
    made = 2.06                                # mol/(s m2), startup38.FLOW
    fed = made * rows[-1]["made"] / (rows[-1]["recovery"] * Y_AIR)
    slow, fast = (heat / (n * 29.1) / 3600 for n in (made, fed))
    top = max(rows, key=lambda r: r["made"])
    hot = max(rows, key=lambda r: r["T"])
    last = rows[-1]
    late = [max(r["h"] for r in rows if abs(r["made"] - last["made"]) > d)
            for d in (.001, .0005)]
    along = table("profile.csv")
    pick = [min(along, key=lambda r: abs(r["h"] - h)) for h in (1, 4, 8, 12)]
    cells = [f"c{i + 1}" for i in range(20)]
    cool = [sum(r[c] < 25 for c in cells) * 5 for r in pick]
    write_output(__file__, "d_steady", [
        f"tank clock {tau:.1f} min; 3.4 points to 0.05:"
        f" {wait(tau, 3.4, .05):.0f} min",
        f"three readings {y}: end {final_value(*y):.2f},"
        f" time constant {time_constant(*y, 20):.1f} min",
        f"rounded to 0.1: end {final_value(90.0, 91.9, 92.7):.2f}",
        f"bed clock, all feed {fast:.1f} h, net product {slow:.1f} h"
        f" ({fast * 3600:.0f} and {slow * 3600:.0f} s)",
        f"  feed of the start-up run: {fed:.1f} mol/(s m2)",
        "start-up: purity at 1, 2, 6, 9 h:"
        + "".join(f" {100 * at(rows, h, 'made'):.2f}" for h in (1, 2, 6, 9)),
        "  end from the hours 1, 2, 3:"
        f" {100 * final_value(*(at(rows, h, 'made') for h in (1, 2, 3))):.1f}",
        f"  highest {100 * top['made']:.2f} % at {top['h']:.1f} h,"
        f" bed {top['T']:.1f} C",
        f"  hottest bed {hot['T']:.1f} C at {hot['h']:.1f} h",
        f"  after {last['h']:.1f} h: {100 * last['made']:.2f} %,"
        f" bed {last['T']:.1f} C, recovery {100 * last['recovery']:.1f} %",
        f"  last time off by 0.1 and 0.05 point: {late[0]:.1f},"
        f" {late[1]:.1f} h",
        "bed below 25 C at" + ",".join(
            f" {r['h']:.0f} h: {c:.0f} %" for r, c in zip(pick, cool)),
        "hottest cell then (C):"
        + ",".join(f" {max(r[c] for c in cells):.0f}" for r in pick)])
    plot_data("profile", ["x", "h1", "h4", "h8", "h12"],
              [(1.2 * (i + .5) / 20, *(r[c] for r in pick))
               for i, c in enumerate(cells)])
    plot_data("steady", ["h", "y", "T"],
              [(r["h"], 100 * r["made"], r["T"]) for r in rows[8::6]])


# factory test at sea level, contract at 1800 m (example 1)
FACTORY = dict(T=298.15, P=101.3, pw=1.9, y=0.93, Tb=30.0, flow=60.0,
               power=66.0)
SITE = dict(T=308.15, P=81.5, pw=1.0, y=0.93, Tb=35.0)


def examples():
    st, sy = slopes()
    c = correction(FACTORY, st, sy, SITE)
    v = FACTORY["flow"] * math.prod(c)
    w = power_factor(FACTORY, SITE)
    n = trials(0.10)
    # example 2: 90 kW meter 0.5 %, CT 0.5 %, reference flowmeter
    up = math.hypot(.005, .005) / math.sqrt(3)
    ue = math.hypot(up, U_REFMETER)
    e = 71.5 / 54.6
    worst = (1.35 - e) / K95 / e
    write_output(__file__, "m_examples", [
        f"1: factors {c[0]:.4f} {c[1]:.4f}; flow {v:.1f} Nm3/h",
        f"   power factor {w:.4f}; energy {66 / 60:.3f} ->"
        f" {66 * w / v:.3f} kWh/Nm3",
        f"2: e {e:.4f}, u(power) {100 * up:.2f} %, u(e) {100 * ue:.2f} %"
        f" = {e * ue:.4f}",
        f"   upper {e + K95 * e * ue:.3f}, limit 1.35; largest u(e)"
        f" {100 * worst:.2f} %, of the flowmeter"
        f" {100 * math.sqrt(worst**2 - up**2):.2f} %",
        f"3: trials for 10 %: {n}; length for 0.3 % with s 2 %, theta 8 min:"
        f" {record_length(.02, 8, .003) / 60:.1f} h",
        f"   total u with a 1 % meter: {math.hypot(1, .3):.2f} %"])


def exercises():
    st, sy = slopes()
    a = weighted(0.402, 0.012, 0.424, 0.009)
    d = dict(DAY1, T=293.15, P=90.0, pw=1.0, Tb=26.0, y=0.925)
    c = correction(d, st, sy)
    write_output(__file__, "z_exercises", [
        f"alarm: {alarm_delay(4, 10, 93, 80, 90):.1f} s",
        f"reserve: {reserve_minutes(2, 8, 5, 25, 30):.1f} min",
        f"trials for 2 %: {trials(.02)}; p after 15: {100 * p_upper(15):.0f} %",
        f"end value of 91.0 92.2 92.8: {final_value(91.0, 92.2, 92.8):.1f}"
        f" and {time_constant(91.0, 92.2, 92.8, 30):.0f} min",
        f"  then {wait(time_constant(91.0, 92.2, 92.8, 30), .6, .05):.0f}"
        " min to 0.05",
        f"length: {record_length(.01, 15, .01 / 3) / 60:.1f} h",
        f"two recoveries: ratio"
        f" {.022 / math.hypot(.012, .009):.2f}, mean {a[0]:.3f} u {a[1]:.4f}",
        f"correction: {c[0]:.4f} {c[1]:.4f} {c[2]:.4f}"
        f" x 46 = {46 * math.prod(c):.1f}",
        f"decision 41.2 u 0.4 limit 42: upper {41.2 + K95 * .4:.2f}"
        f" {decide(41.2, .4, 42)}",
        f"decision 41.6 u 0.4: upper {41.6 + K95 * .4:.2f}"
        f" {decide(41.6, .4, 42)}",
        f"needed flow for u 0.6: {42 + (K95 + 1.282) * .6:.2f}",
        f"dip 0.5 m3, 60 Nm3/h, 10 s, 20 C:"
        f" {pressure_dip(.5, 60, 10, 20):.2f} bar",
        f"MTBF after 200 h: {mtbf_lower(200):.0f} h",
        f"u of e psi / y: {100 * math.hypot(U_POWER, U_FEED):.2f} %"])


def project():
    """What the acceptance test has to show for one train of the project."""
    f, cap, y = (read("design", k) for k in ("feed_flow", "train_capacity",
                                             "product_purity"))
    psi, low = read("design", "recovery_design"), read("design",
                                                       "rule_feed_air_recovery")
    peak = read("design", "demand_design_peak")
    flow = lambda r: Y_AIR * f * r / y
    u = 0.01 * cap                                  # an accurate second test
    volume, p1, p2, back = (read("design", k) for k in (
        "oxygen_tank_volume", "oxygen_tank_start",
        "oxygen_tank_pressure_needed", "plant_restart_time"))
    hot = read("design", "site_herat_temperature_hot")
    warm = reserve_minutes(volume, p1, p2, peak, hot)
    write_output(__file__, "p_project", [
        f"feed {f:.1f} Nm3/h; flow at recovery {psi}: {flow(psi):.1f}, at"
        f" {low:.3f}: {flow(low):.1f}; peak {peak:.2f}",
        f"recovery that covers the peak: {peak * y / (Y_AIR * f):.3f}",
        f"acceptance limit with u 1 % ({u:.2f}): {cap + K95 * u:.2f}",
        f"true flow for 90 %: {cap + (K95 + 1.282) * u:.1f}, recovery"
        f" {(cap + (K95 + 1.282) * u) * y / (Y_AIR * f):.3f}",
        f"with u 3 %: limit {cap * (1 + K95 * .03):.1f}, true flow for 90 %"
        f" {cap * (1 + (K95 + 1.282) * .03):.1f}",
        f"grid cut: tank {volume} m3, {p1} to {p2:.2f} bar, {hot:.0f} C:"
        f" {warm:.1f} min",
        f"  no heat from the wall: factor {reserve_no_heat(p1, p2):.2f},"
        f" {warm * reserve_no_heat(p1, p2):.1f} min; with wall heat (ch26)"
        f" {read('design', 'oxygen_tank_time_cooling'):.1f}",
        f"  restart {back} min needs {peak * back / 60:.2f} Nm3; tank gives"
        f" {read('design', 'oxygen_tank_gas'):.2f}",
        f"  tank test of 16.0 min at 20 C, taken to {hot:.0f} C:"
        f" {tank_time_hot(16.0, 20, hot):.1f} min"])


def share():
    st, sy = slopes()
    v, u, e, ue, _, _ = corrected(DAY2, U_REFMETER, U_Y2, HOURS2)
    src = "companion/ch38/commissioning.py"
    item = lambda value, unit, note: dict(value=value, unit=unit, note=note,
                                          tag="computed", source=src,
                                          retrieved="2026-12-25")
    publish("ch38", dict(
        recovery_slope=item(round(st, 5), "1/K",
                            "relative change of recovery per K of feed"),
        product_slope=item(round(sy, 4), "1/point",
                           "relative change of flow per point of purity"),
        settling_hours=item(12, "h", "cold start to steady state, simulator"),
        accepted_flow=item(round(v, 2), "Nm3/h",
                           "sample plant, contract conditions, second test"),
        accepted_energy=item(round(e, 3), "kWh/Nm3",
                             "sample plant, contract conditions, second"
                             " test")))


def main():
    for job in (lesson_b, lesson_c, lesson_d, lesson_e, lesson_f, lesson_g,
                lesson_h, lesson_i, examples, exercises, project, share):
        job()


if __name__ == "__main__":
    main()
