"""Chapter 23: capacity, redundancy, availability and backup of the hospital plant.

    python companion/ch23/backup23.py

Every relation of the lessons is one short function. Failure rates and repair times are
ASSUMED for teaching (ledger); generator figures: Marqusee and Jenket 2020.
Times in hours, rates in 1/hour inside the functions, 1/year in the tables.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read, write_output  # noqa: E402
from design import demand as D  # noqa: E402
from design import process as P  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
# decisions and inputs of the running project (companion/design/process.py)
YEAR = float(P.HOURS)                             # hours in a year
LINE, LINES = P.CAPACITY, P.TRAINS                # Nm3/h of one line at the end of its life
UP, DOWN, BETA, PLANNED = P.MTBF, P.MTTR, P.COMMON, P.PLANNED
STOCK, DAY, OUT = P.BACKUP_VOLUME, P.DECIDE + P.DELIVER + P.DELAY, P.DECIDE + P.DELIVER
# assumed in this chapter: which parts make up MTBF 2000 h and MTTR 48 h.
# name, failures per 8760 running hours, mean time to repair (h)
BLOCKS = [("compressor and cooling", 1.5, 72.0), ("dryer and filters", 0.8, 30.0),
          ("cycle valves and control", 2.0, 18.0), ("vessels and zeolite", 0.08, 528.0)]
SERVICE = 20.0                                    # h, one planned service (five a year)
OUTAGE = 4.38                                     # h, mean grid cut (assumed)
GOOD, POOR = (0.0013, 1662.0), (0.0165, 61.0)     # generator: P(no start), mean hours to failure
KAPPA = 1.645
LATE = 0.05                                       # chance that the cylinders need more than DAY hours
RESTART = 0.25                                    # h, from a grid cut to accepted product (assumed); the
                                                  # design publishes it from here as plant_restart_time
HIDDEN = 0.05                                     # 1/year, hidden failure of the changeover (assumed)
OUTBREAK = D.OUTBREAK_DAYS * 24.0                 # h
RELATIVE = 0.217                                  # demand and capacity together, chapter 22


# [start: markov]
def availability(up, down):
    """Long-run share of time in the working state."""
    return up / (up + down)


def transient(t, lam, r, a0=1.0):
    """A(t) of one repairable item: failure rate lam, repair rate r."""
    end = r / (lam + r)
    return end + (a0 - end) * math.exp(-(lam + r) * t)


def at_least(k, n, a):
    """Chance that at least k of n independent equal lines work."""
    return sum(math.comb(n, j) * a**j * (1 - a)**(n - j) for j in range(k, n + 1))
# [end: markov]


def line_hours(blocks=BLOCKS):
    """Failures per year and repair hours per year of one line."""
    return sum(f for _, f, _ in blocks), sum(f * t for _, f, t in blocks)


def two_lines(lam, r, beta=0.0, crews=2):
    """Markov model, 0, 1 or 2 lines down; exact long-run probabilities. A pair that
    failed by one cause leaves state 2 line by line."""
    ratio1 = ((2 - beta) * lam) / r                      # cut between 0 and the rest
    ratio2 = (ratio1 * lam + beta * lam) / (crews * r)   # cut between 2 and the rest
    s = 1 + ratio1 + ratio2
    return 1 / s, ratio1 / s, ratio2 / s


# [start: power]
def no_power(p_start, run, outage=OUTAGE):
    """Share of a grid cut without any power: the generator does not start, or
    starts and fails before the grid is back (both times exponential)."""
    return p_start + (1 - p_start) * outage / (outage + run)


def stops(beta=BETA, slow=1.0, often=1.0, serve=P.GENERATOR_FAILS, grid=P.GRID_OUT,
          planned=PLANNED):
    """Causes that stop both lines: (name, times per year, mean hours). The hours are
    the four terms of the design; the mean hours divide them into stops."""
    mttr = slow * DOWN
    u1 = mttr / (UP / often + mttr)
    mix = 1 / (1 / mttr + 1 / SERVICE)       # shorter of repair and service
    double = ((1 - beta) * u1)**2 * YEAR                 # h/year
    out = [("two separate failures", double / (mttr / 2), mttr / 2),
           ("failure during a service", 2 * planned * u1 / mix, mix)]
    out += [("common: " + n, beta * often * f * (1 - u1), slow * t)
            for n, f, t in BLOCKS]
    return out + [("grid and generator", grid * serve * YEAR / OUTAGE, OUTAGE)]


def longer(t, causes):
    """How many times a year the plant stops for more than t hours."""
    return sum(f * math.exp(-t / m) for _, f, m in causes)
# [end: power]


# [start: changeover]
def gaps(calls, test, fail=HIDDEN):
    """Times a year that the backup is needed and stays shut. The hidden
    failure (fail, 1/year) is found by the next test or by the next call;
    calls = times a year that the backup is needed, test = years between two tests."""
    x = calls * test
    return fail * (1 - (1 - math.exp(-x)) / x)
# [end: changeover]


def tank_share(gas):
    """Share of the hours of the design day whose flow during one restart is more
    than `gas` (Nm3), the usable gas of the product tank."""
    flows = day()[0]
    return sum(q * RESTART > gas for q in flows) / len(flows)


def calls(gas):
    """Times a year that the cylinders must open: stops of the plant, and the grid
    cuts whose restart the tank does not cover."""
    return sum(f for _, f, _ in stops()) + P.GRID_OUT * YEAR / OUTAGE * tank_share(gas)


def refill(lines):
    """Hours to fill the store again: spare flow or filling compressor."""
    mean = P.reserve()["average"]
    return STOCK / min(lines * LINE - mean, read("design", "filling_booster_flow"))


def normal_above(z):
    return 0.5 * math.erfc(z / math.sqrt(2))


def hours(causes):
    return sum(f * m for _, f, m in causes)


# --- demand ------------------------------------------------------------------------
def day():
    """Mean flow of the 24 hours of the design day and its standard deviation, Nm3/h."""
    return [D.nm3h(q) for q in D.profile(True, D.YEARS)], D.nm3h(D.chance(True, D.YEARS))


# [start: shortage]
def shortage(capacity):
    """Mean over the design day of the demand above `capacity` (Nm3/h), and the
    share of time with a shortage; demand of each hour is normal."""
    flows, s = day()
    vol = share = 0.0
    for m in flows:
        z = (capacity - m) / s
        tail = 0.5 * math.erfc(z / math.sqrt(2))
        vol += s * (math.exp(-z * z / 2) / math.sqrt(2 * math.pi) - z * tail) / 24
        share += tail / 24
    return max(vol, 0.0), share
# [end: shortage]


def option(n, size, q):
    """n equal independent lines of `size`: yearly gas (Nm3) and hours not supplied."""
    vol = hrs = 0.0
    for j in range(n + 1):
        p = math.comb(n, j) * (1 - q)**j * q**(n - j)
        v, x = shortage(j * size) if j else (sum(day()[0]) / 24, 1.0)
        vol, hrs = vol + p * v * YEAR, hrs + p * x * YEAR
    return vol, hrs


def cylinder():
    """Usable gas of one cylinder from 150 to 14 bar, Nm3 (design, chapter 26)."""
    return read("design", "manifold_cylinder_gas")


def save(name, head, rows):
    with open(os.path.join(DATA, name), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(head)
        w.writerows([[f"{x:.6g}" for x in r] for r in rows])


def main():
    out = []
    say = out.append
    flow = P.reserve()
    need, mean, emergency, event = (flow[k] for k in ("peak", "average", "emergency", "short_peak"))
    flows, s = day()
    say(f"design demand {need:.2f}, mean {mean:.2f}, s {s:.2f}, outbreak {emergency:.2f}, short event {event:.2f}")
    say(f"n = 2: {need:.2f} and {emergency / 2:.2f}; n = 3: {need / 2:.2f} and {emergency / 3:.2f}")
    say(f"line {LINE:.1f}, load {need / LINE:.3f}; two {2 * LINE:.1f}, outbreak load {emergency / 2 / LINE:.3f};"
        f" event gas {(event - LINE) / 4:.2f} Nm3")
    say(f"share of design day above {LINE}: {shortage(LINE)[1]:.5f}; demand sd 6.5: P(D>C)"
        f" {0.5 * math.erfc((LINE - need) / 6.5 / 2**.5):.2f}, P(D>2C)"
        f" {0.5 * math.erfc((2 * LINE - need) / 6.5 / 2**.5):.1e}")
    busy = emergency + need - mean
    say(f"outbreak, busy hour if it lies as far above the mean as on the design day: {busy:.2f},"
        f" load {busy / 2 / LINE:.3f}; half of it {busy / 2:.2f}")
    say(f"P(outbreak mean above both lines), relative uncertainty {RELATIVE}:"
        f" {normal_above(math.log(2 * LINE / emergency) / RELATIVE):.2f}")
    low = LINE * read("design", "rule_feed_air_recovery") / P.RECOVERY
    say(f"recovery of the makers {read('design', 'rule_feed_air_recovery'):.3f} in place of {P.RECOVERY}:"
        f" one line {low:.1f}, two {2 * low:.1f} Nm3/h")
    say("")
    a = 1.0
    for n, f, t in BLOCKS:
        x = availability(YEAR / f, t)
        a *= x
        say(f"{n:26s}{f:6.2f}/yr {t:5.0f} h  up {YEAR / f:7.0f} h  A {x:.5f} {f * t:7.2f} h/yr")
    f, h = line_hours()
    lam, r = 1 / UP, 1 / DOWN
    u1 = 1 - availability(UP, DOWN)
    say(f"line: {f:.2f}/yr, {h:.2f} h, mean repair {h / f:.2f} h; UP {UP:.0f}, DOWN {DOWN:.0f}: U1 = {u1:.5f}")
    say(f"  product of the blocks {a:.5f}, 1 - U1 {1 - u1:.5f}, sum of f t / 8760 = {h / YEAR:.5f}")
    q = u1 + PLANNED / YEAR
    say(f"  planned {PLANNED:.0f} h = {PLANNED / YEAR:.5f}; A of one line {1 - q:.4f}")
    say(f"  claim 0.03^2: {0.03**2 * YEAR:.2f} h; one line {q * YEAR:.0f} h")
    say(f"  A(t): time constant {1 / (lam + r):.1f} h; A(24) {transient(24, lam, r):.4f},"
        f" A(72) {transient(72, lam, r):.4f}, end {r / (lam + r):.4f}")
    say("")
    say("option   installed  P(enough)   h/yr k-of-n   gas Nm3/yr")
    for n, k in ((1, 1), (2, 2), (3, 3), (2, 1), (3, 2), (4, 3)):
        p = at_least(k, n, 1 - q)
        say(f"{n} x {100 / k:3.0f} % {n * LINE / k:7.1f} {p:11.5f} {(1 - p) * YEAR:10.1f} {option(n, LINE / k, q)[0]:14.0f}")
    say("")
    causes = stops()
    for n, x, t in causes:
        say(f"{n:34s}{x:8.4f}/yr {t:7.2f} h {x * t:7.2f} h/yr")
    total, times = hours(causes), sum(x for _, x, _ in causes)
    say(f"all: {times:.2f} stops/yr, {total:.1f} h/yr, A = {1 - total / YEAR:.5f}")
    for k, v in P.availability()["parts"].items():
        say(f"design term {k:10s}{v:9.5f} = {v * YEAR:6.2f} h/yr")
    say(f"service rule: {2 * PLANNED * lam:.3f}/yr x {SERVICE / 2:.0f} h = {2 * PLANNED * lam * SERVICE / 2:.1f} h/yr")
    for beta in (0, BETA):
        for crews in (2, 1):
            x = two_lines(lam, r, beta, crews)
            say(f"Markov beta {beta}, crews {crews}: " + "  ".join(f"{p:.6f}" for p in x)
                + f"   both down {x[2] * YEAR:.2f} h")
    say(f"  formula, beta 0: {u1 * u1 * YEAR:.2f} h; beta {BETA}: {((1 - BETA) * u1)**2 * YEAR:.2f} + {BETA * u1 * YEAR:.2f}")
    for name, g in (("good", GOOD), ("poor", POOR)):
        u = no_power(*g)
        cuts = P.GRID_OUT * YEAR / OUTAGE
        say(f"generator {name}: share {u:.5f}, {cuts * u:.2f} of {cuts:.0f}/yr, {cuts * OUTAGE * u:.1f} h/yr;"
            f" cut of 24 h {no_power(*g, 24):.4f}")
    say("")
    for t in (0, 8, 12, 24, 48, 72, 168):
        n = longer(t, causes)
        say(f"longer than {t:3d} h: {n:.4f}/yr = once in {1 / n:6.1f} yr")
    for t, p in ((DAY, LATE), (DAY, LATE / 2), (2 * DAY, LATE)):
        n = longer(t, causes) * p
        say(f"backup of {t:.0f} h empty, late {p}: {n:.4f}/yr = once in {1 / n:.0f} yr")
    say(f"at {DAY:.0f} h: " + ", ".join(f"{x * math.exp(-DAY / t):.4f}" for _, x, t in causes))
    say(f"repairs twice as long, {DAY:.0f} h: {longer(DAY, stops(slow=2)):.4f}")
    say("")
    unit = cylinder()
    say(f"outbreak without the promised delivery: {emergency:.2f} x {DAY:.0f} = {emergency * DAY:.0f} Nm3")
    say(f"needs: day {mean:.2f} x {DAY:.0f} = {mean * DAY:.0f}; outbreak {emergency:.2f} x {OUT:.0f} ="
        f" {emergency * OUT:.0f}; chosen {STOCK:.0f} Nm3 = {STOCK / unit:.1f} cylinders of {unit:.3f} Nm3")
    cover = mean + KAPPA * s
    say(f"day with the 5 % margin: {cover:.2f} x {DAY:.0f} = {cover * DAY:.0f} Nm3")
    gap = emergency - LINE
    say(f"lasts: day {STOCK / mean:.1f} h, outbreak {STOCK / emergency:.1f} h, outbreak with one line"
        f" {STOCK / gap:.1f} h (gap {gap:.2f}); mean repair needs {gap * DOWN:.0f} Nm3")
    say(f"outbreak in a grid cut, generator for one line: {P.GRID_OUT * OUTBREAK:.1f} h x {gap:.2f}"
        f" = {P.GRID_OUT * OUTBREAK * gap:.0f} Nm3 in {D.OUTBREAK_DAYS} d")
    m14 = (2 - BETA) * lam * OUTBREAK
    say(f"a line fails within {D.OUTBREAK_DAYS} d: mean {m14:.3f}, P {1 - math.exp(-m14):.3f}")
    cuts = P.GRID_OUT * YEAR / OUTAGE
    tank, live = read("design", "oxygen_tank_gas"), read("design", "manifold_cylinders_connected")
    first = read("design", "first_tank_gas")
    say(f"restart {60 * RESTART:.0f} min at the design demand: {need * RESTART:.2f} Nm3; {cuts:.0f} cuts x {RESTART} h ="
        f" {cuts * RESTART:.0f} h/yr, x mean = {cuts * RESTART * mean:.0f} Nm3/yr = {cuts * RESTART * mean / unit:.0f} cylinders")
    say(f"hourly means of the design day {min(flows):.1f} .. {max(flows):.1f} Nm3/h: one restart uses"
        f" {min(flows) * RESTART:.2f} .. {max(flows) * RESTART:.2f} Nm3")
    for name, gas in (("tank of the design", tank), ("first design, only to compare", first)):
        left = max(0.0, mean * RESTART - gas)
        say(f"{name}: {gas} Nm3, {60 * gas / need:.1f} min at the peak, {60 * gas / mean:.1f} min at the mean;"
            f" cylinders give {left:.2f} Nm3 a cut, {cuts * left:.0f} Nm3/yr = {cuts * left / unit:.0f} cylinders;"
            f" they open in {tank_share(gas):.2f} of the cuts, {calls(gas):.1f} times a year")
    say(f"if the gas cools: {read('design', 'oxygen_tank_time_cooling'):.1f} min at the peak; without heat from the"
        f" wall {read('design', 'oxygen_tank_time_adiabatic'):.1f} min")
    say(f"one line wins the used gas back in {60 * mean * RESTART / (LINE - mean):.0f} min at the mean,"
        f" {need * RESTART / (LINE - need):.1f} h at the peak (spare {LINE - need:.2f})")
    say(f"outbreak, one restart: {emergency * RESTART:.1f} Nm3, tank {60 * tank / emergency:.1f} min")
    say(f"cut during the short event: {event * RESTART:.1f} Nm3, tank {60 * tank / event:.1f} min")
    say(f"hours without product, restarts included: {total + cuts * RESTART:.1f} h/yr, A = {1 - (total + cuts * RESTART) / YEAR:.4f}")
    say(f"connected {live:.0f} cylinders: {live * unit / mean:.1f} h at the mean, {live * unit / emergency:.1f} h in the outbreak"
        f" ({live * unit / busy:.1f} h in its busy hours),"
        f" {live * unit / gap:.1f} h with one line")
    say(f"refill: one line {refill(1):.1f} h, two lines {refill(2):.1f} h; no compressor limit, two lines"
        f" {STOCK / (2 * LINE - mean):.1f} h")
    few, many = calls(tank), calls(first)
    for w in (few, many):
        for tp in (1, 1 / 12):
            n = gaps(w, tp)
            say(f"changeover {HIDDEN}/yr, {w:.1f} calls/yr, test every {tp:.3f} yr: {n:.4f}/yr = once in {1 / n:.0f} yr"
                f" (short form {w * HIDDEN * tp / 2:.4f})")
    save("ch23-changeover.csv", ["month", "few", "many"],
         [(k / 4, gaps(few, k / 48), gaps(many, k / 48)) for k in range(1, 97)])
    say("")
    share = [no_power(*g) for g in (GOOD, POOR)]
    cases = [("beta .05-.20", dict(beta=.05), dict(beta=.20)), ("repair x.5-2", dict(slow=.5), dict(slow=2)),
             ("rate x.5-2", dict(often=.5), dict(often=2)),
             ("generator good-poor", dict(serve=share[0]), dict(serve=share[1])),
             ("grid .025-.10", dict(grid=.025), dict(grid=.10)),
             ("services 50-200 h", dict(planned=50), dict(planned=200))]
    rows = sorted(((n, hours(stops(**lo)), hours(stops(**hi))) for n, lo, hi in cases), key=lambda c: c[2] - c[1])
    for n, x, y in rows:
        say(f"{n:20s} {x:6.1f} .. {y:6.1f} h/yr")
    worst = rows[-1][2] + cuts * RESTART
    say(f"highest case with the restarts: {worst:.1f} h/yr, A = {1 - worst / YEAR:.4f}")
    save("ch23-tornado.csv", ["y", "low", "high"], [(i, c[1], c[2]) for i, c in enumerate(rows)])
    save("ch23-markov.csv", ["t", "a", "b"], [(t, transient(t, lam, r), transient(t, lam, r, 0.0))
                                             for t in range(0, 301, 3)])
    save("ch23-beta.csv", ["beta", "ind", "common", "all"],
         [(b, ((1 - b) * u1)**2 * YEAR, b * u1 * YEAR, (((1 - b) * u1)**2 + b * u1) * YEAR)
          for b in (i / 200 for i in range(41))])
    save("ch23-longer.csv", ["t", "all"], [(t, longer(t, causes)) for t in range(0, 121, 2)])
    save("ch23-power.csv", ["t", "good", "poor"],
         [(t / 4, 100 * no_power(*GOOD, t / 4), 100 * no_power(*POOR, t / 4)) for t in range(0, 97)])
    write_output(__file__, "backup23", [y for x in out for y in ([x] if len(x) <= 78 else wrap(x))])


def wrap(line, width=78):
    parts, cur = [], ""
    for w in line.split(" "):
        if len(cur) + len(w) + 1 > width:
            parts.append(cur)
            cur = "    " + w
        else:
            cur = cur + " " + w if cur else w
    return parts + [cur]


if __name__ == "__main__":
    main()
