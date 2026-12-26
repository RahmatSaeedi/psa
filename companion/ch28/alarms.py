"""Chapter 28, lessons b, g and h: current signal, noise near an alarm limit, operator load, clocks.

    python companion/ch28/alarms.py
"""
from __future__ import annotations

import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402

PURITY, LIMIT, NOISE, BAND = 90.5, 90.0, 0.3, 0.6     # per cent oxygen; example for teaching


def value(current, low, high):
    """Reading from a 4-20 mA signal; None when the current itself reports a fault."""
    if current <= 3.6 or current >= 21.0:
        return None
    return low + (current - 4) / 16 * (high - low)


def below(mean, limit, s):
    """Probability that one normally distributed reading is below the limit."""
    return 0.5 * math.erfc((mean - limit) / (s * math.sqrt(2)))


# [start: alarm]
def count_alarms(readings, limit, band=0.0, n=1):
    """Alarm after n readings in a row below the limit; it clears above limit + band."""
    on, run, count = False, 0, 0
    for y in readings:
        run = run + 1 if y < limit else 0
        if not on and run >= n:
            on, count = True, count + 1
        elif on and y > limit + band:
            on = False
    return count
# [end: alarm]


def false_rate(p, n):
    """Mean number of runs that reach n, per reading: independent readings, no band.
    An alarm starts where a good reading is followed by n low ones."""
    return (1 - p) * p ** n


def band_rate(p, q):
    """Alarms per reading with a deadband and n = 1: on average 1/p readings until one below the limit,
    then 1/q readings until one above limit + band."""
    return 1 / (1 / p + 1 / q)


def filtered(rng, n, mean, s, tau):
    """Readings one second apart whose noise has the time constant tau; same mean and same s."""
    r = math.exp(-1 / tau)
    x, out = rng.gauss(0, s), []
    for _ in range(n):
        out.append(mean + x)
        x = r * x + math.sqrt(1 - r * r) * rng.gauss(0, s)
    return out


def clock_error(start, drift, elapsed):
    return start + drift * elapsed


def main():
    p = below(PURITY, LIMIT, NOISE)
    day = 86400
    rng = random.Random(28)
    y = [rng.gauss(PURITY, NOISE) for _ in range(day)]
    counts = [(b, n, count_alarms(y, LIMIT, b, n)) for b, n in ((0, 1), (BAND, 1), (0, 5), (BAND, 5))]
    q = 1 - below(PURITY, LIMIT + BAND, NOISE)
    days = 100
    slow = count_alarms(filtered(random.Random(28), days * day, PURITY, NOISE, 10.0), LIMIT, 0, 5) / days
    write_output(__file__, "g_alarms", [
        f"4-20 mA, range 0 to 100 %: 18.88 mA = {value(18.88, 0, 100):.1f} %; 4.0 mA = {value(4, 0, 100):.0f} %",
        f"distance to limit {(PURITY - LIMIT) / NOISE:.3f} s; p(one reading low) = {p:.4f}",
        f"expected alarms per day, one reading: {day * false_rate(p, 1):.0f}",
        f"expected alarms per day, five in a row: {day * false_rate(p, 5):.3f}",
        *[f"one simulated day: band {b}, {n} in a row: {c} alarms" for b, n, c in counts],
        f"p(reading above {LIMIT + BAND}) = {q:.4f}; alarms per day with band {day * band_rate(p, q):.0f}",
        f"noise of time constant 10 s, five in a row, {days} days: {slow:.0f} per day",
        f"operator load, one alarm per 10 min, 4 min each: {4 / 10:.1f}",
        f"operator load, 10 alarms in 10 min, 4 min each: {10 * 4 / 10:.1f}"])
    q = below(90.9, LIMIT, NOISE)
    write_output(__file__, "m_examples_alarms", [
        f"mean 90.9: p = {q:.5f}, one reading {day * false_rate(q, 1):.0f} per day",
        f"three in a row {day * false_rate(q, 3):.2e} per day"])
    drift, start = 15e-6, 0.01
    write_output(__file__, "h_clocks", [
        f"drift 15 ppm: {drift * day:.2f} s per day, {30 * drift * day:.0f} s in 30 days",
        f"synchronised every 1000 s from 0.01 s: error {clock_error(start, drift, 1000):.3f} s",
        f"error 0.9 s is reached after {0.9 / drift:.0f} s = {0.9 / drift / 3600:.1f} h",
        f"interval for 0.05 s: {(0.05 - start) / drift:.0f} s = {(0.05 - start) / drift / 60:.0f} min"])
    with open(os.path.join(ROOT, "diagrams", "data", "ch28-noise.csv"), "w", newline="\n") as fh:
        fh.write("t,y\n")
        for j, v in enumerate(y[:121]):
            fh.write(f"{j},{v:.3f}\n")
    print("in the first 120 s:", count_alarms(y[:121], LIMIT), count_alarms(y[:121], LIMIT, BAND))


if __name__ == "__main__":
    main()
