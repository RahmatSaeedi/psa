"""Chapter 28, lessons e, f and i: probability of failure on demand, voting, event frequency.

    python companion/ch28/protection.py

Failure rates are per year and chosen for teaching: they are not data of real devices.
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

ANALYSER, LOGIC, VALVE = 0.10, 0.002, 0.04       # dangerous undetected failures per year
W = 0.5                                          # purity drops per year from other causes
BETA = 0.10                                      # share of failures with a common cause
SPURIOUS, REPAIR = 0.2, 3 / 365                  # false trips per year and device; years


def pfd1(lam, T):
    """Mean probability of failure on demand of one device, exact. T is the test interval t_p of the text."""
    x = lam * T
    return 1 + math.expm1(-x) / x


def needed(name):
    k, n = name.split("oo")
    return int(k), int(n)


def pfd_time(name, q):
    """Probability that fewer than k of n devices work, each failed with probability q."""
    k, n = needed(name)
    return sum(math.comb(n, j) * q ** j * (1 - q) ** (n - j) for j in range(n - k + 1, n + 1))


def pfd_average(name, lam, T, n=2000):
    """Mean over the test interval by the midpoint rule: no approximation of small lam T."""
    return sum(pfd_time(name, -math.expm1(-lam * T * (i + .5) / n)) for i in range(n)) / n


SHORT = {"1oo1": lambda x: x / 2, "1oo2": lambda x: x * x / 3, "2oo2": lambda x: x, "2oo3": lambda x: x * x}


# [start: beta]
def pfd_common(name, lam, T, beta):
    """Independent failures of the group plus one common cause, for small lam T."""
    return SHORT[name]((1 - beta) * lam * T) + beta * lam * T / 2
# [end: beta]


def spurious(name, lam, repair, beta=0.0):
    """False trips per year: independent part of the group plus the common cause beta * lam."""
    if name == "1oo1":
        return lam
    own = (1 - beta) * lam
    return {"1oo2": 2 * own, "2oo2": 2 * own ** 2 * repair, "2oo3": 6 * own ** 2 * repair}[name] + beta * lam


def event_rate_exact(lam, w, T):
    """One device, demands at rate w: failures that meet a demand before the next test (small lam T)."""
    x = w * T
    return lam * (1 + math.expm1(-x) / x)


def with_shared_cause(pfd, beta=BETA):
    """Separate function whose analyser shares the fraction beta of its failures with the control analyser:
    such a failure is a complete event, as in the first design."""
    return beta * ANALYSER + (W + ANALYSER) * pfd


def designs():
    single = lambda T: (ANALYSER + LOGIC + VALVE) * T / 2                       # noqa: E731
    double = lambda T: pfd_common("1oo2", ANALYSER, T, BETA) + (LOGIC + VALVE) * T / 2     # noqa: E731
    w2 = W + ANALYSER
    month = 1 / 12
    return {"A shared analyser, yearly test": (None, ANALYSER + W * (LOGIC + VALVE) / 2),
            "B separate function, yearly test": (single(1), w2 * single(1)),
            "C separate function, monthly test": (single(month), w2 * single(month)),
            "D like B, two analysers 1oo2": (double(1), w2 * double(1)),
            "E like D, monthly test": (double(month), w2 * double(month))}


def simulate(shared, T, years, seed=28, beta=0.0):
    """Follow one plant for many years. Every device fails at random; a test every T years
    repairs all; a demand that meets a failed device is an event, and reveals the failure.
    beta: share of the analyser failures that hit control and safety analyser together (separate design)."""
    rng = random.Random(seed)
    rate = {"analyser": ANALYSER, "logic": LOGIC, "valve": VALVE}
    demand = W if shared else W + ANALYSER
    events, failed, t, test = 0, set(), 0.0, T
    total = sum(rate.values()) + demand
    while t < years:
        t += rng.expovariate(total)
        while t > test:                       # tests that happened meanwhile
            failed.clear()
            test += T
        r = rng.random() * total
        if r < demand:
            if failed and not (shared and "analyser" in failed):    # else: the same event goes on
                events += 1
                failed.clear()
            continue
        r -= demand
        for name, lam in rate.items():
            if r < lam:
                if not shared and name == "analyser" and beta and rng.random() < beta:
                    events += 1                             # both analysers read high: a complete event
                    failed.clear()
                    break
                if shared and name == "analyser":
                    events += "analyser" not in failed      # the wrong reading itself lowers the purity
                failed.add(name)
                break
            r -= lam
    return events / years


def main():
    x = ANALYSER * 1.0
    short = {k: f(x) for k, f in SHORT.items()}
    write_output(__file__, "f_voting", [
        f"lam t_p = {x}, beta = {BETA}, false trips {SPURIOUS} per year, repair 3 days",
        "group   exact     short     common cause   false trips: indep., common",
        *[f"{k:5s} {pfd_average(k, ANALYSER, 1):8.5f} {short[k]:9.5f} "
          f"{pfd_common(k, ANALYSER, 1, BETA) if k != '1oo1' else short[k]:12.5f} "
          f"{spurious(k, SPURIOUS, REPAIR):16.5f} {spurious(k, SPURIOUS, REPAIR, BETA):12.5f}" for k in SHORT],
        f"one device at the end of the interval: {-math.expm1(-x):.5f}",
        f"exact mean of one device {pfd1(ANALYSER, 1):.5f}",
        f"common cause term {BETA * x / 2:.5f}, independent term {((1 - BETA) * x) ** 2 / 3:.5f}"])
    d = designs()
    mc = {"A shared analyser, yearly test": simulate(True, 1, 400000),
          "B separate function, yearly test": simulate(False, 1, 400000),
          "C separate function, monthly test": simulate(False, 1 / 12, 4000000)}
    lines = ["design                              PFD       events/year  years between"]
    for k, (p, f) in d.items():
        extra = f"  random simulation {1 / mc[k]:.1f} years" if k in mc else ""
        lines.append(f"{k:34s} {'-' if p is None else f'{p:.5f}':>8s} {f:11.5f} {1 / f:9.1f}")
        if extra:
            lines.append(extra)
    lam = ANALYSER + LOGIC + VALVE
    single = {"B yearly": d["B separate function, yearly test"][0], "C monthly": d["C separate function, monthly test"][0],
              "D two analysers, yearly": d["D like B, two analysers 1oo2"][0], "E two analysers, monthly": d["E like D, monthly test"][0]}
    lines += [f"control and safety analyser share {BETA:.0%} of their failures:"]
    lines += [f"  {k:26s} {with_shared_cause(p):.5f} per year, {1 / with_shared_cause(p):.0f} years" for k, p in single.items()]
    lines += [f"  random simulation of C: {1 / simulate(False, 1 / 12, 1000000, beta=BETA):.0f} years"]
    lines += [f"design A never tested: {lam:.3f} per year, {1 / lam:.1f} years",
              f"  with the wait for a demand, 1/(1/lam + 1/W): {1 / (ANALYSER + 1 / (1 / (LOGIC + VALVE) + 1 / W)):.1f} years",
              f"design A, analyser always stuck, yearly test: {W * lam / 2:.4f} per year, {2 / (W * lam):.0f} years"]
    lines += [f"first estimate, the two rates multiplied: {ANALYSER * W:.3f} per year, once in {1 / (ANALYSER * W):.0f} years",
              f"design B with the exact event rate: {1 / event_rate_exact(lam, W + ANALYSER, 1):.1f} years",
              f"100 plants: A {100 * d['A shared analyser, yearly test'][1]:.1f}, "
              f"C {100 * d['C separate function, monthly test'][1]:.2f} events per year"]
    write_output(__file__, "i_designs", lines)
    two = pfd_common("1oo2", VALVE, 1, BETA)
    p = pfd_common("1oo2", ANALYSER, 1, BETA) + LOGIC / 2 + two
    need = 2 * (0.01 / (W + ANALYSER)) / lam
    half = (0.2 * ANALYSER + LOGIC + VALVE) / 2
    write_output(__file__, "m_examples", [
        f"two valves 1oo2: {two:.5f}; chain {p:.5f}; events {(W + ANALYSER) * p:.5f}, {1 / ((W + ANALYSER) * p):.0f} years",
        f"one event in 100 years: test interval {need:.4f} year = {12 * need:.1f} months",
        f"comparison finds 80 %: PFD {half:.4f}, {1 / ((W + ANALYSER) * half):.0f} years",
        f"1oo3 short form at 0.1: {0.1 ** 3 / 4:.6f}, exact {pfd_average('1oo3', 0.1, 1):.6f}"])
    with open(os.path.join(ROOT, "diagrams", "data", "ch28-pfd.csv"), "w", newline="\n") as fh:
        fh.write("t,yearly,monthly\n")
        for i in range(0, 3 * 240 + 1):
            t = i / 240                                  # tests fall exactly on grid points
            a, b = (i % 240) / 240, (i % 20) / 240
            for u, v in ([(1.0, 20 / 240)] if i and i % 240 == 0 else []) + [(a, b)]:
                fh.write(f"{t:.5f},{-math.expm1(-ANALYSER * u):.6f},{-math.expm1(-ANALYSER * v):.6f}\n")


if __name__ == "__main__":
    main()
