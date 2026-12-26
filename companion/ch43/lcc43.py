"""Chapter 43: life-cycle cost of two offers. Relations only; numbers are in run43.py.

Money is in constant US dollars of the base date. Payments fall at the end of a year.
"""
from __future__ import annotations

import math


# [start: annuity]
def annuity(rate, years, growth=0.0):
    """Present value of `years` yearly payments; the first is 1 + growth (year 1)."""
    x = (1 + growth) / (1 + rate)
    if abs(x - 1) < 1e-12:
        return float(years)
    return x * (1 - x ** years) / (1 - x)
# [end: annuity]


def discount(rate, t):
    return (1 + rate) ** -t


# [start: parts]
def parts(price, life, rate, years):
    """Present value of a part replaced every `life` years, minus the value of the
    unused life at the end (straight line). The first set belongs to the plant."""
    total, t = 0.0, life
    while t < years:
        total += price * discount(rate, t)
        t += life
    left = (t - years) / life                # unused share of the last set
    credit = price * left * discount(rate, years) if t - life > 0 else 0.0
    return total, credit
# [end: parts]


# [start: downtime]
def unavailability(failures, repair_days):
    """failures per year of running; repair time in days."""
    x = failures * repair_days / 365
    return x / (1 + x)
# [end: downtime]


BASE = dict(rate=0.08, years=15, flow=20.0, purity=0.93, p_el=0.19, p_cyl=1.35, growth=0.0,
            staff=12000.0, site=60000.0)
ONE = dict(price=200e3, energy=1.30, upkeep=9000.0, part=30e3, part_life=5, failures=1.0, repair=45.0)
TWO = dict(price=275e3, energy=1.15, upkeep=15000.0, part=36e3, part_life=8, failures=1.0, repair=5.0)


# [start: lcc]
def lcc(offer, base):
    """The items of the life-cycle cost, each as a present value."""
    r, n = base["rate"], base["years"]
    a = annuity(r, n)
    a_el = annuity(r, n, base["growth"])                 # electricity price may grow
    gas = 8760 * base["flow"]                            # Nm3 of product a year
    down = unavailability(offer["failures"], offer["repair"])
    new, credit = parts(offer["part"], offer["part_life"], r, n)
    return dict(
        price=offer["price"],
        upkeep=a * offer["upkeep"],
        electricity=a_el * gas * offer["energy"] * base["p_el"],
        parts=new - credit,
        downtime=gas * down * (a * base["p_cyl"]
                               - a_el * offer["energy"] * base["p_el"]),
        common=base["site"] + a * base["staff"])
# [end: lcc]


def total(offer, base):
    return sum(lcc(offer, base).values())


def difference(one=None, two=None, base=None):
    """Positive: the second offer is cheaper over the study period."""
    one, two, base = one or ONE, two or TWO, base or BASE
    return total(one, base) - total(two, base)


def change(key, x):
    """Difference after one input is replaced. Keys: 'one.repair', 'two.price', 'p_el', ..."""
    one, two, base = dict(ONE), dict(TWO), dict(BASE)
    where, _, name = key.rpartition(".")
    if where == "both":
        one[name] = two[name] = x
    else:
        {"one": one, "two": two, "": base}[where][name] = x
    return difference(one, two, base)


def bisect(f, lo, hi, steps=200):
    a = f(lo)
    if a * f(hi) > 0:
        return None
    for _ in range(steps):
        mid = (lo + hi) / 2
        if f(mid) * a > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def unit_cost(offer, base):
    """USD per Nm3 of contained oxygen: present value of cost over present value of oxygen."""
    oxygen = 8760 * base["flow"] * base["purity"]
    return total(offer, base) / (annuity(base["rate"], base["years"]) * oxygen)


def cash_difference(one=None, two=None, base=None):
    """Yearly flows (year 0, 1, ... N) of offer 1 minus offer 2: a second route."""
    one, two, base = one or ONE, two or TWO, base or BASE
    n, gas = base["years"], 8760 * base["flow"]

    def flows(o):
        u = unavailability(o["failures"], o["repair"])
        out = [o["price"] + base["site"]]
        for t in range(1, n + 1):
            el = base["p_el"] * (1 + base["growth"]) ** t
            c = o["upkeep"] + base["staff"] + gas * ((1 - u) * o["energy"] * el + u * base["p_cyl"])
            if t % o["part_life"] == 0 and t < n:
                c += o["part"]
            if t == n:
                sets = math.ceil(n / o["part_life"])
                if sets > 1:
                    c -= o["part"] * (sets * o["part_life"] - n) / o["part_life"]
            out.append(c)
        return out
    return [x - y for x, y in zip(flows(one), flows(two))]


def present(flows, rate):
    return sum(c * discount(rate, t) for t, c in enumerate(flows))


# ---- published reference case (PATH 2023): shares of the unit cost -----------------
# [start: hours]
def relative_cost(hours, days=350, years=15, s_buy=0.30, s_year=0.15):
    """Unit cost against the reference case 16 h/day, 350 days, 15 years. s_buy: share
    of the purchase; s_year: share of costs paid every year; the rest follows output."""
    out = hours * days / (16 * 350)
    return s_buy * 15 / years / out + s_year / out + (1 - s_buy - s_year)
# [end: hours]
