"""Oxygen demand of the fictional 200-bed hospital of the running project.

    python companion/design/demand.py

The model is ILLUSTRATIVE. Nobody measured this hospital; beds, occupancy,
the growth and most fractions are assumed. A real project replaces them by
its own records. Every flow is product gas (oxygen 93), in L/min as read on a
bedside flowmeter (20 C, 101.325 kPa); nm3h() changes it to Nm3/h.

For one area, with n beds, occupancy o, fraction f on oxygen, flow q:

    average flow   Q = n o f q
    chance         s^2 = n p (1 - p) q^2,  p = o f     (each bed is a coin)

The design program publishes records() under "design".
"""
from __future__ import annotations

import math
import os
import sys
from collections import namedtuple

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402

TODAY = "2026-12-24"
HOURS = range(24)

Area = namedtuple("Area", "name beds fraction flow winter swing top basis")
# winter: factor on the fraction in the worst winter month (assumed)
# swing, top: size and hour of the daily wave (assumed)
# basis: where fraction / flow come from; every other column is assumed
# [start: areas]
AREAS = [
    Area("emergency", 10, 0.30, 10, 1.3, 0.30, 18,
         "assumed / WHO 2020, severe patient"),
    Area("intensive care", 10, 1.00, 15, 1.0, 0.05, 17,
         "HTM 02-01 par. 4.54 / HTM Table 2, typical flow"),
    Area("high dependency", 10, 0.80, 10, 1.0, 0.05, 17,
         "assumed / WHO 2020, severe patient"),
    Area("neonatal", 15, 0.245, 1, 1.1, 0.05, 17,
         "Graham 2025, pooled / Kapoor 2025, 0.5 to 1"),
    Area("children", 35, 0.121, 2, 1.5, 0.10, 17,
         "Graham 2025, pooled / Kapoor 2025, 1 to 2"),
    Area("medicine", 50, 0.20, 5, 1.3, 0.10, 17,
         "assumed / WHO 2020, adult nasal cannula"),
    Area("surgery", 45, 0.10, 5, 1.0, 0.10, 17,
         "assumed / WHO 2020, adult nasal cannula"),
    Area("maternity", 25, 0.05, 5, 1.0, 0.10, 17,
         "assumed / WHO 2020, adult nasal cannula"),
]
# [end: areas]
OCCUPANCY = 0.85               # assumed, all areas
THEATRES = 3                   # operating rooms, not counted as beds; assumed
THEATRE_FLOW = 20              # L/min per room in use, HTM 02-01 Table 2
RECOVERY = 4                   # recovery places; assumed
RECOVERY_FLOW = 6              # L/min per place, HTM 02-01 Table 2
LEAK = 0.05                    # lost in pipes and by open taps; assumed
GROWTH = 0.02                  # per year; assumed
YEARS = 10                     # the life that WHO 2020 asks of a plant
Z95 = 1.645                    # normal distribution, 95 % one-sided

# The short event, on top of the hourly peak (counts assumed, flows HTM):
EVENT = [(2, 60, "high-flow nasal oxygen started in intensive care"),
         (1, 50, "oxygen flush in an operating room"),
         (2, 15, "resuscitation places in the emergency department")]
EVENT_MINUTES = 15             # assumed

# The emergency: an outbreak of breathing illness. Mix and flows are those of
# the planning table of WHO 2020; 40 extra patients is assumed.
OUTBREAK = 40
SEVERE, CRITICAL = 0.75, 0.25
SEVERE_FLOW, CRITICAL_FLOW = 10, 30
OUTBREAK_DAYS = 14             # assumed


# [start: average]
def nm3h(litres_per_minute, t=20.0):
    """L/min at t (Celsius) and 101.325 kPa -> Nm3/h (0 C, same pressure)."""
    return litres_per_minute * 60 / 1000 * 273.15 / (273.15 + t)


def probability(area, winter):
    """Chance that one bed holds a patient who takes oxygen."""
    fraction = area.fraction * (area.winter if winter else 1)
    return OCCUPANCY * min(1.0, fraction)


def average(area, winter=False):
    """Average flow of one area over the day, L/min."""
    return area.beds * probability(area, winter) * area.flow
# [end: average]


# [start: profile]
def wave(area, hour):
    """Daily wave around 1; its mean over 24 hours is exactly 1."""
    angle = 2 * math.pi * (hour - area.top) / 24
    return 1 + area.swing * math.cos(angle)


def theatres(hour):
    """Operating rooms and recovery: full 8 to 14 h, one third to 18 h."""
    use = 1.0 if 8 <= hour < 14 else 1 / 3 if 14 <= hour < 18 else 0.0
    return use * (THEATRES * THEATRE_FLOW + RECOVERY * RECOVERY_FLOW)


def growth(year):
    return (1 + GROWTH) ** year


def profile(winter=False, year=0, elective=True):
    """Mean flow of every hour of the day, L/min, leaks included."""
    out = []
    for hour in HOURS:
        flow = sum(average(a, winter) * wave(a, hour) for a in AREAS)
        flow += theatres(hour) if elective else 0
        out.append(flow * growth(year) / (1 - LEAK))
    return out
# [end: profile]


# [start: peak]
def chance(winter=False, year=0):
    """Standard deviation s (L/min) of the flow, because the number of
    patients on oxygen is a matter of chance. Independent beds add their
    variances; growth multiplies the number of beds."""
    variance = 0.0
    for a in AREAS:
        p = probability(a, winter)
        variance += a.beds * growth(year) * p * (1 - p) * a.flow ** 2
    return math.sqrt(variance) / (1 - LEAK)


def summary(winter=False, year=0):
    """Average, hourly peak and short peak (L/min) of one kind of day."""
    day = profile(winter, year)
    peak = max(day) + Z95 * chance(winter, year)
    event = sum(n * q for n, q, _ in EVENT)
    return {"average": sum(day) / 24, "busiest_hour": max(day),
            "peak": peak, "short_peak": peak + event}
# [end: peak]


# [start: emergency]
def emergency(year=YEARS):
    """Average flow (L/min) in an outbreak in winter: the usual patients, no
    planned operations, and the extra patients."""
    usual = sum(profile(True, year, elective=False)) / 24
    extra = OUTBREAK * (SEVERE * SEVERE_FLOW + CRITICAL * CRITICAL_FLOW)
    return usual + extra / (1 - LEAK)
# [end: emergency]


def adult_fraction():
    """Mean fraction on oxygen in the three adult wards, to compare with the
    pooled 10.8 % (4.9 to 18.7) of admitted adults in Graham 2025."""
    wards = [a for a in AREAS if a.name in ("medicine", "surgery",
                                            "maternity")]
    return (sum(a.beds * a.fraction for a in wards)
            / sum(a.beds for a in wards))


def scenarios():
    return {"base": summary(), "winter": summary(True),
            "design": summary(True, YEARS)}


def records():
    """demand_<case>_<quantity>: records for bookdata.publish."""
    names = {"base": "ordinary day of the first year",
             "winter": "winter day of the first year",
             "design": f"winter day after {YEARS} years of growth"}
    words = {"average": "mean flow over 24 hours",
             "busiest_hour": "mean flow of the busiest hour",
             "peak": "busiest hour plus 1.645 s of patient number",
             "short_peak": f"peak plus the {EVENT_MINUTES}-minute event"}
    out = {}

    def add(key, value, unit, note, tag="computed", source=None):
        out[key] = {"value": value, "unit": unit, "note": note, "tag": tag,
                    "source": source or "companion/design/demand.py; "
                    "illustrative model with assumed inputs",
                    "retrieved": TODAY}

    for case, values in scenarios().items():
        for key, flow in values.items():
            add(f"demand_{case}_{key}", round(nm3h(flow), 2), "Nm3/h",
                f"{names[case]}: {words[key]}, product gas")
    add("demand_emergency_average", round(nm3h(emergency()), 2), "Nm3/h",
        f"outbreak in winter after {YEARS} years: {OUTBREAK} extra patients, "
        "no planned operations; mean flow")
    add("demand_design_day_volume",
        round(24 * nm3h(summary(True, YEARS)["average"]), 1), "Nm3/d",
        f"{names['design']}: volume of one day")
    add("demand_design_profile",
        [round(nm3h(q), 2) for q in profile(True, YEARS)], "Nm3/h",
        f"{names['design']}: mean flow of hours 0 to 23")
    add("demand_event_volume",
        round(nm3h(sum(n * q for n, q, _ in EVENT)) * EVENT_MINUTES / 60, 3),
        "Nm3", "extra gas of the short event")
    assumed = "chosen for teaching (companion/design/demand.py)"
    for key, value, unit, note in (
            ("demand_beds", sum(a.beds for a in AREAS), "", "beds"),
            ("demand_occupancy", OCCUPANCY, "", "occupied part of the beds"),
            ("demand_leak", LEAK, "", "part of the supply lost as leaks"),
            ("demand_growth_rate", GROWTH, "1/year", "growth of demand"),
            ("demand_event_duration", EVENT_MINUTES, "min",
             "duration of the short event"),
            ("demand_outbreak_duration", OUTBREAK_DAYS, "d",
             "duration of the emergency"),
            ("demand_outbreak_patients", OUTBREAK, "",
             "extra patients in the emergency")):
        add(key, value, unit, note, "assumed", assumed)
    add("demand_horizon", YEARS, "year", "planning horizon: the least life "
        "asked of a plant", "document", "WHO 2020 PSA specification, "
        "point 1 (who2020psa)")
    return out


def report():
    lines = ["Demand by area, ordinary day (L/min at 20 C, no leaks)",
             f"{'area':17}{'beds':>5}{'fraction':>9}{'L/min':>6}{'mean':>7}"
             "  basis: fraction /"]
    for a in AREAS:
        fraction, flow = a.basis.split(" / ")
        lines.append(f"{a.name:17}{a.beds:5}{a.fraction:9.3f}{a.flow:6}"
                     f"{average(a):7.1f}  {fraction} /")
        lines.append(" " * 46 + flow)
    lines.append(f"{'theatres':17}{'':20}"
                 f"{sum(map(theatres, HOURS)) / 24:7.1f}  HTM Table 2, "
                 "assumed hours")
    lines += ["", "Case      average  busy hour      peak  short peak  Nm3/h"]
    for case, v in scenarios().items():
        lines.append(f"{case:8}" + "".join(f"{nm3h(x):10.1f}"
                                           for x in v.values()))
    lines += [f"emergency {nm3h(emergency()):8.1f}", "",
              "Design day, mean flow of every hour (Nm3/h)"]
    day = [nm3h(q) for q in profile(True, YEARS)]
    for start in (0, 8, 16):
        lines.append(f"{start:2} h " + "".join(
            f"{q:7.1f}" for q in day[start:start + 8]))
    # Ceiling: peak of a 200-bed district hospital in the Indian standard
    ceiling = 107 * 10 + 15 * 30
    lines += ["", f"Adult wards on oxygen: {adult_fraction():.3f} "
              "(pooled data 0.108, 0.049 to 0.187)",
              f"Indian standard, 200 beds: {ceiling} L/min = "
              f"{nm3h(ceiling):.1f} Nm3/h"]
    return lines


if __name__ == "__main__":
    write_output(__file__, "demand", report())
