"""Outdoor design conditions of Herat and Kabul for the running project.

    python companion/design/outdoor.py

Two sources that do not know each other are used and compared:
  1. the standard atmosphere, which gives the pressure from the height alone;
  2. the monthly climate normals of the two weather stations.
The design program publishes records() under "design".
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402

CITIES = ("herat", "kabul")
HEIGHT = {"herat": constant("elevation_herat"),      # m
          "kabul": constant("elevation_kabul")}
T0 = 273.15                    # K, 0 C
P0 = 101.325                   # kPa, reference pressure of the Nm3
MARGIN = 0.5                   # assumed, see design_temperatures()
TODAY = "2026-12-24"
NORMALS = "WMO climate normals, NOAA tables (wmonormals)"


def climate(city):
    """Twelve rows (dictionaries of numbers), January first."""
    path = os.path.join(HERE, "climate_normals.csv")
    with open(path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(s for s in fh if s[0] != "#"))
    return [{k: float(v) for k, v in r.items() if k not in ("city", "month")}
            for r in rows if r["city"] == city]


# [start: pressure]
def air_pressure(height):
    """Pressure (kPa) of the standard atmosphere at a height (m) < 11 km.

    dP/dz = -rho g, rho = P M / (R T) and T = Ts - G z give
    P = Ps (1 - G z / Ts) ** (g M / (R G)).
    """
    ts = constant("standard_sea_level_temperature")
    lapse = constant("standard_lapse_rate")
    power = (constant("standard_gravity") * constant("molar_mass_dry_air")
             / (constant("gas_constant") * lapse))
    ps = constant("standard_sea_level_pressure") / 1000
    return ps * (1 - lapse * height / ts) ** power
# [end: pressure]


# [start: water]
def psat(t):
    """Vapour pressure of water (kPa) at t (Celsius), Magnus form AEKR,
    Alduchov and Eskridge 1997, Table II."""
    return 0.61094 * math.exp(17.625 * t / (t + 243.04))


def dew_point(p_water):
    """Temperature (Celsius) at which p_water (kPa) saturates the air."""
    x = math.log(p_water / 0.61094)
    return 243.04 * x / (17.625 - x)


def free_air(t, p, p_water):
    """m3 of outdoor air that hold one Nm3 of DRY air.

    The dry air has the partial pressure p - p_water, so
    V / Vn = (P0 / (p - p_water)) (T / T0).
    """
    return P0 / (p - p_water) * (t + T0) / T0
# [end: water]


# [start: design]
def design_temperatures(city, margin=MARGIN):
    """Hot and cold design temperature (Celsius), rounded outwards.

    The mean of the daily extremes is passed on half of the days; the
    record happened once in about 25 years. The design value lies between:
    design = mean + margin (record - mean). margin = 0.5 is assumed.
    """
    rows = climate(city)
    hot = max(r["t_max_mean"] for r in rows)
    cold = min(r["t_min_mean"] for r in rows)
    record_hot = max(r["t_max_record"] for r in rows)
    record_cold = min(r["t_min_record"] for r in rows)
    return (math.ceil(hot + margin * (record_hot - hot)),
            math.floor(cold + margin * (record_cold - cold)))
# [end: design]


def conditions(city):
    """Everything that the later chapters need about one city."""
    rows = climate(city)
    hot, cold = design_temperatures(city)
    p = air_pressure(HEIGHT[city])
    july = max(rows, key=lambda r: r["p_water"])
    e_hot = july["p_water"] / 10                    # hPa -> kPa
    # Wet case for the dryer: saturated air at the mean minimum of the
    # wettest month (a rainy night). The station has seen 98 % in July.
    t_wet = july["t_min_mean"]
    return {
        "pressure_standard": p,
        "pressure_measured": sum(r["p_station"] for r in rows) / 120,
        "temperature_mean": sum(r["t_mean"] for r in rows) / 12,
        "temperature_hot": hot,
        "temperature_cold": cold,
        "temperature_record_max": max(r["t_max_record"] for r in rows),
        "temperature_record_min": min(r["t_min_record"] for r in rows),
        "water_pressure_hot": e_hot,
        "humidity_hot": e_hot / psat(hot),
        "dew_point_hot": dew_point(e_hot),
        "temperature_wet": t_wet,
        "water_pressure_wet": psat(t_wet),
        "free_air_hot": free_air(hot, p, e_hot),
    }


ABOUT = {                       # key: (unit, note, tag)
    "pressure_standard": ("kPa", "standard-atmosphere pressure at the height "
                          "of the city (elevation constant)", "computed"),
    "pressure_measured": ("kPa", "mean of the 12 monthly station pressures",
                          "computed"),
    "temperature_mean": ("C", "mean of the 12 monthly mean temperatures",
                         "computed"),
    "temperature_hot": ("C", "hot design temperature: halfway between the "
                        "mean daily maximum of the hottest month and the "
                        "record, rounded up; the rule is assumed",
                        "computed"),
    "temperature_cold": ("C", "cold design temperature: halfway between the "
                         "mean daily minimum of the coldest month and the "
                         "record, rounded down; the rule is assumed",
                         "computed"),
    "temperature_record_max": ("C", "highest temperature on record at the "
                               "station up to 1983", "data"),
    "temperature_record_min": ("C", "lowest temperature on record at the "
                               "station up to 1983", "data"),
    "water_pressure_hot": ("kPa", "highest monthly mean water vapour "
                           "pressure, used on the hot day", "data"),
    "humidity_hot": ("", "relative humidity of the hot design day (fraction)",
                     "computed"),
    "dew_point_hot": ("C", "dew point of the outdoor air on the hot design "
                      "day", "computed"),
    "temperature_wet": ("C", "wet case: mean daily minimum of the month with "
                        "most water vapour, taken as saturated (assumed)",
                        "data"),
    "water_pressure_wet": ("kPa", "water vapour pressure of the wet case",
                           "computed"),
    "free_air_hot": ("m3/Nm3", "outdoor air volume that holds one Nm3 of dry "
                     "air on the hot design day", "computed"),
}


def records():
    """site_<city>_<quantity>: records for bookdata.publish."""
    out = {}
    for city in CITIES:
        values = conditions(city)
        for key, (unit, note, tag) in ABOUT.items():
            source = NORMALS if tag == "data" else (
                "companion/design/outdoor.py")
            out[f"site_{city}_{key}"] = {
                "value": round(values[key], 4), "unit": unit,
                "note": f"{city.title()}: {note}", "tag": tag,
                "source": source, "retrieved": TODAY}
    return out


def report():
    both = [conditions(c) for c in CITIES]
    lines = ["Outdoor conditions        " + "".join(f"{c:>12}"
                                                    for c in CITIES)]
    for key, (unit, _, _) in ABOUT.items():
        cells = "".join(f"{b[key]:12.3f}" for b in both)
        lines.append(f"{key:26}{cells}  {unit}")
    return lines


if __name__ == "__main__":
    write_output(__file__, "outdoor", report())
