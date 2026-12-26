"""Facts and typical values for sizing, with their sources.

    python companion/design/rules.py      # writes rules.md from rules.yml

A typical value checks a design; it never replaces the calculation.
The design program publishes records() under "design".
"""
from __future__ import annotations

import math
import os
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402

TODAY = "2026-12-24"
NORMAL_VOLUME = 22.414         # m3/kmol at 0 C and 101.325 kPa (R T / P)


def facts():
    """The typed entries of rules.yml as {rule_<group>_<name>: record}."""
    with open(os.path.join(HERE, "rules.yml"), encoding="utf-8") as fh:
        groups = yaml.safe_load(fh)
    out = {}
    for group, entries in groups.items():
        for name, (value, unit, note, tag, source) in entries.items():
            out[f"rule_{group}_{name}"] = {
                "value": value, "unit": unit, "note": note, "tag": tag,
                "source": source, "retrieved": TODAY}
    return out


# [start: derived]
def recovery(air_factor, purity):
    """Oxygen in the product / oxygen in the feed:
    psi = y_P P / (y_F F) = y_P / (y_F * air factor)."""
    return purity / (constant("air_oxygen") * air_factor)


def product_density(purity):
    """kg/Nm3 of a product that holds oxygen and argon and, for the rest,
    nitrogen; argon follows oxygen as in air."""
    argon = purity * constant("air_argon") / constant("air_oxygen")
    mass = (purity * constant("oxygen_molar_mass") + argon * 39.948
            + (1 - purity - argon) * 28.0134)
    return mass / NORMAL_VOLUME


def zeolite_per_flow(kg_per_column, columns, kg_per_hour, purity):
    """Zeolite of ALL columns (kg) per Nm3/h of product."""
    flow = kg_per_hour / product_density(purity)
    return kg_per_column * columns / flow


def us_minimum_efficiency(cfm, d=-15):
    """Least full-load package isentropic efficiency of an air-cooled
    fixed-speed lubricated rotary compressor, 10 CFR 431.345, Table 1.
    cfm is the volume flow at the inlet; the motor is included."""
    x = math.log(0.4719 * cfm)
    reference = -0.00928 * x ** 2 + 0.13911 * x + 0.27110
    return reference + (1 - reference) * d / 100


def strokes(cycle_time, hours, years):
    """Openings of one valve that opens once per cycle."""
    return hours * 3600 / cycle_time * years
# [end: derived]


def derived():
    f = {k: r["value"] for k, r in facts().items()}
    per_tonne = constant("oxygen_molar_mass") / NORMAL_VOLUME / 1000
    code = "companion/design/rules.py, from "
    rows = {
        "rule_feed_air_recovery": (
            recovery(f["rule_feed_air_air_factor"], 0.93), "",
            "recovery that an air factor of 11 means at 93 %",
            "Inmatec data sheets"),
        "rule_adsorbent_per_flow": (
            zeolite_per_flow(f["rule_adsorbent_column_mass"], 2,
                             f["rule_adsorbent_product_flow"], 0.9329),
            "kg/(Nm3/h)", "zeolite of both columns per Nm3/h of product, "
            "pilot plant at 93.3 %; the published bed size factor counts "
            "one column only", "Sulc and Kos 2023"),
        "rule_energy_small_unit_low": (
            f["rule_energy_small_unit_low"] * per_tonne, "kWh/Nm3",
            "low end of the small generator, per Nm3 of oxygen",
            "Sulc and Kos 2023"),
        "rule_energy_small_unit_high": (
            f["rule_energy_small_unit_high"] * per_tonne, "kWh/Nm3",
            "high end of the small generator, per Nm3 of oxygen",
            "Sulc and Kos 2023"),
        "rule_compressor_minimum_efficiency_300cfm": (
            us_minimum_efficiency(300), "",
            "least package isentropic efficiency allowed in the USA, "
            "air-cooled, fixed speed, 300 cfm (510 m3/h)",
            "10 CFR 431.345 (cfr431345)"),
        "rule_valves_strokes_per_year": (
            strokes(f["rule_valves_cycle_time"],
                    f["rule_valves_hours_per_year"], 1), "1/year",
            "openings of one valve in a year at the example cycle",
            "the assumed cycle"),
    }
    out = {}
    for key, (value, unit, note, source) in rows.items():
        if key in f:                       # the same fact in another unit
            key += "_per_nm3"
        out[key] = {"value": float(f"{value:.4g}"), "unit": unit,
                    "note": note, "tag": "computed", "source": code + source,
                    "retrieved": TODAY}
    return out


def records():
    return {**facts(), **derived()}


HEAD = """# Rules and typical values for sizing

Written by `companion/design/rules.py` from `rules.yml`; do not edit here.
`document` = read in the source named (keys of `references.bib`);
`assumed` = chosen or recalled; `computed` = calculated in `rules.py`.
A typical value checks a design, it does not replace the calculation.

"""

NOTES = """
## Read before use

- **Site limits.** WHO asks for full output from 10 to 40 C and up to 1000 m
  as a minimum. Herat (hot design 42 C, winter below 0 C) is outside
  the temperature range at both ends, and Kabul (1790 m) lies too high. The
  order must state the real site.
- **Energy.** 0.62 kWh/Nm3 is calculated compression work only; 1.2 is a
  whole plant; about 2.1 was measured on a very small unit. Never compare
  them without saying what is counted, at what pressure and what size.
- **VSA energy** (0.39) is for product at 2.7 psig. The booster is extra.
- **Zeolite.** One pilot plant gives about 15 kg per Nm3/h, both columns.
  No open source with the inventory of a hospital-size plant was found; the
  mass must come from the bed calculation.
- **Compressor efficiency.** 0.76 is an overall value from a data sheet
  quoted by Sulc and Kos; the US minimum includes the motor and package.
  The two have different bases.
- **Valves.** The service counts belong to one large butterfly valve of
  Valmet. No open rating of small angle-seat valves was found.
- **Dew point.** -46 C is at atmospheric pressure, +3 C of the dryer is at
  line pressure. The two numbers are not on one scale.
- **Not verified (paid standards):** ISO 7396-1, ISO 8573-1, ISO 10083, the
  pharmacopoeias in force, and the rules valid in Afghanistan.
- **HTM 02-01, Table 3** (diversified flows): the 2026 PDF prints rows such
  as `Qd = Qw [1 + (nW - 1)6]` that give flows far too high and look like
  lost fractions. They are not used here; only Table 2 and the operating-room
  rule of par. 4.51 are safe to quote.
"""


def markdown():
    lines = [HEAD + "| Key | Value | Unit | Meaning | Tag | Source |",
             "|---|---|---|---|---|---|"]
    for key, r in records().items():
        lines.append(f"| `{key}` | {r['value']:g} | {r['unit'] or '-'} | "
                     f"{r['note']} | {r['tag']} | {r['source']} |")
    return "\n".join(lines) + "\n" + NOTES


if __name__ == "__main__":
    with open(os.path.join(HERE, "rules.md"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write(markdown())
    for key, r in derived().items():
        print(f"{key:48}{r['value']:12g}  {r['unit']}")
