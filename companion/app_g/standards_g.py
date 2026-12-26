"""Appendix G: the standards register and its numbers.

    python companion/app_g/standards_g.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402

ROOT = os.path.join(HERE, "..", "..")
DATA = os.path.join(ROOT, "diagrams", "data")
PRINTED = os.path.join(ROOT, "appendices", "G")
RUN = date(2026, 12, 9)                   # run date of the ISO Open Data file
CHECKED = date(2026, 12, 24)
BANDS = (0, 3, 6, 9, 12, 16, 27)
YEAR = 365.25


def table(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


# ---- how long an edition lives
def lives():
    """(age in years at the end or at RUN, 1 if a new edition ended it)."""
    d = date.fromisoformat
    return [(((d(r["ended"]) if r["ended"] else RUN) - d(r["published"])).days / YEAR, int(bool(r["ended"])))
            for r in table("iso_lives.csv")]


def amended_lives():
    """(age now or at the end, [ages at which an amendment appeared]) for the same editions."""
    d = date.fromisoformat
    out = []
    for (t, _), r in zip(lives(), table("iso_lives.csv")):
        at = [(d(x) - d(r["published"])).days / YEAR for x in r["amended"].split()]
        out.append((t, [a for a in at if a < t]))
    return out


def rates_with_amendments(bands=BANDS):
    """As rates(), but an amendment also counts as a change of the text."""
    out = []
    for (a, b, ended, years, _), n in zip(rates(lives(), bands), (
            sum(1 for _, at in amended_lives() for x in at if a < x <= b) for a, b in zip(bands, bands[1:]))):
        out.append((a, b, ended + n, years, (ended + n) / years))
    return out


# [start: rate]
def rate(data, a, b):
    """Ended editions per edition-year between the ages a and b."""
    ended = sum(1 for t, e in data if e and a < t <= b)
    years = sum(max(0.0, min(t, b) - a) for t, e in data)
    return ended, years, ended / years
# [end: rate]


def rates(data, bands=BANDS):
    return [(a, b, *rate(data, a, b)) for a, b in zip(bands, bands[1:])]


def survival(data, age, bands=BANDS):
    """exp(-sum of rate x time spent in each band)."""
    return math.exp(-sum(h * max(0.0, min(age, b) - a) for a, b, _, _, h in rates(data, bands)))


def list_risk(data, ages, dt):
    """Chance that at least one row is replaced within dt, with the rate of each row changing as it grows older."""
    return 1 - math.prod(survival(data, a + dt) / survival(data, a) for a in ages if a + dt < BANDS[-1])\
        * math.exp(-dt * sum(rates(data)[-1][4] for a in ages if a + dt >= BANDS[-1]))


def kaplan_meier(data, age):
    """Second route: a product over the single end dates, no bands and no rate."""
    s = 1.0
    for t in sorted({t for t, e in data if e and t <= age}):
        s *= 1 - sum(1 for u, e in data if e and u == t) / sum(1 for u, _ in data if u >= t)
    return s


def rate_at(age, table_of_rates):
    return next(h for a, b, _, _, h in table_of_rates if a <= age < b or b == BANDS[-1])


def interval(h, risk):
    """Time after which a row has changed with probability `risk`."""
    return -math.log(1 - risk) / h


# ---- purity
def ceiling():
    """Oxygen fraction when all nitrogen is removed and argon is kept."""
    o, ar = constant("air_oxygen"), constant("air_argon")
    return o / (o + ar)


def blend(y1, y2, wanted):
    """Molar share of gas 2 that gives the fraction `wanted`."""
    return (wanted - y1) / (y2 - y1)


# ---- pressure times volume (Directive 2014/68/EU, Annex II, tables 1 and 2, read off the charts)
LIMITS = {1: (25, 50, 200, 1000), 2: (50, 200, 1000, 3000)}


def category(ps, volume, group):
    """Vessel for gas: ps in bar (gauge), volume in litres above 1. 0 = below the categories."""
    if ps <= .5 or volume <= 1:
        raise ValueError("outside the part of the chart that is coded here")
    low, one, two, three = LIMITS[group]
    x = ps * volume
    if x <= low:
        return 0
    if group == 2 and x > three and ps <= 4:
        return 3
    return 1 + sum(x > limit for limit in (one, two, three))


def stored(ps, volume):
    """Internal energy above that of the same volume at atmospheric pressure, J (ps bar, volume L)."""
    return ps * 1e5 * volume * 1e-3 / (constant("air_heat_capacity_ratio") - 1)


def expansion_work(ps, volume):
    """Work on the surroundings beyond pushing the atmosphere back, isentropic, J."""
    g, p0 = constant("air_heat_capacity_ratio"), constant("standard_sea_level_pressure")
    p, v = p0 + ps * 1e5, volume * 1e-3
    v2 = v * (p / p0) ** (1 / g)
    return (p * v - p0 * v2) / (g - 1) - p0 * (v2 - v)


def useful_share(ps):
    """expansion_work / stored in closed form; r = ratio of the absolute pressures."""
    g, p0 = constant("air_heat_capacity_ratio"), constant("standard_sea_level_pressure")
    r = 1 + ps * 1e5 / p0
    return 1 - g * (r ** (1 / g) - 1) / (r - 1)


def simple_vessel(ps, volume):
    """Limits of pressure and size in Article 1 of Directive 2014/29/EU (air or nitrogen, welded, made in series)."""
    return .5 < ps <= 30 and ps * volume <= 10000


# ---- the register
STAGE = {9093: "جاری؛ پس از بازبینی تأیید شده", 9092: "جاری؛ در حال بازنگری", 6060: "جاری",
         6000: "هنوز جاری نیست؛ در دست انتشار", 9599: "باطل‌شده"}
FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
CAPTION = {
    "gas": "کیفیت اکسیژن و ساخت آن", "plant": "واحد، شبکه لوله‌کشی و قطعه‌های آن",
    "clean": "پاکیزگی برای اکسیژن، ماده، آتش و هوای فشرده", "vessel": "مخزن، شیر اطمینان و سیلندر",
    "weld": "جوشکاری، لحیم سخت و آزمون غیرمخرب", "elec": "برق، کنترل و هشدار",
    "quality": "کیفیت، خطر، آزمایشگاه و کمپرسور"}


def current_iso():
    iso = {r["reference"]: r for r in table("iso_records.csv")}
    return iso, [r for r in table("register.csv") if r["source"] == "isoopen"]


def supplements(reference, iso):
    """Published amendments and corrigenda of an ISO standard, as Persian text for the state column."""
    amd, cor = ([r["reference"].split("/")[-1] for r in iso.values() if r["reference"].startswith(f"{reference}/{k} ")
                 and r["published"]] for k in ("Amd", "Cor"))
    parts = [f"{word} {'، '.join(f'[{x}]{{.ltr}}' for x in found)}"
             for word, found in (("اصلاحیه", amd), ("تصحیح", cor)) if found]
    return f"؛ همراه با {' و '.join(parts)}" if parts else ""


def join_register():
    """Every ISO row of register.csv must agree with the Open Data file."""
    iso, rows = current_iso()
    bad = [r["designation"] for r in rows if r["designation"] not in iso
           or (iso[r["designation"]]["edition"], iso[r["designation"]]["published"]) != (r["edition"], r["published"])]
    if bad:
        raise ValueError(f"register.csv disagrees with iso_records.csv: {bad}")
    return iso


def print_tables():
    iso = join_register()
    os.makedirs(PRINTED, exist_ok=True)
    for group, caption in CAPTION.items():
        lines = ["<!-- written by companion/app_g/standards_g.py from register.csv: do not edit -->", "",
                 "| شناسه | موضوع و کاربرد در این کتاب | ویرایش و وضعیت |",
                 "|------------------|------------------------------|---------------------|"]
        for r in table("register.csv"):
            if r["group"] != group:
                continue
            if r["source"] == "isoopen":
                x = iso[r["designation"]]
                state = f"ویرایش {r['edition']}؛ {STAGE[int(x['stage'])]}".translate(FA)
                state += supplements(r["designation"], iso)
            else:
                numbered = r["edition"] and not r["edition"].startswith(("M", "33", "13")) \
                    and r["edition"] not in r["designation"] and not r["designation"].startswith(("ASTM", "GOST", "Dir"))
                state = (f"ویرایش {r['edition'].replace('.', '٫')}؛ ".translate(FA) if numbered else "") + r["state_fa"]
                state += f" [@{r['source']}]" if r["source"] else ""
            use = r["use_fa"]
            for latin in ("CGA G-4.1", "CGA G-4.4", "ASME"):
                use = use.replace(latin, f"[{latin}]{{.ltr}}")
            name = r["designation"].replace("+AMD", " +AMD").replace("/Amd", " /Amd")
            lines.append(f"| [{name}]{{.ltr}} | {r['title_fa']}. {use} | {state} |")
        lines += ["", f": {caption} {{#tbl-app-g-{group}}}", ""]
        with open(os.path.join(PRINTED, f"_G-t-{group}.qmd"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines))


def main():
    data = lives()
    bands = rates(data)
    total = sum(e for _, e in data) / sum(t for t, _ in data)
    write_output(__file__, "d_lives", [
        f"{len(data) + len(table('iso_left_out.csv'))} editions published, {len(table('iso_left_out.csv'))} withdrawn"
        " without a usable date and left out",
        f"{len(data)} editions of 4 committees published 2000-2026, {sum(e for _, e in data)} ended",
        *[f"age {a:2d}-{b:2d}: {n:3d} ended / {y:6.1f} years = {h:.4f} /y; in a year {100 * (1 - math.exp(-h)):4.1f} %"
          for a, b, n, y, h in bands],
        f"one rate for all ages: {total:.4f} /y",
        *[f"still current at age {t:2d}: bands {survival(data, t):.3f}, Kaplan-Meier {kaplan_meier(data, t):.3f},"
          f" one rate {math.exp(-total * t):.3f}" for t in (3, 6, 9, 12, 16)],
        "with amendments counted as a change too:",
        *[f"age {a:2d}-{b:2d}: {n:3d} changes / {y:6.1f} years = {h:.4f} /y" for a, b, n, y, h in rates_with_amendments()],
        *[f"interval for 5 %: age {a}-{b}: {interval(h, .05):.2f} y" for a, b, _, _, h in bands]])
    fine = rates(data, (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20))
    with open(os.path.join(DATA, "app-g-rate.csv"), "w", newline="\n") as fh:
        fh.write("age,percent\n" + "".join(f"{(a + b) / 2},{100 * h:.3f}\n" for a, b, _, _, h in fine))
    with open(os.path.join(DATA, "app-g-bands.csv"), "w", newline="\n") as fh:
        fh.write("age,percent\n" + "".join(f"{a},{100 * h:.3f}\n" for a, _, _, _, h in bands)
                 + f"20,{100 * bands[-1][4]:.3f}\n")

    iso, rows = current_iso()
    live = [r for r in rows if r["published"] and iso[r["designation"]]["stage"] in ("9093", "9092", "6060")
            and "/Amd" not in r["designation"]]
    ages = [(CHECKED - date.fromisoformat(r["published"])).days / YEAR for r in live]
    hs = [rate_at(a, bands) for a in ages]
    ahead = [r["designation"] for r in live if iso[r["designation"]]["stage"] == "9092"]
    both = sum(rate_at(a, rates_with_amendments()) for a in ages)
    write_output(__file__, "d_register", [
        f"{len(table('register.csv'))} rows, {len(live)} current ISO standards, mean age {sum(ages) / len(ages):.1f} y",
        f"opened at the publisher {sum(r['opened'] == 'yes' for r in table('register.csv'))}, second hand"
        f" {sum(r['opened'] == 'second' for r in table('register.csv'))}, not opened {sum(r['opened'] == 'no' for r in table('register.csv'))}",
        *[f"  {r['designation']:22s} {a:5.1f} y  rate {h:.3f}" for r, a, h in zip(live, ages, hs)],
        "rows in each age band: " + ", ".join(f"{a}-{b}: {sum(rate_at(x, bands) == h for x in ages)}" for a, b, _, _, h in bands),
        f"sum of rates {sum(hs):.3f} /y: a new edition in a year {100 * (1 - math.exp(-sum(hs))):.0f} %, in 3"
        f" months {100 * (1 - math.exp(-sum(hs) / 4)):.0f} %",
        f"interval for 10 % on the whole list {365.25 * interval(sum(hs), .1):.0f} days",
        f"rates that change with age: in a year {100 * list_risk(data, ages, 1):.0f} %, in 3 months"
        f" {100 * list_risk(data, ages, .25):.0f} %",
        f"with amendments counted: sum {both:.3f} /y, in a year {100 * (1 - math.exp(-both)):.0f} %, 10 % after"
        f" {365.25 * interval(both, .1):.0f} days",
        "published amendments and corrigenda of register rows:", *[f"  {k}" for k in iso if "/" in k.replace("ISO/", "")],
        f"revision already announced: {len(ahead)} of {len(live)}:", *[f"  {x}" for x in ahead]])

    y = ceiling()
    write_output(__file__, "c_purity", [
        f"ceiling {100 * y:.2f} % oxygen; argon {100 * (1 - y):.2f} %",
        f"99.5 % leaves 0.5 % for all other gases; argon alone is {100 * (1 - y) / .5:.1f} times that",
        f"argon that must be removed for 99.5 %: "
        f"{100 * (1 - constant('air_oxygen') * .005 / .995 / constant('air_argon')):.1f} %",
        f"oxygen if 10 % of the argon is held back too: {100 / (1 + .9 * constant('air_argon') / constant('air_oxygen')):.1f} %",
        f"blend of 93 % and 99.5 % to 95 %: share of the second {blend(93, 99.5, 95):.3f}"])

    vessels = [("air receiver", 8, 800, 2), ("small tank", 8, 100, 2), ("product tank", 5, 500, 2),
               ("product tank", 5, 500, 1), ("example 2", 6, 400, 2), ("example 2", 6, 400, 1),
               ("low pressure", 3.5, 1500, 2)]
    write_output(__file__, "e_vessel", [
        *[f"{n:12s} PS {p:4.1f} V {v:4d} PS.V {p * v:5.0f} group {g}: category {category(p, v, g)};"
          f" {stored(p, v) / 1e3:5.0f} kJ" for n, p, v, g in vessels],
        *[f"limit {x:5d} bar.L = {stored(1, x) / 1e3:6.1f} kJ" for x in (25, 50, 200, 1000, 3000)],
        f"car of 1000 kg lifted by 750 kJ: {750e3 / (1000 * constant('standard_gravity')):.0f} m",
        *[f"PS {p:4.1f} bar: expansion work / stored energy {expansion_work(p, 100) / stored(p, 100):.3f}"
          for p in (.5, 4, 8, 150)],
        *[f"inside the pressure and size limits of 2014/29/EU: {p} bar, {v} L: {simple_vessel(p, v)}"
          for p, v in ((8, 100), (8, 800), (3.5, 1500), (30, 400))]])

    h2 = {k: rate_at(k, bands) for k in (2, 7, 14)}
    three = sum(h2.values())
    write_output(__file__, "m_examples", [
        f"rows of age 2, 7, 14: rates {', '.join(f'{x:.4f}' for x in h2.values())}, sum {three:.4f}",
        f"  one year {100 * (1 - math.exp(-three)):.1f} %, one rate {100 * (1 - math.exp(-3 * total)):.1f} %",
        f"  share of the youngest row {100 * h2[2] / three:.1f} %",
        f"exercise: 10 rows of age 7, half a year {100 * (1 - math.exp(-10 * h2[7] / 2)):.0f} %",
        f"exercise: 10 rows of age 2, half a year {100 * (1 - math.exp(-10 * h2[2] / 2)):.0f} %",
        f"exercise: age 7, risk 10 %: {interval(h2[7], .1):.2f} y",
        f"three rows, risk 5 %: {interval(three, .05):.2f} y",
        f"exercise: argon ceiling with 1 % nitrogen left: {99 * ceiling():.1f} %",
        f"0.5 % nitrogen left, shown as 100 minus nitrogen: true oxygen {99.5 * ceiling():.1f} %",
        f"exercise: difference of the two rates {bands[2][4] - bands[0][4]:.4f}, standard uncertainty"
        f" {math.hypot(bands[0][4] / math.sqrt(bands[0][2]), bands[2][4] / math.sqrt(bands[2][2])):.4f}",
        f"exercise: relative uncertainty of the first and third band {1 / math.sqrt(16):.2f} {1 / math.sqrt(131):.2f}"])
    print_tables()


if __name__ == "__main__":
    main()
