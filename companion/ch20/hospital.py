"""Chapter 20, lesson h: the demand of the running project, rebuilt from the formulas
of the chapter, tested against an exact distribution, and its uncertainty.

    python companion/ch20/hospital.py

Inputs (beds, fractions, flows) belong to companion/design/demand.py. Here every result is
calculated again from them with the relations of the lessons.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch20 import simultaneous as sim  # noqa: E402
from design import demand as D  # noqa: E402

KAPPA = 1.645                                    # 5 % of the normal distribution
UNIT = 0.06 * 273.15 / 293.15                    # L/min at 20 C -> Nm3/h


# [start: day]
def area(beds, u, v, winter=1.0, o=D.OCCUPANCY):
    """Mean flow and variance of one area: beds, fraction on oxygen, flow."""
    a = o * min(1, u * winter)
    return beds * a * v, beds * a * (1 - a) * v * v


def hour_flow(h, winter, years, change=None):
    """Mean flow of hour h (L/min) with leaks; `change` = {area name: factor}."""
    total = 0.0
    for x in D.AREAS:
        mean, _ = area(x.beds, x.fraction, x.flow, x.winter if winter else 1)
        mean *= 1 + x.swing * math.cos(2 * math.pi * (h - x.top) / 24)
        total += mean * (change or {}).get(x.name, 1)
    room = 3 * 20 + 4 * 6
    total += room * (1 if 8 <= h < 14 else 1 / 3 if 14 <= h < 18 else 0)
    return total * (1 + D.GROWTH)**years / (1 - D.LEAK)


def spread(winter, years, change=None):
    var = sum(area(x.beds, x.fraction, x.flow, x.winter if winter else 1)[1]
              * (change or {}).get(x.name, 1)**2 for x in D.AREAS)
    return math.sqrt(var * (1 + D.GROWTH)**years) / (1 - D.LEAK)


def basis(winter=True, years=D.YEARS, change=None):
    """Mean, busiest hour and hourly peak in Nm3/h."""
    day = [hour_flow(h, winter, years, change) for h in range(24)]
    return (UNIT * sum(day) / 24, UNIT * max(day),
            UNIT * (max(day) + KAPPA * spread(winter, years, change)))
# [end: day]


def model(kappa=KAPPA, fraction=None, occupancy=D.OCCUPANCY, growth=D.GROWTH, theatre=1.0, common=0.0,
          hour=13):
    """Design demand (Nm3/h) in one relation, eq-ch20-basis, with inputs that can be changed."""
    mean = var = 0.0
    for x in D.AREAS:
        m, v = area(x.beds, x.fraction * (fraction or {}).get(x.name, 1), x.flow, x.winter, occupancy)
        mean += m * (1 + x.swing * math.cos(2 * math.pi * (hour - x.top) / 24))
        var += v
    g = (1 + growth)**D.YEARS
    s = math.hypot(math.sqrt(g * var), common * g * mean) / (1 - D.LEAK)
    return UNIT * (g * (mean + theatre * 84) / (1 - D.LEAK) + kappa * s), s


def exact(winter=True):
    """Distribution of the patients' flow (1 L/min steps, first year, no wave)."""
    p = [1.0]
    for x in D.AREAS:
        a = D.OCCUPANCY * min(1, x.fraction * (x.winter if winter else 1))
        one = [0.0] * (x.beds * x.flow + 1)
        for j, q in enumerate(sim.binomial(x.beds, a)):
            one[j * x.flow] = q
        p = sim.convolve(p, one)
    return p


def hour_mean():
    """Mean flow of the ordinary day of the first year, L/min."""
    return sum(hour_flow(h, False, 0) for h in range(24)) / 24


def main() -> None:
    out = ["area              beds     a      m   mean    s    share of mean, variance"]
    rows = [(x, *area(x.beds, x.fraction, x.flow)) for x in D.AREAS]
    M, V = sum(r[1] for r in rows), sum(r[2] for r in rows)
    for x, m, v in rows:
        a = D.OCCUPANCY * x.fraction
        out.append(f"{x.name:16s}{x.beds:5d} {a:6.3f} {x.beds * a:6.2f} {m:6.1f} {math.sqrt(v):5.1f}"
                   f" {100 * m / M:8.0f} % {100 * v / V:6.0f} %")
    th = sum(D.theatres(h) for h in range(24)) / 24
    out += [f"patients {M:.1f} L/min, s = {math.sqrt(V):.1f}; theatres {th:.1f}; with leaks"
            f" {(M + th) / (1 - D.LEAK):.1f} L/min",
            f"users m = {sum(x.beds * D.OCCUPANCY * x.fraction for x in D.AREAS):.1f} of {sum(x.beds for x in D.AREAS)} beds"]
    wm = sum(area(x.beds, x.fraction, x.flow, x.winter)[0] for x in D.AREAS)
    out.append(f"winter: patients {wm:.1f} L/min; growth factor {(1 + D.GROWTH)**D.YEARS:.4f}")
    for name, w, y in (("ordinary", False, 0), ("winter", True, 0), ("design", True, D.YEARS)):
        a, b, c = basis(w, y)
        out.append(f"{name:9s} mean {a:.2f}  busiest hour {b:.2f}  peak {c:.2f} Nm3/h;"
                   f" s = {UNIT * spread(w, y):.2f}")
    day = [hour_flow(h, True, D.YEARS) for h in range(24)]
    s = spread(True, D.YEARS)
    top = max(day)
    out.append(f"busiest hour {day.index(top)}: {top:.1f} L/min, s = {s:.1f}, peak {top + KAPPA * s:.1f};"
               f" with kappa 2.326: {UNIT * (top + 2.326 * s):.1f} Nm3/h")
    pat = sum(area(x.beds, x.fraction, x.flow, x.winter)[0]
              * (1 + x.swing * math.cos(2 * math.pi * (13 - x.top) / 24)) for x in D.AREAS)
    out += [f"  patients at 13 h in winter {pat:.1f}; with theatres {pat + 84:.1f} L/min",
            f"  cylinders of 6.91 Nm3 per ordinary day: {24 * basis(False, 0)[0] / sim.cylinder(50, 151, 11):.0f}"]
    ev = sum(n * q for n, q, _ in D.EVENT)
    out.append(f"short event {ev} L/min = {UNIT * ev:.1f} Nm3/h; 15 min: {UNIT * ev / 4:.2f} Nm3")
    tail = [0.5 * math.erfc((top + KAPPA * s - q) / s / math.sqrt(2)) for q in day]
    out.append(f"share of the design day above the peak: {100 * sum(tail) / 24:.2f} %")
    p = exact()
    m, v = sim.moments(p)
    lim = m + KAPPA * math.sqrt(v)
    out += [f"exact, winter, first year: mean {m:.1f}, s {math.sqrt(v):.1f};"
            f" 5 % level {sim.level(p, .05)}, normal {lim:.1f} L/min;"
            f" P(above normal level) {sum(q for i, q in enumerate(p) if i > lim):.4f}",
            f"   without independence (all s added): "
            f"{sum(math.sqrt(area(x.beds, x.fraction, x.flow, x.winter)[1]) for x in D.AREAS):.1f} L/min"]
    # two choices of the model: winters that differ, and the hour at its middle
    b2, s2 = model(common=.15)
    out += [f"winters that differ by s_G = 0.15: s {s2:.1f} L/min, level {b2:.1f} Nm3/h",
            f"wave taken at 13:30: {model(hour=13.5)[0]:.1f} Nm3/h"]
    lost = math.exp(-KAPPA**2 / 2) / math.sqrt(2 * math.pi)
    out.append(f"mean shortage when the level is passed: {s:.1f} x ({lost:.4f}/0.05 - 1.645) ="
               f" {s * (lost / .05 - KAPPA):.1f} L/min = {UNIT * s * (lost / .05 - KAPPA):.2f} Nm3/h;"
               f" six hours {6 * UNIT * s * (lost / .05 - KAPPA):.1f} Nm3")
    wp = sum(area(x.beds, x.fraction, x.flow, x.winter)[1] for x in D.AREAS)
    out.append(f"winter variance {wp:.0f} (L/min)^2; users in winter"
               f" {sum(area(x.beds, x.fraction, 1, x.winter)[0] for x in D.AREAS):.1f}")
    res = []
    for cap in (1, 2):                           # fraction of intensive care kept at 1, or free to pass it
        var = 0.0
        for x in D.AREAS:
            a = x.fraction * x.winter * (1 + x.swing * math.cos(2 * math.pi * (13 - x.top) / 24))
            a = D.OCCUPANCY * min(cap, a)
            var += x.beds * a * (1 - a) * x.flow**2
        sh = math.sqrt(var * (1 + D.GROWTH)**D.YEARS) / (1 - D.LEAK)
        res.append(f"s {sh:.1f}, demand {UNIT * KAPPA * (sh - s):+.2f} Nm3/h")
    out.append("wave of hour 13 also in the variance: " + "; without the cap at 1: ".join(res))
    v1 = sum(area(x.beds, x.fraction, x.flow)[0] for x in D.AREAS)
    n1 = sum(area(x.beds, x.fraction, 1)[0] for x in D.AREAS)
    v2 = sum(area(x.beds, x.fraction, x.flow)[0] * x.flow for x in D.AREAS)
    r = math.sqrt(v2 / n1) / (v1 / n1)
    out.append(f"rms/mean flow of a patient {r:.2f}; 14-day mean flow known to"
               f" {100 * r * sim.mean_error(38, 4, 14):.0f} %, 90 days {100 * r * sim.mean_error(38, 4, 90):.1f} %")
    # uncertainty: one factor at a time, relative standard uncertainty 30 %
    base = basis()[2]
    out.append(f"peak {base:.2f}; effect of +30 % on the flow of one area (Nm3/h):")
    eff = {}
    for x in D.AREAS:
        eff[x.name] = basis(change={x.name: 1.3})[2] - base
    u = math.sqrt(sum(e * e for e in eff.values()))
    out += [f"  {k:16s} {e:+.2f}  share of u^2 {100 * e * e / u**2:.0f} %" for k, e in eff.items()]
    out.append(f"combined standard uncertainty {u:.2f} Nm3/h = {100 * u / base:.0f} %;"
               f" linear sum {sum(eff.values()):.2f}")
    k = 1.3
    ic = next(x for x in D.AREAS if x.name == "intensive care")
    at13 = ic.beds * D.OCCUPANCY * ic.flow * (1 + ic.swing * math.cos(math.pi / 3))
    var = spread(True, D.YEARS, {ic.name: k})
    out.append(f"  by hand, intensive care: mean at 13 h {at13:.1f}, +{.3 * at13 * 1.219 / .95:.1f}; s {s:.1f} -> {var:.1f}")
    fr = [model(fraction={x.name: .7})[0] - base for x in D.AREAS]
    gr = [model(growth=v)[0] - base for v in (.01, .03)]
    oc = [model(occupancy=v)[0] - base for v in (.80, .90)]
    parts = {"flows": u, "fractions": math.sqrt(sum(e * e for e in fr)), "growth": (gr[1] - gr[0]) / 2,
             "theatre flow": model(theatre=1.3)[0] - base, "occupancy": (oc[1] - oc[0]) / 2}
    full = math.sqrt(sum(e * e for e in parts.values()))
    out += [f"  growth 1 % and 3 %: {gr[0]:+.2f} {gr[1]:+.2f}; occupancy 0.80 and 0.90: {oc[0]:+.2f} {oc[1]:+.2f}",
            f"  fraction of intensive care 0.7: {fr[1]:+.2f}",
            "all inputs: " + ", ".join(f"{n} {e:.2f} ({100 * e * e / full**2:.0f} %)" for n, e in parts.items()),
            f"combined, all inputs: {full:.2f} Nm3/h = {100 * full / base:.0f} %"]
    half = dict(eff)
    half["intensive care"] /= 3
    u2 = math.sqrt(sum(e * e for e in half.values()))
    out.append(f"  after measuring intensive care to 10 %: {u2:.2f} Nm3/h;"
               f" all inputs {math.sqrt(full**2 - u**2 + u2**2):.2f}")
    for f in (3.2, 15, 30):
        z = basis(change={"intensive care": f / 15})
        o = basis(False, 0, {"intensive care": f / 15})
        out.append(f"intensive care {f} L/min: ordinary mean {o[0]:.1f}, design peak {z[2]:.1f} Nm3/h;"
                   f" per bed {o[0] * 8760 / 200:.0f} Nm3/yr")
    out.append(f"Leicester Royal Infirmary: 570.8 L/min / 942 beds = {570.8 / 942:.2f}; ours"
               f" {hour_mean():.0f}/200 = {hour_mean() / 200:.2f} L/min per bed, {hour_mean() / 200 / (570.8 / 942):.1f} times")
    vendor = 200 * 10 * UNIT
    out += [f"200 beds x 10 L/min = {vendor:.1f} Nm3/h; = {vendor / base:.1f} times the peak;"
            f" ordinary mean/peak {basis(False, 0)[0] / base:.2f}",
            f"outbreak: extra {40 * (.75 * 10 + .25 * 30) / .95:.0f} L/min ="
            f" {UNIT * 600 / .95:.1f} Nm3/h; total {UNIT * D.emergency():.1f}"]
    write_output(__file__, "h_hospital", sim.fold(out))
    lo = [UNIT * hour_flow(h, False, 0) for h in range(24)]
    hi = [UNIT * q for q in day]
    sim.save("ch20-hospital.csv", "hour,ordinary,design,level",
             [(h, lo[h % 24], hi[h % 24], hi[h % 24] + KAPPA * UNIT * s) for h in range(25)])


if __name__ == "__main__":
    main()
