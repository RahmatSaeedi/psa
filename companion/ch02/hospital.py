"""Chapter 2: the three sources for the hospital, with the project's own numbers.

    python companion/ch02/hospital.py
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import sources as S  # noqa: E402
from bookdata import publish, read  # noqa: E402
from lessons import save, table  # noqa: E402

NAMES = ("cylinder", "lox", "psa")
RANGES = [("p_cyl", 3.8, 25), ("p_lox", 0.4, 1.7), ("k", 3300, 10000), ("km", 100, 1000), ("r", 0.03, 0.15),
          ("p_grid", 0.09, 0.36), ("life", 5, 15), ("outage", 0, 0.5), ("m", 0.05, 0.10), ("stop", 0.0, 0.10),
          ("energy", 1.0, 2.0)]


def project():
    """(product flow, capacity, kWh/Nm3 of product). The demand of ch 20 is product gas; the energy is the
    published typical value, because this comparison is made before the design (chapter 29 calculates the plant)."""
    return (read("design", "demand_base_average"), read("design", "plant_capacity"), read("design", "rule_energy_specific_typical"))


DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
LABEL = {
    "p_cyl": "قیمت سیلندر: 3.8 تا 25 دلار", "p_lox": "قیمت مایع: 0.4 تا 1.7 دلار بر $\\mathrm{Nm^3}$",
    "k": "قیمت دستگاه ($k$): 3300 تا 10000 دلار", "km": "فاصله کارخانه مایع: 100 تا 1000 کیلومتر",
    "r": "نرخ تنزیل: 3 تا 15 درصد", "p_grid": "برق شبکه: 0.09 تا 0.36 دلار", "life": "عمر دستگاه: 5 تا 15 سال",
    "outage": "سهم دیزل: 0 تا 50 درصد", "m": "نگه‌داری: 5 تا 10 درصد", "stop": "اکسیژن زمان توقف: 0 تا 10 درصد",
    "energy": "انرژی ویژه: 1 تا 2 $\\mathrm{kWh/Nm^3}$"}


def write_tex(name, lines):
    path, text = os.path.join(DATA, name), "% written by companion/ch02/hospital.py\n" + "\n".join(lines) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return                                            # unchanged: the figure stays fresh
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)


def marks(demand, u, x, y, low, high):
    """low, high: demands at which the liquid becomes, and stops being, the cheapest source."""
    ends = [(0, low, "c1", "سیلندر"), (low, high, "c4", "مایع"), (high, 43, "c3", "تولید در محل")]
    write_tex("ch02-breakeven-marks.tex", [
        rf"\draw[cInkB, densely dashed] (axis cs:{demand:.3f},0)--(axis cs:{demand:.3f},2.55);",
        rf"\node[anchor=south, text=cInk] at (axis cs:{demand:.3f},2.55) {{تقاضای بیمارستان}};",
        *[rf"\fill[cInk] (axis cs:{demand:.3f},{u[n]:.4f}) circle (1.6pt);" for n in NAMES],
        rf"\draw[cInk, thick, fill=white] (axis cs:{x:.3f},{y:.4f}) circle (2.4pt);",
        rf"\draw[cInkB] (axis cs:{x:.3f},{y + .06:.4f})--(axis cs:{x + 1:.3f},2.95)"
        r" node[anchor=west, text=cInk, fill=white, inner sep=1.5pt] {برابری سیلندر و تولید در محل};",
        *[rf"\fill[{c}!70] (axis cs:{a:.3f},0) rectangle (axis cs:{b:.3f},0.07);" for a, b, c, _ in ends],
        *[rf"\node[anchor=south, text=cInk, font=\footnotesize, inner sep=1pt] at (axis cs:{(a + b) / 2:.3f},0.09) {{{s}}};"
          for a, b, _, s in ends[:2]],
        r"\node[anchor=south, text=cInk, font=\footnotesize, inner sep=1pt] at (axis cs:29,0.09) {ارزان‌ترین منبع: تولید در محل};"])


def tornado(bars, base):
    order = sorted(bars["cylinder"], key=lambda k: max(abs(bars[n][k][4] - bars[n][k][3]) for n in bars))
    for n, colour in (("cylinder", "c1"), ("lox", "c4")):
        lines = [rf"\draw[cInkB, densely dashed] (axis cs:{base[n]:.4f},0.4)--(axis cs:{base[n]:.4f},{len(order) + .6});",
                 rf"\draw[cInk, line width=1pt] (axis cs:0,0.4)--(axis cs:0,{len(order) + .6});"]
        for i, k in enumerate(order, 1):
            lo, hi = sorted(bars[n][k][3:5])
            if hi - lo > 1e-6:
                lines.insert(0, rf"\fill[{colour}!70] (axis cs:{lo:.4f},{i - .3:.1f}) rectangle (axis cs:{hi:.4f},{i + .3:.1f});")
        write_tex(f"ch02-tornado-{n}.tex", lines)
    write_tex("ch02-tornado-labels.tex", [
        rf"\node[anchor=west, text=cInk] at (axis cs:0,{i}) {{{LABEL[k]}}};" for i, k in enumerate(order, 1)])


def rulings(b, D, cap, energy, e_plant, c, u):
    """Numbers asked for by the reviews: what each doubtful input is worth."""
    stop, grid = read("design", "outage_hours_generation") / 8760, read("design", "grid_outage_fraction")
    own = dict(b, stop=stop, outage=grid)
    cost = lambda bb, e: S.unit_cost(S.annual(bb, D, cap, e)["psa"], D)  # noqa: E731
    noroad = S.unit_cost(S.annual(dict(b, km=0), D, cap, energy)["lox"], D)
    gas, load = D / b["y_sup"], 20000 / S.RHO_N
    rent = b["rent"] / (8760 * gas)
    gap = b["p_cyl"] / b["usable"] - b["p_lox"]
    return [
        f"stops {100 * stop:.2f} % and diesel {100 * grid:.0f} % of the project: psa {cost(own, energy):.4f}; "
        f"with the calculated energy too {cost(own, e_plant):.4f}",
        f"plant for 110000 USD in all: psa {cost(dict(b, k=110000 / cap), energy):.4f}",
        f"liquid without the added road {noroad:.4f} USD/Nm3",
        f"tank rent {rent:.4f} USD per Nm3 of gas; liquid cheaper than cylinder up to {gap * load / 2 / b['cost_km']:.0f} km, "
        f"with the rent {(gap - rent) * load / 2 / b['cost_km']:.0f} km",
        f"cylinders for the stops: {100 * b['stop'] * c['cylinder'][1] / c['psa'][1]:.1f} % of the variable, "
        f"{100 * b['stop'] * c['cylinder'][1] / u['psa']:.1f} % of the unit cost",
        f"capital and maintenance {100 * b['k'] * cap * (S.crf(b['r'], b['life']) + b['m']) / (8760 * D) / u['psa']:.0f} % of the unit cost; "
        f"slope to k {cap * (S.crf(b['r'], b['life']) + b['m']) / (8760 * D):.3e}",
        f"life 5 years adds {b['k'] * cap * (S.crf(b['r'], 5) - S.crf(b['r'], b['life'])) / (8760 * D):.4f} USD/Nm3"]


def project_power(flow):
    """Electric power of the project plant at the mean product flow (chapter 29), split as in the lesson:
    (P_comp loaded, share of loaded time z, idle share x0, P_rest, kWh/Nm3)."""
    from design import equipment
    run, x0 = equipment.energy(flow / read("design", "train_capacity")), read("design", "compressor_idle_share")
    z = run["loaded"]
    return run["screw"] / (z + (1 - z) * x0), z, x0, run["power"] - run["screw"], run["specific"]


def compare43(b, flow, cap, e_plant):
    """From the estimate of this chapter to the levelised cost of chapter 43, one change at a time."""
    d = {k: read("design", k) for k in (
        "cost_plant_unit", "cost_liquid_unit", "cost_liquid_unit_delivered", "cost_cylinder_unit", "manifold_cylinder_gas",
        "cost_oxygen_discounted", "cost_annuity_factor", "backup_volume", "manifold_cylinder_count", "backup_duration_day",
        "generator_size")}
    D = flow * b["y_psa"]
    mean = d["cost_oxygen_discounted"] / d["cost_annuity_factor"] / 8760
    own = dict(b, stop=read("design", "outage_hours_generation") / 8760, outage=read("design", "grid_outage_fraction"))
    at14 = dict(own, usable=d["manifold_cylinder_gas"])
    # the reserve cylinders are bought for the demand D of today, whatever the demand dem that shares the fixed cost
    row = lambda bb, dem: [S.unit_cost(S.annual(bb, D, cap, e_plant)[n], dem) for n in ("psa", "lox", "cylinder")]  # noqa: E731
    out = ["bridge to chapter 43 (psa, liquid, cylinder; USD/Nm3), energy of the first year kept"]
    for name, bb, dem in (("this chapter", b, D), ("project values of stops and diesel", own, D), ("cylinder emptied to 14 bar", at14, D),
                          (f"discounted mean demand {mean:.2f} Nm3/h oxygen", at14, mean)):
        out.append(f"  {name}: " + ", ".join(f"{x:.4f}" for x in row(bb, dem)))
    out.append(f"  chapter 43: {d['cost_plant_unit']:.3f}, {d['cost_liquid_unit']:.3f} (delivered price "
               f"{d['cost_liquid_unit_delivered']:.3f}), {d['cost_cylinder_unit']:.3f}")
    out.append(f"cylinder to 14 bar {d['manifold_cylinder_gas']:.3f} Nm3, {100 * (1 - d['manifold_cylinder_gas'] / b['usable']):.1f} % less; "
               f"backup of the design {d['backup_volume']:.0f} Nm3 = {d['manifold_cylinder_count']:.0f} cylinders = "
               f"{d['backup_duration_day']:.1f} h of the design-day mean; generator {d['generator_size']:.0f} kVA")
    litres = read("design", "generator_fuel_flow") / read("design", "load_generator_active")
    out.append(f"fuel of chapter 29: {litres:.3f} L/kWh against {b['litres_kwh']:.3f}; mean price of electricity "
               f"{b['outage'] * b['p_diesel'] * (1 - litres / b['litres_kwh']):.4f} USD/kWh lower")
    return out


def main(flow=None, cap=None, energy=None):
    if flow is None:
        flow, cap, energy = project()
    b = S.base()
    D = flow * b["y_psa"]                                 # contained oxygen
    c = S.annual(b, D, cap, energy)
    u = {n: S.unit_cost(c[n], D) for n in NAMES}
    gas = D / b["y_sup"]
    el = energy * S.electricity_price(b) / b["y_psa"]
    capital = b["k"] * cap
    lines = [
        f"product flow {flow:.2f}, capacity {cap:.2f} Nm3/h, energy {energy:.3f} kWh/Nm3; oxygen {D:.3f} Nm3/h",
        f"oxygen of a year {8760 * D:.0f} Nm3; capacity factor {flow / cap:.3f}",
        f"supplied gas {gas:.2f} Nm3/h = {S.cylinders_per_day(gas, b['usable']):.1f} cylinders a day",
        f"puzzle: {energy:.2f} x {b['p_grid']:.4f} = {energy * b['p_grid']:.4f} USD per Nm3 of product; cylinder "
        f"{b['p_cyl'] / b['usable']:.4f}; ratio {b['p_cyl'] / b['usable'] / (energy * b['p_grid']):.2f}",
        f"reserve: {D * b['reserve']:.0f} Nm3 = {D * b['reserve'] / b['usable'] / b['y_sup']:.0f} cylinders, "
        f"{D * b['reserve'] / b['usable'] / b['y_sup'] * b['own'] * S.crf(b['r'], b['own_life']):.0f} USD/yr",
        f"capital {capital:.0f}; crf {S.crf(b['r'], b['life']):.4f}: {capital * S.crf(b['r'], b['life']):.0f} USD/yr; "
        f"maintenance {capital * b['m']:.0f} USD/yr",
        f"electricity {el:.4f}, with stops {(1 - b['stop']) * el:.4f} + {b['stop'] * c['cylinder'][1]:.4f} USD/Nm3 O2",
        "source      fixed USD/yr  variable USD/Nm3  total USD/yr  unit USD/Nm3",
        *[f"{n:10s} {c[n][0]:12.0f} {c[n][1]:12.4f} {u[n] * 8760 * D:14.0f} {u[n]:12.4f}" for n in NAMES],
        f"ratio cylinder / psa {u['cylinder'] / u['psa']:.2f}; real cost over electricity alone "
        f"{u['psa'] / (energy * b['p_grid']):.2f}",
    ]
    for one, two in (("cylinder", "psa"), ("cylinder", "lox"), ("lox", "psa")):
        x = S.crossing(c[one], c[two])
        lines.append(f"{one} = {two} at {x:.2f} Nm3/h oxygen = {x / b['y_psa']:.2f} Nm3/h product")
    grown = D * (1 + read("design", "demand_growth_rate")) ** read("design", "demand_horizon")
    # the reserve cylinders are those bought for the demand of today: a fixed cost, as in the lesson
    lines.append(f"after the growth: oxygen {grown:.2f} Nm3/h, "
                 + ", ".join(f"{n} {S.unit_cost(c[n], grown):.4f}" for n in NAMES))
    e_plant = read("design", "energy_specific_first_year")
    plant = S.annual(b, D, cap, e_plant)
    lines.append(f"energy calculated for the plant in its first year, {e_plant:.3f} kWh/Nm3: psa "
                 f"{S.unit_cost(plant['psa'], D):.4f} USD/Nm3, crossing with cylinder "
                 f"{S.crossing(plant['cylinder'], plant['psa']):.2f}, with lox "
                 f"{S.crossing(plant['lox'], plant['psa']):.2f}; equal at p_cyl "
                 f"{S.switching(b, D, cap, e_plant, 'p_cyl', 'psa', 'cylinder', .1, 60):.3f}, p_lox "
                 f"{S.switching(b, D, cap, e_plant, 'p_lox', 'psa', 'lox', .001, 5):.3f}, k (lox) "
                 f"{S.switching(b, D, cap, e_plant, 'k', 'psa', 'lox', 0, 90000):.0f}")
    lines.append(f"  k (cylinder) {S.switching(b, D, cap, e_plant, 'k', 'psa', 'cylinder', 0, 90000):.0f}; difference to cylinder "
                 f"{S.unit_cost(plant['psa'], D) - u['cylinder']:+.4f}, to lox {S.unit_cost(plant['psa'], D) - u['lox']:+.4f}")
    lines.append("  with this energy, equal to liquid at " + ", ".join(
        f"{key} {S.switching(b, D, cap, e_plant, key, 'psa', 'lox', lo, hi):.4g}"
        for key, lo, hi in (("p_grid", 0, 5), ("r", 0, 1.5), ("life", 1, 60)))
        + "; to cylinder at " + ", ".join(
        f"{key} {S.switching(b, D, cap, e_plant, key, 'psa', 'cylinder', lo, hi):.4g}"
        for key, lo, hi in (("p_grid", 0, 5), ("r", 0, 1.5), ("life", 1, 60)))
        + f"; variable cost {plant['psa'][1]:.4f}")
    comp, z, x0, rest, e_check = project_power(flow)
    e0 = project_power(read("design", "train_capacity"))
    lines.append(f"power of the project, first year: compressor {comp:.1f} kW loaded, z {z:.3f}, x0 {x0:.3f}, rest {rest:.2f} kW: "
                 f"{e_check:.3f} kWh/Nm3; full product z {e0[1]:.3f}, rest {e0[3]:.2f} kW, {e0[4]:.3f} kWh/Nm3")
    lines += compare43(b, flow, cap, e_plant)
    lines += rulings(b, D, cap, energy, e_plant, c, u)
    one = S.annual(b, D, cap / 2, energy)
    lines.append(f"half the capacity: psa {S.unit_cost(one['psa'], D):.4f} USD/Nm3")
    joint = S.annual(dict(b, p_cyl=0.75 * b["p_cyl"], k=1.5 * b["k"]), D, cap, energy)
    lines.append(f"cylinder price x 0.75 and k x 1.5 together: psa {S.unit_cost(joint['psa'], D):.4f}, "
                 f"cylinder {S.unit_cost(joint['cylinder'], D):.4f}; one at a time psa "
                 f"{S.unit_cost(S.annual(dict(b, k=1.5 * b['k']), D, cap, energy)['psa'], D):.4f} against {u['cylinder']:.4f}, "
                 f"{u['psa']:.4f} against {S.unit_cost(S.annual(dict(b, p_cyl=0.75 * b['p_cyl']), D, cap, energy)['cylinder'], D):.4f}")
    save("h_hospital", lines)

    table("breakeven", ("d", *NAMES), [(d / 4, *(S.unit_cost(c[n], d / 4) for n in NAMES)) for d in range(6, 161)])

    out, bars = ["psa minus the other source, USD/Nm3 O2: input at its two ends"], {}
    for two in ("cylinder", "lox"):
        rows = S.spread(b, D, cap, energy, "psa", two, RANGES)
        rows.sort(key=lambda r: -abs(r[4] - r[3]))
        out.append(f"against {two}: base {u['psa'] - u[two]:+.4f}")
        for key, lo, hi, x, y in rows:
            out.append(f"  {key:8s} {lo:8g} {hi:8g}  {x:+.3f} {y:+.3f}{'   CHANGES SIGN' if x * y < 0 else ''}")
        bars[two] = {r[0]: r for r in rows}
        for key, lo, hi in (("p_cyl", .1, 60), ("p_lox", .001, 5), ("k", 0, 90000), ("p_grid", 0, 5),
                            ("r", 0, 1.5), ("km", 0, 9000), ("stop", 0, 1), ("rent", 0, 500000)):
            x = S.switching(b, D, cap, energy, key, "psa", two, lo, hi)
            if x is not None:
                out.append(f"    equal at {key} = {x:.4g}")
    save("i_sensitivity", out)
    marks(D, u, S.crossing(c["cylinder"], c["psa"]), S.unit_cost(c["cylinder"], S.crossing(c["cylinder"], c["psa"])),
          S.crossing(c["cylinder"], c["lox"]), S.crossing(c["lox"], c["psa"]))
    tornado(bars, {n: u["psa"] - u[n] for n in bars})
    today = "2026-12-24"
    rec = dict(tag="computed", source="companion/ch02/hospital.py", retrieved=today)
    publish("ch02", {
        **{f"unit_cost_{n}": dict(value=round(u[n], 4), unit="USD/Nm3 of oxygen",
                                  note=f"{n}: yearly cost over contained oxygen, teaching prices", **rec) for n in NAMES},
        "break_even_cylinder_psa": dict(value=round(S.crossing(c["cylinder"], c["psa"]), 3), unit="Nm3/h of oxygen",
                                        note="mean demand at which the plant costs the same as cylinders", **rec)})
    return b, c, u, bars


if __name__ == "__main__":
    main(*(float(x) for x in sys.argv[1:]))
