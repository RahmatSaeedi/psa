"""Chapter 2: the numbers of the lessons that do not need the project, and the plot data.

    python companion/ch02/lessons.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import sources as S  # noqa: E402
from bookdata import constant, read, write_output  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
RT20 = constant("gas_constant") * 293.15                            # J/mol
TANKS = [("1500", 6.208, 5.981, .0035), ("3000", 11.924, 11.470, .0025), ("6000", 22.750, 21.842, .0015)]


def table(name, header, rows):
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, f"ch02-{name}.csv")
    text = "\n".join([",".join(header), *(",".join(f"{x:.6g}" for x in row) for row in rows)]) + "\n"
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return                                            # unchanged: the figure stays fresh
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def save(name, lines):
    wrapped = []
    for line in lines:
        wrapped += textwrap.wrap(line, 78, subsequent_indent="    ", drop_whitespace=False) if len(line) > 78 else [line]
    write_output(__file__, name, wrapped)


def cylinder(b):
    with open(os.path.join(HERE, "nist_oxygen_20c.csv"), encoding="utf-8") as fh:
        iso = [(float(r["pressure_bar"]), float(r["density_mol_per_L"])) for r in csv.DictReader(fh)]
    w = b["water"]
    table("cylinder", ("p", "real", "ideal"),
          [(p, w * d * S.V_MOLAR / 1000, w * p * 1e5 / RT20 / 1000 * S.V_MOLAR / 1000) for p, d in iso])
    ideal = 150e5 / RT20 / 1000
    n1, n2 = w * b["full"], w * b["left"]
    o2 = (n1 - n2) * S.M_O2 / 1000
    boc = 9.92 * 101325 / (constant("gas_constant") * 288.15) * S.M_O2 / 1000
    save("b_cylinder", [
        f"molar volume at 0 C, 1 atm: {S.V_MOLAR:.3f} L/mol; density {S.RHO_N:.4f} kg/Nm3",
        f"full (150 bar abs, 20 C): {n1:.2f} mol; left at 10 bar: {n2:.2f} mol; usable {n1 - n2:.2f} mol",
        f"usable {b['usable']:.3f} Nm3 = {o2:.2f} kg O2; full cylinder {b['gross']:.1f} kg",
        f"Z at 150 bar: {ideal / b['full']:.4f}; ideal gas {w * ideal:.1f} mol; more than ideal {100 * (b['full'] / ideal - 1):.1f} %",
        f"left behind: {100 * n2 / n1:.1f} % of the content",
        f"mass carried per kg of O2 used: {b['gross'] / o2:.2f}",
        f"at 10 Nm3/h: {S.cylinders_per_day(10, b['usable']):.1f} cylinders a day, "
        f"{S.cylinders_per_day(10, b['usable']) * b['gross'] / 1000:.2f} t full",
        f"40 L at 150 bar: usable {S.usable_volume(40, b['full'], b['left']):.3f} Nm3",
        f"BOC size N: 9.92 m3 at 15 C = {boc:.2f} kg in 78 kg = {100 * boc / 78:.1f} %",
        f"price 10 USD: {10 / b['usable']:.4f} USD/Nm3",
    ])


def liquid():
    e, h = S.expansion(), constant("lox_latent_heat")
    lines = [f"expansion at 0 C: {e:.1f}; at 20 C: {e * 293.15 / 273.15:.1f}; at 21 C: {e * 294.15 / 273.15:.1f}",
             "tank   gross m3  net m3   %/day   heat W   gas Nm3/h   content Nm3  days at 10 Nm3/h"]
    leaks = []
    for n, g, net, r in TANKS:
        q = S.heat_leak(r, g)
        leaks.append(q)
        lines.append(f"{n:5s} {g:8.3f} {net:8.3f} {100 * r:7.2f} {q:8.1f} {S.boil_off(q):10.3f} "
                     f"{net * e:12.0f} {net * e / 240:8.1f}")
    (_, g1, _, r1), _, (_, g3, _, r3) = TANKS
    lines.append(f"3000 tank, rate on the net volume: {S.heat_leak(.0025, 11.470):.0f} W")
    lines += [f"volume ratio {g3 / g1:.3f}; size law predicts rate ratio {(g3 / g1) ** (-1 / 3):.3f}, "
              f"data sheet {r3 / r1:.3f}",
              f"  predicted for the large tank {100 * r1 * (g3 / g1) ** (-1 / 3):.3f} %/day",
              f"  heat leak ratio: size law {(g3 / g1) ** (2 / 3):.3f}, data sheet {leaks[2] / leaks[0]:.3f}",
              f"evaporated in a year with no use, 3000 tank: {100 * 365 * .0025:.0f} % of the content",
              f"tank for 10 Nm3/h, 14 days + 7 days: {S.tank_volume(10, 336, 168):.2f} m3; liquid used {240 / e * 1000:.0f} L/day",
              f"  price 5.5 USD per 6.8 m3 at 15 C: {5.5 / (6.8 * 273.15 / 288.15):.4f} USD/Nm3",
              f"  vaporising 10 Nm3/h: {10 * S.RHO_N * h / 3600:.3f} kW"]
    save("c_liquid", lines)


def road(b):
    n = math.floor(20000 / b["gross"])
    cyl, lox = n * b["usable"], 20000 / S.RHO_N
    k = b["cost_km"]
    table("distance", ("km", "cylinder", "lox"), [(d, S.road_cost(d, k, cyl), S.road_cost(d, k, lox))
                                                    for d in range(0, 1001, 50)])
    save("d_road", [
        f"truck: {k:.3f} USD/km; cylinders on 20 t: {n} = {cyl:.0f} Nm3; liquid on 20 t: {lox:.0f} Nm3; ratio {lox / cyl:.2f}",
        f"tare rule: gross / O2 used = {b['gross'] / (b['usable'] * S.RHO_N):.2f}",
        *[f"{d:5d} km: cylinder {S.road_cost(d, k, cyl):.3f}, liquid {S.road_cost(d, k, lox):.4f} USD/Nm3"
          for d in (20, 50, 100, 370, 1000, 1700)],
        f"price difference {b['p_cyl'] / b['usable'] - b['p_lox']:.4f}; liquid stays cheaper up to "
        f"{(b['p_cyl'] / b['usable'] - b['p_lox']) * lox / 2 / k:.0f} km",
        f"small tank, 6 m3 taken: {6 * S.expansion():.0f} Nm3, 370 km: {S.road_cost(370, k, 6 * S.expansion()):.3f} USD/Nm3",
    ])


def onsite(b):
    p = S.electricity_price(b)
    save("e_onsite", [
        f"grid {b['p_grid']:.4f} USD/kWh; diesel {b['litres_kwh']:.4f} L/kWh = {b['p_diesel']:.4f} USD/kWh (fuel only)",
        f"mean price with {100 * b['outage']:.0f} % diesel hours: {p:.4f} USD/kWh",
        f"rule 1.2 kWh/Nm3: {1.2 * b['p_grid']:.4f} USD/Nm3 on grid; ratio to cylinder "
        f"{b['p_cyl'] / b['usable'] / (1.2 * b['p_grid']):.2f}",
        f"public prices: 120000 USD for 36 m3/h = {120000 / 36:.0f}; "
        f"800000 USD for 4114 kg/day = {4114 / 24 / S.RHO_N:.1f} Nm3/h = {800000 / (4114 / 24 / S.RHO_N):.0f} USD/(Nm3/h)",
        f"600 L/min at 20 C: {36 * 273.15 / 293.15:.1f} Nm3/h, {120000 / (36 * 273.15 / 293.15):.0f} USD/(Nm3/h)",
        f"exponent through both: {math.log(800 / 120) / math.log(4114 / 24 / S.RHO_N / 36):.2f}",
        f"yearly share of the capital: crf {S.crf(b['r'], b['life']):.4f} + {b['m']} = {S.crf(b['r'], b['life']) + b['m']:.4f}",
    ])


def reserve(b):
    lam = 6
    up, down = read("design", "train_mtbf"), read("design", "train_mttr")
    each, tail = 8760 / (up + down), math.exp(-48 / down)
    # demand 10, stop at 24 h, plant (15 Nm3/h) back at 60 h
    pts = [(0, 480), (24, 480), (60, 120), (132, 480), (150, 480)]
    table("reserve", ("t", "v"), pts)
    save("f_reserve", [
        f"demand 10, gap 48 h: {10 * 48} Nm3 = {480 / b['usable']:.1f} cylinders",
        f"stop of 36 h uses 360; refill with a surplus of 5: {S.refill_time(10, 36, 5):.0f} h; with 1: {S.refill_time(10, 36, 1):.0f} h",
        *[f"mean stop {tau:2d} h: P(longer than 48 h) = {math.exp(-48 / tau):.4f}; "
          f"with {lam} stops a year: once in {1 / (lam * math.exp(-48 / tau)):.1f} years" for tau in (8, 12, 24)],
        f"one train of the project: {each:.2f} stops a year, mean {down:.0f} h: P(longer than 48 h) = {tail:.3f}, "
        f"once in {1 / (each * tail):.2f} years",
        f"96 h, mean 24 h: {math.exp(-4):.4f}, once in {1 / (lam * math.exp(-4)):.1f} years",
    ])


def money(b):
    r, n = b["r"], int(b["life"])
    f = S.crf(r, n)
    left, lines = 1000.0, []
    for t in range(1, n + 1):
        left = left * (1 + r) - 1000 * f
        lines.append((t, 1000 * f, 1000 * f / (1 + r) ** t, left))
    table("money", ("t", "paid", "today", "owed"), lines)
    save("g_money", [
        f"crf({r}, {n}) = {f:.5f}; (1+r)^-n = {(1 + r) ** -n:.5f}; annuity factor {1 / f:.4f}",
        *[f"year {t:2d}: paid {a:.2f}, worth today {p:.2f}, still owed {o:8.2f}" for t, a, p, o in lines],
        f"sum of the values today {sum(x[2] for x in lines):.2f}",
        *[f"crf({x:.2f}, {y}) = {S.crf(x, y):.4f}" for x, y in ((0, 10), (.03, 10), (.08, 5), (.08, 20), (.15, 10), (.08, 15), (.12, 10),
                                                        (.03, 5), (.03, 20), (.15, 5), (.15, 20))],
        f"1000 in 10 years at 8 % is worth {1000 * 1.08 ** -10:.0f} today",
        f"nominal 14 %, inflation 5.5 %: real {100 * (1.14 / 1.055 - 1):.2f} %",
    ])


def examples(b):
    """Published monthly costs of Manhas et al. 2024 (rupees), completed with the capital."""
    vol, elec, amc, test, staff = 21600, 255477, 45833, 5000, 36000
    capital = 550000 / 0.06
    month = capital * S.crf(.08, 10) / 12
    fixed = amc + test + staff + month
    vp, vl, vc = elec / vol, 853200 / vol, 1038867 / vol
    v = (fixed - staff) / (vc - vp)
    vl2 = (fixed - staff) / (vl - vp)
    # example 2 and 3
    d2 = 4.0
    use = S.usable_volume(40, b["full"], b["left"])
    q = S.tank_volume(6, 240, 168)
    save("m_examples", [
        f"electricity: 37 kW x 720 h x 9.59 = {37 * 720 * 9.59:.0f}; 37/30 = {37 / 30:.3f} kWh/m3",
        f"published: PSA {342311 / vol:.2f}, liquid {889200 / vol:.2f}, cylinder {1074867 / vol:.2f} rupee/m3",
        f"capital {capital:.0f}; per month {month:.0f}; new total {342311 + month:.0f} = {(342311 + month) / vol:.2f} rupee/m3",
        f"  rise {100 * month / 342311:.0f} %",
        f"  tank 7 % and 5 %: capital {550000 / .07:.0f} to {550000 / .05:.0f}, total "
        f"{(342311 + 550000 / .07 * S.crf(.08, 10) / 12) / vol:.2f} to {(342311 + 550000 / .05 * S.crf(.08, 10) / 12) / vol:.2f}",
        f"fixed PSA {fixed:.0f}, fixed others {staff}; variable PSA {vp:.3f}, liquid {vl:.2f}, cylinder {vc:.3f}",
        f"break-even with cylinders {v:.0f} m3/month = {100 * v / vol:.1f} %; with liquid {vl2:.0f} = {100 * vl2 / vol:.1f} %",
        f"per m3 of pure oxygen (0.93, 0.995): PSA {(342311 + month) / vol / .93:.1f}, liquid {889200 / vol / .995:.1f}, "
        f"cylinder {1074867 / vol / .995:.1f}; replaced cylinder gas {vc * .93 / .995:.2f}, break-even "
        f"{(fixed - staff) / (vc * .93 / .995 - vp):.0f} m3/month = {100 * (fixed - staff) / (vc * .93 / .995 - vp) / vol:.0f} %",
        f"example 2: clinic 4 Nm3/h, 40 L: {S.cylinders_per_day(d2, use):.2f} a day; reserve 72 h {4 * 72 / use:.1f}; "
        f"reserve 72 h in cylinders {math.ceil(4 * 72 / use)}",
        f"  road 250 km: load {math.floor(20000 / 60):d}",
        f"example 3: 6 Nm3/h, 10 days + 7 days: {q:.2f} m3; gas evaporated in 6.2 m3 tank {S.boil_off(S.heat_leak(.0035, 6.208)):.3f} Nm3/h",
        f"  level falls {6 * 24 / S.expansion() * 1000:.0f} L/day; order {6 * 240 / S.expansion() * 1000:.0f} L",
    ])


def exercises(b):
    e, w, left = S.expansion(), 50, b["left"]
    q = S.heat_leak(.02, 11.924)
    f12 = S.crf(.12, 10)
    phi, y = 0.30, b["y_psa"]
    year = b["k"] * (S.crf(b["r"], 10) + b["m"]) / (8760 * phi * y)
    save("x_exercises", [
        f"1: 100 bar: {S.usable_volume(w, 4.3348, left):.2f} Nm3; share of 150 bar {S.usable_volume(w, 4.3348, left) / b['usable']:.3f}",
        f"   residual 20 bar: {S.usable_volume(w, b['full'], .83171):.3f} Nm3, price {100 * (b['usable'] / S.usable_volume(w, b['full'], .83171) - 1):.1f} % up",
        f"2: 30 Nm3/h at 93 %: oxygen {30 * .93:.1f}, cylinder gas {30 * .93 / .995:.2f}; 20 at 99.5 % needs {20 * .995 / .9:.2f} at 90 %",
        f"3: 5.98 m3: {5.98 * e:.0f} Nm3, at 12 Nm3/h {5.98 * e / 12:.0f} h = {5.98 * e / 288:.1f} days",
        f"4: 2 %/day: {q:.0f} W, {S.boil_off(q):.2f} Nm3/h; at 5 Nm3/h lost {S.boil_off(q) - 5:.2f} Nm3/h = {24 * (S.boil_off(q) - 5):.0f} a day",
        f"   self test c: lost {24 * (S.boil_off(S.heat_leak(.0025, 11.924)) - .6):.1f} Nm3/day",
        f"5: half tare: {30 + 10.517:.1f} kg, {math.floor(20000 / 40.517)} cylinders, ratio of cost {40.517 / b['gross']:.2f}",
        f"6: crf(12 %, 10) = {f12:.4f}; 250000 USD: {250000 * f12:.0f} against {250000 * S.crf(.08, 10):.0f} USD/yr",
        f"   100000 for 10 years {100000 * S.crf(.08, 10):.0f}; 70000 for 5 years {70000 * S.crf(.08, 5):.0f}",
        f"7: gap 24 h, refill 72 h: {1 + 24 / 72:.3f} times the demand",
        f"8: (90000 - 15000) / (1.50 - 0.30) = {75000 / 1.2:.0f} Nm3/yr = {75000 / 1.2 / 8760:.2f} Nm3/h",
        f"9: capital and service {year:.3f}, electricity {1.2 * S.electricity_price(b) / y:.3f}, sum {year + 1.2 * S.electricity_price(b) / y:.3f} USD/Nm3 O2",
        f"   diesel twice: price {.9 * b['p_grid'] + .2 * b['p_diesel']:.4f}, {100 * ((.9 * b['p_grid'] + .2 * b['p_diesel']) / S.electricity_price(b) - 1):.0f} % up",
    ])


def main():
    b = S.base()
    cylinder(b)
    liquid()
    road(b)
    onsite(b)
    reserve(b)
    money(b)
    examples(b)
    exercises(b)


if __name__ == "__main__":
    main()
