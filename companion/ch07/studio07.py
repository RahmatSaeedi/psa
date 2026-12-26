"""Design studio of Part 1: in the basement or in the yard? Uses only methods of chapters 1 to 7.

    python companion/ch07/studio07.py

Every input is printed in the studio. DATA holds what was chosen for teaching; the values of
the running project are read by name.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, read, write_output  # noqa: E402

FIG = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams", "data")
R, T0, P0 = 8.314, 273.15, 101325.0
M_AIR, CP_MOL, CP_KG = 0.02896, 29.10, 1005.0
Y_AIR = constant("air_oxygen")                                # printed as 0.2095

# ---- the running project, read by name ------------------------------------------------
CAPACITY = read("design", "train_capacity")                    # Nm3/h, one train
MEAN = read("design", "demand_base_average")                   # Nm3/h, product
PSI = read("design", "recovery_design")
P_HERAT = 90.1e3                                               # Pa, table of chapter 4
Y_P = 0.93

# ---- chosen for teaching (assumed) ----------------------------------------------------
DATA = {
    "hot": 42.0, "phi": 0.16, "p2": 7.5e5, "eta": 0.70, "other_kw": 8.0, "rise": 10.0,
    "duct_length": 50.0, "duct_elbows": 4, "duct_k": 5.5, "duct_rough": 0.15e-3,
    "duct_mu": 1.9e-5, "fan_eta": 0.50, "fan_hours": 5000.0,
    "ducts": {0.7: 150.0, 0.8: 190.0, 0.9: 240.0},             # diameter m: USD per metre
    "wall_dp": 60.0,
    "line_flow": 45.0, "line_p": 5.1e5, "line_t": 20.0, "line_length": 240.0,
    "line_elbows": 10, "line_k": 1.5, "line_rough": 1.5e-6, "line_mu": 2.0e-5,
    "line_molar_mass": 0.0322, "line_limit": 0.05e5,
    "tubes": {26.0: 45.0, 32.0: 52.0, 39.0: 60.0, 51.0: 80.0},  # bore mm: USD per metre
    "y_w": 60e-6, "cold": -15.0, "record": -26.7,
    "leak": 4.0, "limit": 0.235,
    "rooms": {"basement": (90.0, 0.5), "yard": (120.0, 6.0)},   # m3, changes per hour, fan off
    "tank_v": 7.0, "tank_p": 7.0e5, "second_fan": 6.0, "second_price": 6000.0,
    "price_kwh": 0.194, "rate": 0.08, "years": 20,
    "basement_works": 15000.0, "basement_fan": 4000.0, "basement_sensors": 5000.0,
    "basement_pipe": 20.0, "house_area": 45.0, "house_price": 800.0, "cable": 40.0,
    "wall_fan": 1500.0, "yard_sensors": 3000.0,
}
D = DATA


def psat(t):
    """Magnus form of chapter 5, Pa."""
    return 610.94 * math.exp(17.625 * t / (t + 243.04))


def frost_point(p):
    """Magnus form over ice of chapter 5, solved for the temperature (Celsius)."""
    x = math.log(p / 611.21)
    return 273.86 * x / (22.587 - x)


def friction(Re, rel):
    if Re < 2000:
        return 64 / Re
    x = 7.0
    for _ in range(50):
        x = -2 * math.log10(rel / 3.7 + 2.51 * x / Re)
    return 1 / x**2


# ---- task 1: air and heat -------------------------------------------------------------
def feed(product=CAPACITY, psi=PSI):
    """Nm3/h of dry air from the oxygen balance y_F F psi = y_P P."""
    return Y_P * product / (Y_AIR * psi)


def compressor(t=D["hot"], p1=P_HERAT, phi=D["phi"], p2=D["p2"]):
    """Single-stage compression with gamma = 1.4; the air is taken from outside."""
    pw = phi * psat(t)
    omega = pw / (p1 - pw)
    dry = feed() / (R * T0 / P0 * 3600)
    n = dry * (1 + omega)
    T = t + T0
    head = (p2 / p1) ** (2 / 7) - 1
    return {"pw": pw, "omega": omega, "dry": dry, "n": n, "suction": n * R * T / p1 * 3600,
            "head": head, "kw": n * CP_MOL * T * head / D["eta"] / 1000}


def cooling_air(kw):
    """m3/s of outside air that leaves with the heat kw after warming by `rise`."""
    rho = P_HERAT * M_AIR / (R * (D["hot"] + T0))
    return kw * 1000 / (rho * CP_KG * D["rise"]), rho


# ---- task 2: the duct of the basement -------------------------------------------------
def warm_factor():
    """Power of the outlet fan over the printed one when the return half of the duct carries air
    that is `rise` warmer: V ~ T, and the drop of that half ~ rho v^2 ~ T at equal mass flow."""
    k = 1 + D["rise"] / (D["hot"] + T0)
    return k, k * (1 + k) / 2


def crf(r=D["rate"], n=D["years"]):
    return r / (1 - (1 + r) ** -n) if r else 1 / n


def fan_kw(dp, flow):
    return dp * flow / D["fan_eta"] / 1000


def fan_cost(dp, flow):
    return fan_kw(dp, flow) * D["fan_hours"] * D["price_kwh"]


def duct(d, flow, rho):
    v = flow / (math.pi * d * d / 4)
    Re = rho * v * d / D["duct_mu"]
    f = friction(Re, D["duct_rough"] / d)
    total = f * (D["duct_length"] / d + 30 * D["duct_elbows"]) + D["duct_k"]
    q = rho * v * v / 2
    dp = total * q
    price = D["duct_length"] * D["ducts"][d]
    return {"v": v, "Re": Re, "f": f, "total": total, "q": q, "dp": dp, "kw": fan_kw(dp, flow),
            "energy": fan_cost(dp, flow), "price": price,
            "year": fan_cost(dp, flow) + crf() * price}


# ---- task 3: the pipe in the yard -----------------------------------------------------
def tube(d_mm, T=D["line_t"] + T0):
    d, m = d_mm / 1000, D["line_molar_mass"]
    n = D["line_flow"] / (R * T0 / P0 * 3600)
    rho = D["line_p"] * m / (R * T)
    v = n * m / rho / (math.pi * d * d / 4)
    Re = rho * v * d / D["line_mu"]
    f = friction(Re, D["line_rough"] / d)
    total = f * (D["line_length"] / d + 30 * D["line_elbows"]) + D["line_k"]
    return {"n": n, "rho": rho, "v": v, "Re": Re, "f": f, "total": total,
            "q": rho * v * v / 2, "dp": total * rho * v * v / 2}


def tube_expanding(d_mm):
    """The same tube with the relation for a gas that expands (chapter 6)."""
    t, T = tube(d_mm), D["line_t"] + T0
    g2 = (t["rho"] * t["v"]) ** 2 * R * T / D["line_molar_mass"]
    p2 = D["line_p"]
    for _ in range(50):
        p2 = math.sqrt(D["line_p"] ** 2 - g2 * (t["total"] + 2 * math.log(D["line_p"] / p2)))
    return D["line_p"] - p2


# ---- task 4: the leak ------------------------------------------------------------------
def steady(air, leak=D["leak"]):
    return (air * Y_AIR + leak * Y_P) / (air + leak)


def room(t, volume, air, leak=D["leak"]):
    y = steady(air, leak)
    return y - (y - Y_AIR) * math.exp(-t * (air + leak) / volume)


def time_to_limit(volume, air, leak=D["leak"]):
    y = steady(air, leak)
    if y <= D["limit"]:
        return math.inf
    return volume / (air + leak) * math.log((y - Y_AIR) / (y - D["limit"]))


def largest_leak(air):
    return air * (D["limit"] - Y_AIR) / (Y_P - D["limit"])


def air_needed(leak=D["leak"]):
    """The same relation solved for the ventilation that holds the limit."""
    return leak * (Y_P - D["limit"]) / (D["limit"] - Y_AIR)


def march(volume, air, h, stop):
    """Second route: explicit steps of the oxygen balance. Returns y and the oxygen that
    entered minus the oxygen that left, divided by the volume."""
    y, net = Y_AIR, 0.0
    for _ in range(round(stop / h)):
        rate = air * Y_AIR + D["leak"] * Y_P - (air + D["leak"]) * y
        net += rate * h / volume
        y += rate * h / volume
    return y, net


# ---- task 5: money ---------------------------------------------------------------------
def costs(flow, best, tube_price, r=D["rate"], house=D["house_price"]):
    """Investment (USD) and cost of the fans (USD/yr) of the two places."""
    a = (D["basement_works"] + D["duct_length"] * D["ducts"][best] + D["basement_fan"]
         + D["basement_sensors"] + D["basement_pipe"] * tube_price)
    b = (D["house_area"] * house + D["line_length"] * (tube_price + D["cable"])
         + D["wall_fan"] + D["yard_sensors"])
    ea = fan_cost(duct(best, flow, cooling_air(1)[1])["dp"], flow)
    eb = fan_cost(D["wall_dp"], flow)
    phi = crf(r)
    return {"a": a, "b": b, "ea": ea, "eb": eb, "ya": phi * a + ea, "yb": phi * b + eb}


def main() -> None:
    c = compressor()
    total = c["kw"] + D["other_kw"]
    flow, rho = cooling_air(total)
    sea = compressor(20.0, P0, 0.0)
    write_output(__file__, "y_studio_air", [
        f"F = {feed():.1f} Nm3/h = {c['dry']:.3f} mol/s dry; F/P = {feed() / CAPACITY:.2f}",
        f"p_s(42 C) = {psat(D['hot']) / 1000:.3f} kPa; p_w = {c['pw'] / 1000:.3f}; omega = {c['omega']:.4f}",
        f"wet {c['n']:.3f} mol/s; suction {c['suction']:.0f} m3/h",
        f"ratio {D['p2'] / P_HERAT:.3f}; bracket {c['head']:.4f}; compressor {c['kw']:.1f} kW",
        f"heat {total:.1f} kW; air density {rho:.3f} kg/m3",
        f"cooling air {flow:.2f} m3/s = {flow * 3600:.0f} m3/h = {flow * 3600 / c['suction']:.0f} x suction",
        f"check: {c['kw'] / CAPACITY:.2f} kWh/Nm3 in Herat, {sea['kw'] / CAPACITY:.2f} at 20 C and"
        f" 1.013 bar ({sea['kw']:.1f} kW)",
        f"  42 C at 1.013 bar: {compressor(42.0, P0)['kw'] / CAPACITY:.2f}",
        f"with the other equipment: {total / CAPACITY:.2f} in Herat, {(sea['kw'] + D['other_kw']) / CAPACITY:.2f}"
        " at 20 C",
        f"  over the guide 1.2: {sea['kw'] / CAPACITY / 1.2:.2f} to {total / CAPACITY / 1.2:.2f}",
        f"outlet pressure wrongly taken as {D['p2'] / 1e5 - P_HERAT / 1e5:.2f} bar: "
        f"{compressor(p2=D['p2'] - P_HERAT)['kw']:.1f} kW, {compressor(p2=D['p2'] - P_HERAT)['kw'] / c['kw'] - 1:+.1%}",
    ])

    lines = ["   D     v       Re      f  total    q     dp     kW  energy  price  a year"]
    for d in D["ducts"]:
        x = duct(d, flow, rho)
        lines.append(f"{d:4.1f} {x['v']:5.2f} {x['Re']:8.0f} {x['f']:.4f} {x['total']:6.3f} {x['q']:5.1f}"
                     f" {x['dp']:6.1f} {x['kw']:6.2f} {x['energy']:7.0f} {x['price']:6.0f} {x['year']:7.0f}")
    best = min(D["ducts"], key=lambda d: duct(d, flow, rho)["year"])
    lines += [f"capital recovery factor {crf():.4f}; cheapest {best} m",
              f"wall fan: {fan_kw(D['wall_dp'], flow):.3f} kW, {fan_cost(D['wall_dp'], flow):.0f} USD a year"]
    k, warm = warm_factor()
    e_duct, e_wall = fan_cost(duct(best, flow, rho)["dp"], flow), fan_cost(D["wall_dp"], flow)
    lines.append(f"air at the outlet fan {D['hot'] + D['rise']:.0f} C: k = {k:.4f}, duct fan x {warm:.4f}")
    lines.append(f"  duct fan +{(warm - 1) * e_duct:.0f} USD a year, wall fan +{(k - 1) * e_wall:.0f}")
    write_output(__file__, "y_studio_duct", lines)

    lines = ["  bore     v      Re      f    total     q      dp(bar)"]
    for d in D["tubes"]:
        x = tube(d)
        lines.append(f"{d:6.0f} {x['v']:6.3f} {x['Re']:7.0f} {x['f']:.4f} {x['total']:7.2f} {x['q']:6.2f}"
                     f" {x['dp'] / 1e5:8.4f}")
    size = min(d for d in D["tubes"] if tube(d)["dp"] <= D["line_limit"])
    x = tube(size)
    pw = D["y_w"] * D["line_p"]
    lines += [f"n = {x['n']:.4f} mol/s; density {x['rho']:.3f} kg/m3; chosen {size:.0f} mm",
              f"gas expands: {tube_expanding(size) / 1e5:.4f} bar; at 45 C {tube(size, 318.15)['dp'] / 1e5:.4f} bar",
              f"p_w = {pw:.1f} Pa; frost point {frost_point(pw):.1f} C"]
    write_output(__file__, "y_studio_line", lines)

    lines, rows = [], []
    for name, (v, per_hour) in D["rooms"].items():
        air = v * per_hour
        lines += [f"{name}: air {air:.0f} m3/h, steady {steady(air):.4f}, tau {v / (air + D['leak']):.3f} h,"
                  f" limit after {60 * time_to_limit(v, air):.0f} min",
                  f"  largest leak {largest_leak(air):.2f} m3/h; fan on {largest_leak(flow * 3600):.0f}"]
    lines.append(f"air needed {air_needed():.1f} m3/h = " + ", ".join(
        f"{air_needed() / v:.2f} changes ({n})" for n, (v, _) in D["rooms"].items()))
    va, na = D["rooms"]["basement"]
    t = time_to_limit(va, va * na)
    stock = D["tank_v"] * (D["tank_p"] - P_HERAT) / P_HERAT
    lines += [f"fan on, both rooms: {steady(flow * 3600):.4f}",
              f"second fan {va * D['second_fan']:.0f} m3/h: steady {steady(va * D['second_fan']):.4f},"
              f" largest leak {largest_leak(va * D['second_fan']):.1f}",
              f"gas of the tank above air pressure {stock:.1f} m3; lost until the limit",
              f"  {t * D['leak']:.2f} m3 = {t * D['leak'] / stock:.3f} of it"]
    for minutes in (60, 10, 1):
        y, net = march(va, va * na, minutes / 60, 1.0)
        lines.append(f"steps of {minutes:2d} min: y(1 h) = {y:.5f}, in - out + start = {Y_AIR + net:.5f}")
    lines.append(f"formula:          y(1 h) = {room(1.0, va, va * na):.5f}")
    write_output(__file__, "y_studio_leak", lines)

    price = D["tubes"][size]
    k = costs(flow, best, price)
    extra = k["yb"] - k["ya"]
    oxygen = 8760 * Y_P * MEAN
    slope = crf() * D["house_area"]
    zero = costs(flow, best, price, r=0.03)
    second = k["ya"] + crf() * D["second_price"]
    write_output(__file__, "y_studio_cost", [
        f"investment: basement {k['a']:.0f}, yard {k['b']:.0f}, difference {k['b'] - k['a']:.0f} USD",
        f"fans: basement {k['ea']:.0f}, yard {k['eb']:.0f} USD a year",
        f"a year: basement {k['ya']:.0f}, yard {k['yb']:.0f}, difference {extra:.0f} USD",
        f"basement with the second fan {second:.0f}, yard minus this {k['yb'] - second:.0f} USD",
        f"oxygen of a year {oxygen:.0f} Nm3; difference {extra / oxygen:.4f} USD/Nm3",
        f"house price of equal cost {D['house_price'] - extra / slope:.0f} USD/m2",
        f"at a rate of 3 %: factor {crf(0.03):.4f}, difference {zero['yb'] - zero['ya']:.0f} USD a year",
        f"room for the difference 0.26 USD/Nm3 x {oxygen:.0f} = {0.26 * oxygen:.0f} USD a year",
    ])

    os.makedirs(FIG, exist_ok=True)
    with open(os.path.join(FIG, "ch07-studio.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["t", "basement", "yard", "second"])
        for i in range(0, 241, 4):
            w.writerow([i] + [f"{100 * room(i / 60, v, a):.4f}" for v, a in
                              ((va, va * na), (120.0, 720.0), (va, va * D["second_fan"]))])


if __name__ == "__main__":
    main()
