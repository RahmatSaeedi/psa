"""Cost of the project: on-site plant, cylinders or liquid oxygen.

    python companion/design/cost.py

A textbook example with assumed prices, not an offer and not a quotation.
Annuity and replaced parts are the relations of chapter 43
(companion/ch43/lcc43.py); road, generator fuel and capital recovery are
those of chapter 2 (companion/ch02/sources.py).

Equal service. Every source delivers the same contained oxygen in every
year, and has the same operators and the same reserve cylinders.

    inside the boundary    plant with room and generator, tank rent,
                           electricity, maintenance contract, zeolite,
                           bought gas while the plant stops, operators,
                           reserve cylinders
    outside (the same for  pipeline and outlets, manifold, handling in
    all, or not known)     the wards, taxes, finance, end of life,
                           winter and outbreak above the ordinary day

Present value of the cost, payments at the end of year t = 1 ... N:

    LCC = C_0 + sum_t C_t / (1 + r)^t                 [USD]

    q_t = q_1 (1 + g)^(t - 1)      mean product flow of year t [Nm3/h]
    G_t = 8760 q_t                 product gas of year t       [Nm3]
    O_t = G_t y_P                  contained oxygen of year t  [Nm3]

    plant      C_t = m k V + G_t [(1 - U) e_t p_e + U p_g y_P / y_S]
    cylinders  C_t = O_t p_g / y_S
    liquid     C_t = R + O_t (p_L + p_road) / y_S

(plus the operators, the same in all three; new zeolite in its year)

k price per capacity [USD/(Nm3/h)], V capacity [Nm3/h], m maintenance
share [1/year], U part of the time without generation, e_t specific energy
[kWh/Nm3], p_e price of electricity [USD/kWh], p_g price of cylinder gas,
p_L of liquid, p_road of its transport [USD/Nm3], R tank rent [USD/year],
(p_L is a delivered price in the source: a part of the road counts twice)
y_P and y_S oxygen fraction of the product and of supplied oxygen.

Money: constant US dollars of the base date; r is a real rate.
"""
from __future__ import annotations

import functools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402
from ch02 import sources as src  # noqa: E402
from ch43 import lcc43 as lcc  # noqa: E402
from design import demand, equipment, hospital, process  # noqa: E402

TODAY = "2026-12-25"
HOURS = 8760
SOURCES = ("plant", "cylinder", "liquid")

# ---- choices (assumed, chosen for teaching) ------------------------------
# [start: choices]
ZEOLITE_PRICE = 15.0           # USD/kg, lithium zeolite, delivered
ZEOLITE_LIFE = 5               # years, then all beds are filled again
# [end: choices]

# Low and high end of each input: ranges of chapter 2, except the last two
RANGES = [("p_cylinder", 3.8, 25.0), ("p_liquid", 0.4, 1.7),
          ("k", 3300.0, 10000.0), ("distance", 100.0, 1000.0),
          ("rate", 0.03, 0.15), ("p_grid", 0.09, 0.36),
          ("upkeep", 0.05, 0.10), ("stop", 0.0, 0.10),
          ("zeolite_price", 5.0, 30.0), ("scale", 0.7, 1.3)]


def demand_first():
    """Mean product flow of the first year (ordinary day), Nm3/h."""
    hours = demand.profile()
    return demand.nm3h(sum(hours) / len(hours))


@functools.lru_cache(maxsize=None)
def base():
    """Every input of the comparison. Do not change it: use dict(base())."""
    b, store = src.base(), hospital.manifold()
    return dict(
        years=round(constant("psa_life")), rate=b["r"],
        flow=demand_first(), scale=1.0, growth=demand.GROWTH,
        y_product=process.PURITY, y_supplied=b["y_sup"],
        k=b["k"], capacity=process.TRAINS * process.CAPACITY,
        upkeep=b["m"], stop=1 - process.availability()["plant"],
        p_grid=b["p_grid"], p_diesel=b["p_diesel"],
        diesel_share=process.GRID_OUT,
        zeolite_mass=(process.bed()["mass"] * process.BEDS
                      * process.TRAINS),
        zeolite_price=ZEOLITE_PRICE, zeolite_life=ZEOLITE_LIFE,
        p_cylinder=b["p_cyl"], cylinder_gas=store["unit"],
        p_liquid=b["p_lox"], distance=b["km"], cost_km=b["cost_km"],
        rent=b["rent"], operators=b["staff"],
        reserve=store["count"], p_steel=b["own"])


# ---- prices per unit -----------------------------------------------------
def electricity(b):
    """p_e = (1 - s_d) p_grid + s_d p_diesel, USD/kWh; s_d is the part of
    the time on the generator, p_diesel the fuel of one kWh."""
    return ((1 - b["diesel_share"]) * b["p_grid"]
            + b["diesel_share"] * b["p_diesel"])


def cylinder_gas(b):
    """p_g = price of a delivered cylinder / gas that leaves it, USD/Nm3."""
    return b["p_cylinder"] / b["cylinder_gas"]


def road(b, load=20000.0):
    """p_road = 2 L c / n, USD/Nm3: there and back, L km at c USD/km;
    n is the gas (Nm3) of a load of 20 t."""
    return src.road_cost(b["distance"], b["cost_km"], load / src.RHO_N)


@functools.lru_cache(maxsize=None)
def specific_energy(product):
    """e, kWh/Nm3, at a mean product flow (Nm3/h), one train on duty."""
    return equipment.energy(product / process.CAPACITY)["specific"]


# ---- costs ---------------------------------------------------------------
# [start: yearly]
def flow(b, t):
    """q_t = q_1 (1 + g)^(t - 1), Nm3/h of product; t = 1 is year one."""
    return b["flow"] * b["scale"] * (1 + b["growth"]) ** (t - 1)


def yearly(source, b, t):
    """Items of C_t in USD/year; zeolite is not here (see present)."""
    gas = HOURS * flow(b, t)                            # Nm3 of product
    supplied = gas * b["y_product"] / b["y_supplied"]   # same O2, purer
    out = {"operators": b["operators"]}
    if source == "plant":
        out["maintenance"] = b["upkeep"] * b["k"] * b["capacity"]
        out["electricity"] = ((1 - b["stop"]) * gas * electricity(b)
                              * specific_energy(flow(b, t)))
        out["stops"] = b["stop"] * supplied * cylinder_gas(b)
    elif source == "cylinder":
        out["gas"] = supplied * cylinder_gas(b)
    elif source == "liquid":
        out["rent"] = b["rent"]
        out["gas"] = supplied * b["p_liquid"]
        out["road"] = supplied * road(b)
    else:
        raise ValueError(source)
    return out
# [end: yearly]


# [start: present]
def present(source, b):
    """Items of LCC, each as a present value in USD.

    Price and reserve are paid at t = 0. A new filling of zeolite costs
    M p_z every `zeolite_life` years; unused life at the end is credited
    in a straight line (chapter 43)."""
    out = {"reserve": b["reserve"] * b["p_steel"]}
    if source == "plant":
        out["price"] = b["k"] * b["capacity"]
        new, credit = lcc.parts(b["zeolite_mass"] * b["zeolite_price"],
                                b["zeolite_life"], b["rate"], b["years"])
        out["zeolite"] = new - credit
    for t in range(1, b["years"] + 1):
        for name, cost in yearly(source, b, t).items():
            out[name] = (out.get(name, 0.0)
                         + cost * lcc.discount(b["rate"], t))
    return out
# [end: present]


def total(source, b):
    return sum(present(source, b).values())


def oxygen(b):
    """sum_t O_t / (1 + r)^t: contained oxygen, discounted, Nm3."""
    return sum(HOURS * flow(b, t) * b["y_product"]
               * lcc.discount(b["rate"], t)
               for t in range(1, b["years"] + 1))


def unit(source, b):
    """Levelised cost = LCC / discounted oxygen, USD per Nm3 of O2."""
    return total(source, b) / oxygen(b)


def difference(other, b, **change):
    """D = LCC(other) - LCC(plant), USD; positive: the plant is cheaper."""
    b = dict(b, **change)
    return total(other, b) - total("plant", b)


# ---- break-even ----------------------------------------------------------
# [start: breakeven]
def switching(other, name, low, high, b=None):
    """Value of the input `name` at which D = 0, or None if D has the same
    sign at low and at high (bisection)."""
    b = b or base()
    return lcc.bisect(lambda x: difference(other, b, **{name: x}),
                      low, high, steps=45)


def even_flow(other, b=None):
    """First-year mean product flow (Nm3/h) at which both cost the same;
    the plant stays as it is, the growth stays g."""
    b = b or base()
    x = switching(other, "scale", 0.02, 1.4, b)
    return None if x is None else x * b["flow"]


def liquid_flow(b):
    """Mean product flow (Nm3/h) at which cylinders cost as much as
    liquid: q = R / (8760 (y_P / y_S) (p_g - p_L - p_road))."""
    return b["rent"] / (HOURS * b["y_product"] / b["y_supplied"]
                        * (cylinder_gas(b) - b["p_liquid"] - road(b)))


def savings(other, b):
    """[D_0, D_1 ... D_N]: cash flow of the other source minus that of
    the plant, not discounted; new zeolite falls in its year.
    Holds when the last filling is used up at the end of the study."""
    if b["years"] % b["zeolite_life"]:
        raise ValueError("unused zeolite at the end: use present()")
    out = [-b["k"] * b["capacity"]]
    for t in range(1, b["years"] + 1):
        d = (sum(yearly(other, b, t).values())
             - sum(yearly("plant", b, t).values()))
        if t % b["zeolite_life"] == 0 and t < b["years"]:
            d -= b["zeolite_mass"] * b["zeolite_price"]
        out.append(d)
    return out


def payback(flows, rate):
    """Years until the discounted sum of the flows is zero, straight line
    inside the year; None if it stays negative."""
    left = flows[0]
    for t, d in enumerate(flows[1:], 1):
        step = d * lcc.discount(rate, t)
        if left + step >= 0:
            return t - 1 - left / step
        left += step
    return None


def return_rate(flows):
    """Real rate r at which sum_t D_t / (1 + r)^t = 0, or None."""
    return lcc.bisect(lambda r: lcc.present(flows, r), 0.0, 2.0, steps=60)
# [end: breakeven]


def sensitivity(b=None):
    """[input, low, high, then D at low and at high for the cylinders and
    for the liquid]; one input changes at a time."""
    b = b or base()
    return [[name, low, high]
            + [round(difference(other, b, **{name: x}))
               for other in ("cylinder", "liquid") for x in (low, high)]
            for name, low, high in RANGES]


# ---- records -------------------------------------------------------------
def choices():
    """(key, value, unit, meaning, public evidence): prices, all assumed."""
    b = base()
    ch2 = "value of chapter 2 (data/constants.yml)"
    own = "chosen for teaching (companion/design/cost.py)"
    return [
        ("cost_study_years", b["years"], "year", "N, study period",
         "PATH 2021 (path2021psa): 10 years is the least life; " + ch2),
        ("cost_discount_rate", b["rate"], "1/year", "r, real rate",
         "chosen for teaching; " + ch2),
        ("cost_plant_price_per_capacity", b["k"], "USD/(Nm3/h)",
         "k, installed, with room and generator",
         "PATH 2021 gives 3300 and 6600 (path2021psa, path2021business); "
         + ch2),
        ("cost_maintenance_share", b["upkeep"], "1/year",
         "m, contract as a part of the price; we take filters and valve "
         "kits as included",
         "5 to 7 % in Manhas et al. 2024 (manhas2024); " + ch2),
        ("cost_zeolite_price", b["zeolite_price"], "USD/kg",
         "p_z, lithium zeolite, delivered",
         own + "; no public price could be opened, 5 to 30 is tested"),
        ("cost_zeolite_life", b["zeolite_life"], "year",
         "years between two new fillings", own + "; no public value read"),
        ("cost_electricity_grid", round(b["p_grid"], 4), "USD/kWh",
         "price of the grid",
         "12 AFN/kWh, a trader in a press report, Herat, January 2024 "
         "(pajhwok2024), rate of exchange from gpp2026; " + ch2),
        ("cost_electricity_diesel", round(b["p_diesel"], 4), "USD/kWh",
         "fuel only, generator at 3/4 load",
         "gpp2026 and generatorsource; " + ch2),
        ("cost_cylinder_price", b["p_cylinder"], "USD",
         "one full 50 L cylinder, delivered",
         "PATH 2021: below 10 in an optimised system (path2021business); "
         + ch2),
        ("cost_cylinder_steel", b["p_steel"], "USD",
         "one steel cylinder of the reserve", "chosen for teaching; " + ch2),
        ("cost_liquid_price", round(b["p_liquid"], 4), "USD/Nm3",
         "p_L, bulk liquid. The source gives a DELIVERED price, an upper "
         "bound; we add the long road, so a part of the road is counted "
         "twice (see cost_liquid_unit_delivered)",
         "PATH 2021: below 5.50 per 6.8 m3 (path2021business), read as "
         "gas at 15 C; " + ch2),
        ("cost_liquid_distance", b["distance"], "km",
         "one way, liquid plant to hospital", "chosen for teaching; " + ch2),
        ("cost_liquid_road_km", round(b["cost_km"], 4), "USD/km",
         "c, truck of 20 t",
         "CAREC 2022, 945 for 500 km (carec2022); " + ch2),
        ("cost_liquid_tank_rent", b["rent"], "USD/year",
         "R, rent and service of the tank",
         "PATH 2021, up to 40 % of the tank price a year (path2021vie); "
         + ch2),
        ("cost_operators", b["operators"], "USD/year",
         "the same for every source", "chosen for teaching; " + ch2)]


def source_rows(s, b):
    """Computed numbers of one source."""
    items, year = present(s, b), yearly(s, b, 1)
    whole = sum(items.values())
    out = [(f"cost_{s}_first_year_{n}", v, "USD/year", 0,
            f"{n}: item of C_1") for n, v in year.items()
           if n != "operators"]
    out += [(f"cost_{s}_first_year", sum(year.values()), "USD/year", 0,
             "C_1, all payments of year 1, operators included")]
    out += [(f"cost_{s}_present_{n}", v, "USD", 0,
             f"{n}: present value over N years") for n, v in items.items()
            if n not in ("operators", "reserve")]
    return out + [
        (f"cost_{s}_lcc", whole, "USD", 0,
         "LCC = C_0 + sum of C_t/(1 + r)^t"),
        (f"cost_{s}_equal_year", whole * src.crf(b["rate"], b["years"]),
         "USD/year", 0, "LCC/a, equal payment every year"),
        (f"cost_{s}_unit", unit(s, b), "USD/Nm3", 3,
         "LCC/sum of O_t/(1 + r)^t, per Nm3 of contained oxygen")]


def even_rows(other, b):
    """Plant against one other source: saving and break-even values."""
    flows = savings(other, b)
    return [
        (f"cost_saving_{other}", difference(other, b), "USD", 0,
         f"D = LCC({other}) - LCC(plant)"),
        (f"cost_payback_{other}", payback(flows, b["rate"]), "year", 1,
         "t at which the discounted savings have paid the price"),
        (f"cost_return_{other}", return_rate(flows), "1/year", 3,
         "r at which D = 0"),
        (f"cost_even_flow_{other}", even_flow(other, b), "Nm3/h", 2,
         "first-year mean product flow at which D = 0, same plant"),
        (f"cost_even_plant_price_{other}",
         switching(other, "k", 0, 1e5, b), "USD/(Nm3/h)", 0,
         "k at which D = 0"),
        (f"cost_even_electricity_{other}",
         switching(other, "p_grid", 0, 5, b), "USD/kWh", 3,
         "price of the grid at which D = 0")]


def rows():
    """(key, value, unit, digits, formula) of every computed number."""
    b = base()
    out = [
        ("cost_electricity_mean", electricity(b), "USD/kWh", 4,
         "p_e = (1 - s_d) p_grid + s_d p_diesel, s_d = 0.05"),
        ("cost_cylinder_gas", cylinder_gas(b), "USD/Nm3", 3,
         "p_g = cylinder price/gas of one cylinder, 99.5 % O2"),
        ("cost_liquid_road", road(b), "USD/Nm3", 4,
         "p_road = 2 L c/n, n = gas of 20 t"),
        ("cost_oxygen_first_year", HOURS * flow(b, 1) * b["y_product"],
         "Nm3/year", 0, "O_1 = 8760 q_1 y_P, contained oxygen"),
        ("cost_oxygen_last_year",
         HOURS * flow(b, b["years"]) * b["y_product"], "Nm3/year", 0,
         "O_N = O_1 (1 + g)^(N - 1)"),
        ("cost_annuity_factor", lcc.annuity(b["rate"], b["years"]),
         "year", 4, "a = (1 - (1 + r)^-N)/r"),
        ("cost_oxygen_discounted", oxygen(b), "Nm3", 0,
         "sum of O_t/(1 + r)^t")]
    for s in SOURCES:
        out += source_rows(s, b)
    plant = present("plant", b)
    out += [
        ("cost_common_operators", plant["operators"], "USD", 0,
         "present value a x yearly cost, in every source"),
        ("cost_common_reserve", plant["reserve"], "USD", 0,
         "manifold_cylinder_count x cost_cylinder_steel, in every source"),
        ("cost_zeolite_charge", b["zeolite_mass"] * b["zeolite_price"],
         "USD", 0, "M p_z, all beds of the plant")]
    delivered = dict(b, distance=0.0)
    out += [
        ("cost_liquid_unit_delivered", unit("liquid", delivered), "USD/Nm3",
         3, "the same LCC with p_road = 0: p_L already pays the road"),
        ("cost_saving_liquid_delivered", difference("liquid", delivered),
         "USD", 0, "D = LCC(liquid, p_road = 0) - LCC(plant)")]
    for other in ("cylinder", "liquid"):
        out += even_rows(other, b)
    out += [
        ("cost_even_cylinder_price",
         switching("cylinder", "p_cylinder", 0, 50, b), "USD", 2,
         "price of a delivered cylinder at which D = 0"),
        ("cost_even_liquid_price",
         switching("liquid", "p_liquid", 0, 10, b), "USD/Nm3", 3,
         "p_L at which D = 0"),
        ("cost_even_flow_cylinder_liquid", liquid_flow(b), "Nm3/h", 2,
         "R/(8760 (y_P/y_S)(p_g - p_L - p_road)), cylinders = liquid, "
         "product flow")]
    return out


PRICES_CH2 = {
    "cost_plant_price_per_capacity", "cost_maintenance_share",
    "cost_electricity_grid", "cost_electricity_diesel",
    "cost_cylinder_price", "cost_cylinder_steel", "cost_liquid_price",
    "cost_liquid_distance", "cost_liquid_road_km", "cost_liquid_tank_rent",
    "cost_operators", "cost_discount_rate"}


def chapter(key):
    """Owner chapter: the prices of chapter 2 there, all others 43."""
    return 2 if key in PRICES_CH2 else 43


def records():
    """Records for bookdata.publish; the note begins with the formula."""
    computed = {"tag": "computed", "retrieved": TODAY, "source":
                "companion/design/cost.py; illustrative, with assumed "
                "prices"}
    out = {}
    for key, value, unit_, note, source in choices():
        out[key] = {"value": value, "unit": unit_, "note": note,
                    "tag": "assumed", "source": source, "retrieved": TODAY}
    for key, value, unit_, digits, note in rows():
        if value is None:
            raise ValueError(f"{key}: no value makes the costs equal")
        value = float(value)
        out[key] = {"value": round(value, digits) if digits
                    else round(value), "unit": unit_, "note": note,
                    **computed}
    out["cost_sensitivity"] = {
        "value": sensitivity(), "unit": "USD", "note":
        "rows: input, low, high, D against cylinders at low and high, "
        "D against liquid at low and high; one input at a time", **computed}
    return out


def report():
    lines = ["Prices are assumed; constant US dollars of the base date", ""]
    for key, r in records().items():
        if key == "cost_sensitivity":
            continue
        mark = "*" if r["tag"] == "assumed" else " "
        lines.append(f"{key:39}{r['value']:>12.10g}{mark} {r['unit']}")
    lines += ["* chosen for teaching", "",
              "D = LCC(other) - LCC(plant), thousand USD, at low and high",
              "input              low      high   cylinders         liquid"]
    for name, low, high, *d in sensitivity():
        lines.append(f"{name:14}{low:8g}{high:10g}"
                     + "".join(f"{x / 1000:8.0f}" for x in d))
    return lines


if __name__ == "__main__":
    write_output(__file__, "cost", report())
