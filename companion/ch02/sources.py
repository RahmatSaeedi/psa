"""Chapter 2: three oxygen sources compared on equal terms.

    python companion/ch02/sources.py

Money is in US dollars of the year of the study (real prices). Every volume of oxygen
is dry gas at 0 C and 101.325 kPa (Nm3). Demand is counted as CONTAINED oxygen.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402

HOURS = 8760.0
V_MOLAR = constant("gas_constant") * 273.15 / 101325 * 1000        # L/mol at 0 C, 1 atm
M_O2 = constant("oxygen_molar_mass")
RHO_N = M_O2 / V_MOLAR                                             # kg/Nm3


# ---- cylinder ----------------------------------------------------------------
# [start: cylinder]
def usable_volume(water, dens_full, dens_left):
    """Nm3 that leave a cylinder of `water` litres; densities in mol/L."""
    return water * (dens_full - dens_left) * V_MOLAR / 1000


def cylinders_per_day(demand, usable):
    """demand in Nm3/h"""
    return 24 * demand / usable
# [end: cylinder]


# ---- liquid ------------------------------------------------------------------
def expansion():
    """Nm3 of gas from 1 m3 of boiling liquid."""
    return constant("lox_density_boiling") / RHO_N


def heat_leak(rate_per_day, gross_m3):
    """W, from the evaporation rate (share of the content per day)."""
    return rate_per_day * constant("lox_density_boiling") * gross_m3 \
        * constant("lox_latent_heat") * 1000 / 86400


def boil_off(leak):
    """Nm3 of gas per hour made by a heat leak in W."""
    return leak / (constant("lox_latent_heat") * 1000) * 3600 / RHO_N


def tank_volume(demand, interval_h, reserve_h, fill=0.95):
    """m3 of liquid tank for a demand in Nm3/h."""
    return demand * (interval_h + reserve_h) / (expansion() * fill)


# ---- road --------------------------------------------------------------------
def road_cost(distance, cost_km, load):
    """USD per Nm3: there and back, `load` Nm3 on the truck."""
    return 2 * distance * cost_km / load


# ---- reserve -----------------------------------------------------------------
def refill_time(demand, gap_h, surplus):
    return demand * gap_h / surplus


# ---- money -------------------------------------------------------------------
# [start: crf]
def crf(rate, years):
    """Equal yearly payment for 1 unit of money paid at the start."""
    if rate == 0:
        return 1 / years
    return rate / (1 - (1 + rate) ** -years)
# [end: crf]


# ---- the comparison ----------------------------------------------------------
def base():
    """Inputs that do not belong to the project."""
    afn = constant("diesel_price_usd") / constant("diesel_price_afn")
    litres = constant("generator_diesel_flow_100kw") * 3.785411784 / 75
    full, left = constant("oxygen_molar_density_150bar_20c"), constant("oxygen_molar_density_10bar_20c")
    water = constant("cylinder_water_volume")
    return dict(
        water=water, full=full, left=left, usable=usable_volume(water, full, left),
        gross=constant("cylinder_tare_mass") + water * full * M_O2 / 1000,
        p_cyl=constant("cylinder_price_delivered"), own=constant("cylinder_own_price"), own_life=20,
        p_lox=constant("lox_price_per_68m3") / (6.8 * 273.15 / 288.15),
        km=constant("lox_haul_distance"), cost_km=constant("truck_cost_20t_500km") / 500,
        rent=constant("lox_tank_rent"),
        k=constant("psa_capital_per_capacity"), m=constant("psa_maintenance_share"),
        life=constant("psa_life"), r=constant("real_discount_rate"),
        p_grid=constant("electricity_price_afn") * afn, litres_kwh=litres,
        p_diesel=litres * constant("diesel_price_usd"), outage=constant("grid_outage_share"),
        staff=constant("operators_annual_cost"), reserve=constant("reserve_hours"),
        stop=constant("psa_outage_share_ch02"),
        y_sup=constant("purity_supplied_oxygen"), y_psa=constant("purity_psa_93"))


def electricity_price(b):
    return (1 - b["outage"]) * b["p_grid"] + b["outage"] * b["p_diesel"]


# [start: annual]
def annual(b, demand, capacity, energy):
    """Fixed cost F (USD/yr) and variable cost v (USD per Nm3 of contained oxygen) of
    the three sources. demand: mean contained oxygen (Nm3/h); capacity: installed
    product flow (Nm3/h); energy: kWh per Nm3 of product."""
    cylinder = b["p_cyl"] / (b["usable"] * b["y_sup"])
    # reserve cylinders
    store = demand * b["reserve"] / (b["usable"] * b["y_sup"])
    store_cost = store * b["own"] * crf(b["r"], b["own_life"])
    truck = 20000 / RHO_N                      # Nm3 on a 20 t load
    lox = (b["p_lox"] + road_cost(b["km"], b["cost_km"], truck)) / b["y_sup"]
    capital = b["k"] * capacity
    common = b["staff"] + store_cost
    return {
        "cylinder": (common, cylinder),
        "lox": (common + b["rent"], lox),
        "psa": (common + capital * (crf(b["r"], b["life"]) + b["m"]),
                (1 - b["stop"]) * energy * electricity_price(b) / b["y_psa"]
                + b["stop"] * cylinder)}


def unit_cost(pair, demand):
    fixed, variable = pair
    return fixed / (HOURS * demand) + variable


def crossing(one, two):
    """Mean demand (Nm3/h) at which two sources cost the same."""
    return (two[0] - one[0]) / (one[1] - two[1]) / HOURS
# [end: annual]


def switching(b, demand, capacity, energy, key, one, two, lo, hi):
    """Value of input `key` at which source one costs the same as source two (bisection);
    None if the sign of the difference does not change between lo and hi."""
    def diff(x):
        c = annual(dict(b, **{key: x}), demand, capacity, energy)
        return unit_cost(c[one], demand) - unit_cost(c[two], demand)
    a, z = diff(lo), diff(hi)
    if a * z > 0:
        return None
    for _ in range(80):
        mid = (lo + hi) / 2
        if diff(mid) * a > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def spread(b, demand, capacity, energy, one, two, ranges):
    """Difference of unit cost one - two at the two ends of each input, one at a time."""
    out = []
    for key, lo, hi in ranges:
        row = []
        for x in (lo, hi):
            bb, e = (b, x) if key == "energy" else (dict(b, **{key: x}), energy)
            c = annual(bb, demand, capacity, e)
            row.append(unit_cost(c[one], demand) - unit_cost(c[two], demand))
        out.append((key, lo, hi, *row))
    return out
