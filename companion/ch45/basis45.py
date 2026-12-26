"""Chapter 45: what is given and what this chapter chose. No calculation.

design(name) reads the project from companion/design by name; CHOICE holds
the few values that belong to this chapter, each assumed for teaching and
repeated in its data section.
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
COMPANION = os.path.dirname(HERE)
if COMPANION not in sys.path:
    sys.path.insert(0, COMPANION)
from bookdata import constant, read                            # noqa: E402

CHOICE = {
    "demand_uncertainty": 6.46,   # Nm3/h, standard uncertainty (Ch 20)
    "service_pressure": 6.83e5,   # Pa absolute, mean of the year (Ch 24)
    "test_uncertainty": 0.01,     # relative, 1 sigma, flow test (Ch 38)
    "k_crown": 2.0, "k_side": 2.5,          # local / hoop stress (Ch 31)
    "cost_exponent": 0.6,         # cost ~ size^m, recalled
    "pessimistic_product": 30.2,  # Nm3/h, 21 x (0.60/0.50)^2, median Ch 44
    "fan": 2.2,                   # kW, fan of the package (Ch 24)
    "test_air_temperature": 25.0,           # C, factory at sea level, dry
    "booster_efficiency": 0.60,   # shaft, delivery booster (Ch 26)
    "inhaled_flow": 30.0,         # L/min at sea level, example of Ch 1
}
TRAINS_ALT, CAPACITY_ALT = 3, 20.0          # the rejected plant
STAFFED = {"intensive care": 20, "surgery": 35}     # the second hospital


def design(name):
    """A value of the project, by its published name."""
    return read("design", name)


# Values of other chapters under the names of this one.
CHOICE.update(
    discharge_gauge=design("compressor_rated_gauge") * 1e5,        # Pa, WHO
    design_pressure=design("vessel_design_pressure") / 10,         # MPa gauge
    allowable=design("vessel_allowable_stress")
    * design("vessel_joint_efficiency"),                           # MPa, S E
    corrosion=design("vessel_corrosion_allowance"),                # mm
    swing_herat=design("vessel_pressure_range_herat"),             # bar
    maker_air_factor=design("rule_feed_air_air_factor"),
    model_equal_purity=read("ch22", "recovery_factor_equal_purity"))


def site(name):
    """Air pressure (Pa), hot day (K), water pressure (Pa)."""
    if name == "factory":
        return {"P": 101325.0, "T": CHOICE["test_air_temperature"] + 273.15,
                "p_w": 0.0}
    return {"P": design(f"site_{name}_pressure_standard") * 1000,
            "T": design(f"site_{name}_temperature_hot") + 273.15,
            "p_w": design(f"site_{name}_water_pressure_hot") * 1000}


__all__ = ["CHOICE", "constant", "design", "site"]
