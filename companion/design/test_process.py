"""Tests of process.py and publish.py; expected values by hand."""
import math

import numpy as np
import pytest

from bookdata import FIELDS, constant, problems
from design import process, publish

NM3 = 101325 / (8.314462618 * 273.15)          # mol in one Nm3, 44.615


def test_feed_flow_by_hand():
    # 35 x 0.93 = 32.55 Nm3/h of O2; / 0.45 = 72.33; / 0.2095 = 345.3
    assert process.feed_flow(0.45) == pytest.approx(345.3, rel=1e-3)


def test_oxygen_balance_gives_the_recovery_back():
    b = process.balance()
    assert b["product"][1] / b["feed"][1] == pytest.approx(0.45)
    assert b["product"].sum() == pytest.approx(process.CAPACITY)
    assert np.all(b["waste"] > 0)
    assert (b["waste"] + b["product"]).sum() == pytest.approx(
        process.feed_flow(process.RECOVERY))


def test_zeolite_mass_by_hand():
    # 0.61 x 1035 = 631.35 kg/m3; pi/4 x 0.36 x 1.2 = 0.33929 m3
    assert process.bed()["mass"] == pytest.approx(631.35 * 0.33929, rel=1e-3)


def test_chosen_diameter_is_enough_but_not_wasteful():
    need = process.bed()["diameter_needed"]
    assert need <= process.DIAMETER < 1.1 * need


def test_head_volume():
    # half of an ellipsoid with half axes D/2, D/2, D/4
    d = process.DIAMETER
    half = 0.5 * 4 / 3 * math.pi * (d / 2)**2 * (d / 4)
    assert process.volumes()["head"] == pytest.approx(half)


def test_design_recovery_between_data_sheets_and_simulator():
    r = process.recovery_estimate()
    assert process.RECOVERY <= r["estimate"] < r["simulated"]
    assert process.RECOVERY > 0.93 / (0.209476 * 11)       # air factor 11


def test_dead_gas_by_hand():
    # n_low 4.85, n_top 3.34 mol; first basis 0.910/1.036
    r = process.recovery_estimate()
    assert r["dead"] == pytest.approx(
        (1 - 1.671 / 18.65) / (1 + 4.846 / 135.4), abs=5e-4)
    # flows of the bed: 184.0 - 4.85 = 179.1, 18.65 + 1.67 = 20.32
    assert process.dead_of_bed() == pytest.approx(
        (1 - 1.671 / 20.32) / (1 + 4.846 / 179.1), abs=5e-4)
    # 9.92 L without balls: 0.6 x 9.92 x 0.1182 = 0.70 mol more on top
    top = (3.342 + 0.6 * 9.919 * 0.1182) / 2
    assert process.dead_of_bed(process.top_free()) == pytest.approx(
        (1 - top / (18.65 + top)) / (1 + 4.846 / 179.1), abs=5e-4)
    # the two corrections cancel: the published value is kept
    assert process.dead_of_bed(process.top_free()) == pytest.approx(
        r["dead"], abs=1.5e-3)


def test_free_space_of_the_upper_head():
    # whole head for a strainer as long as the head is deep; none for 0
    assert process.top_free(0.0) == pytest.approx(0)
    assert process.top_free(process.DIAMETER / 4) == pytest.approx(
        process.volumes()["head"])
    # slices of the ellipsoid from 70 to 150 mm
    n, a, b = 20000, 0.3, 0.15
    dz = 0.08 / n
    v = sum(math.pi * a**2 * (1 - ((0.07 + (i + 0.5) * dz) / b)**2) * dz
            for i in range(n))
    assert process.top_free() == pytest.approx(v, rel=1e-6)


def test_air_of_the_simulator_and_of_the_balance():
    # 15.385 x 0.28274 x 0.9791 x 80.69 = 343.7 (flux read to 4 figures)
    s = process.simulated_air()
    assert s["air"] == pytest.approx(343.5, abs=0.3)
    # why it is less: area (0.600/0.595)^2 = +1.6 %, cycle -2.1 %
    need = process.bed()["diameter_needed"]
    assert s["air"] / process.feed_flow(0.45) == pytest.approx(
        (process.DIAMETER / need)**2 * s["factor"], rel=1e-6)
    assert s["product"] > process.reserve()["peak"]


def test_bed_is_not_lifted_in_either_stage():
    limit = constant("fluidization_margin")
    assert process.lifting()["ratio"] <= limit
    assert process.lifting(process.BASE.C_feed,
                           process.FEED_FULL_AT)["ratio"] <= limit
    # with one stage the bed would be lifted: the reason for two
    assert process.lifting(process.BASE.C_feed)["ratio"] > limit


def test_simulator_agrees_that_the_project_cycle_does_not_lift():
    limit = constant("fluidization_margin")
    for case in ("project, feed soft", "the last in Herat"):
        assert max(process.simulated(case)["lift"].values()) <= limit
    # the hand formula (choked valve) is an upper bound of the simulation
    soft = process.simulated("project, feed soft")["lift"]["pressurise"]
    assert soft <= process.lifting()["ratio"]
    # and the valves of the base case are too large for a real bed
    assert process.simulated("base case")["lift"]["pressurise"] > limit


def test_cycle_length_is_that_of_the_simulator():
    assert process.PLAN.t_cycle == process.BASE.t_cycle == 86


def test_lifting_velocity_balances_the_weight():
    v = process.lifting()
    flux = v["u_mf"] * v["pressure"] / (8.314462618 * 298.15)
    rho = v["pressure"] * 0.0289644 / (8.314462618 * 298.15)
    weight = 0.61 * (1035 - rho) * 9.80665 * 1.2
    assert process.pressure_drop(flux, v["pressure"]) == pytest.approx(
        weight, rel=1e-3)


def test_nitrogen_fits_in_the_zeolite():
    n = process.nitrogen_check()
    held = (0.7808 * 345.3 - 1.0) * NM3 / 3600 * 43 / 214.2
    assert n["need"] == pytest.approx(held, rel=0.01)
    assert n["used"] < 0.85


def test_water_by_hand():
    # 1 % by moles: 345.25 Nm3/h x 44.615 x 0.01/0.99 x 0.018015 kg
    w = process.water(1.0, 100.0)
    assert w["intake"] == pytest.approx(
        process.feed_flow(0.45) * NM3 / 99 * 0.01801528, rel=1e-6)
    assert w["intake"] == pytest.approx(w["beds"] + w["condensate"])


def test_capacity_and_reserve():
    f = process.reserve()
    assert f["needed"] == process.TRAINS - 1               # N + 1
    assert f["peak"] <= process.CAPACITY
    assert f["emergency"] <= process.TRAINS * process.CAPACITY
    assert f["event_gas"] == pytest.approx(
        (f["short_peak"] - 35) / 4)


def test_availability_against_a_simulated_repair_history():
    """Alternating exponential times: the up part is MTBF/(MTBF+MTTR)."""
    rng = np.random.default_rng(2)
    up = rng.exponential(process.MTBF, 400_000).sum()
    down = rng.exponential(process.MTTR, 400_000).sum()
    a = process.availability()
    assert math.sqrt(a["both"]) == pytest.approx(up / (up + down), rel=1e-3)
    # 48/2048 = 0.02344; 0.1 of it is the common cause
    assert a["parts"]["common"] == pytest.approx(0.0023438, rel=1e-3)
    assert a["one"] < a["plant"] < 1


def test_backup_covers_both_cases():
    assert process.BACKUP_VOLUME >= max(process.backup()["needs"])


# ---- publishing -----------------------------------------------------------
def test_records_have_six_fields():
    for key, r in process.records().items():
        assert not problems(r), key
        assert set(r) == set(FIELDS), key


def test_a_key_that_exists_twice_is_an_error():
    with pytest.raises(ValueError, match="'x' is in a and in b"):
        publish.merge({"a": {"x": 1}, "b": {"x": 2}})


def test_all_existing_modules_merge():
    import importlib
    parts = {m: importlib.import_module("design." + m).records()
             for m in publish.existing()}
    merged = publish.merge(parts)
    assert len(merged) == sum(map(len, parts.values()))
    assert "{" not in publish.notes(merged)        # every key is filled in


def test_numbers_typed_in_the_notes():
    # psi with the other two factors: 0.6115 x 0.9208 x 0.91 = 0.5124
    r = process.recovery_estimate()
    rest = r["estimate"] / r["dead"]
    assert rest * process.dead_of_bed() == pytest.approx(0.458, abs=6e-4)
    top = (r["top"] + 0.6 * process.top_free() * r["drop"]
           / (process.R * process.BASE.T_feed))
    severe = (1 - 0.5 * top / 18.65) / (1 + r["low"] / 135.4)
    assert severe == pytest.approx(0.861, abs=6e-4)
    assert rest * severe == pytest.approx(0.441, abs=6e-4)
