"""Tests of demand.py, outdoor.py and rules.py against independent facts."""
import math
import os

import pytest

from bookdata import problems
from design import demand, outdoor, rules


# ---- demand ---------------------------------------------------------------
def test_hospital_has_200_beds():
    assert sum(a.beds for a in demand.AREAS) == 200


def test_normal_flow_by_the_ideal_gas_law():
    moles = 101325 * 1e-3 / (8.314462618 * 293.15)       # in one litre
    assert demand.nm3h(1) == pytest.approx(
        moles * 60 * 8.314462618 * 273.15 / 101325, rel=1e-9)


def test_one_area_by_hand():
    medicine = next(a for a in demand.AREAS if a.name == "medicine")
    assert demand.average(medicine) == pytest.approx(50 * .85 * .2 * 5)


def test_daily_wave_keeps_the_average():
    by_area = sum(demand.average(a) for a in demand.AREAS)
    rooms = sum(demand.theatres(h) for h in demand.HOURS) / 24
    assert demand.summary()["average"] == pytest.approx(
        (by_area + rooms) / 0.95)


def test_chance_against_a_simulated_hospital():
    import numpy as np
    rng = np.random.default_rng(1)
    total = sum(rng.binomial(a.beds, demand.probability(a, True), 200_000)
                * a.flow for a in demand.AREAS) / (1 - demand.LEAK)
    assert demand.chance(True) == pytest.approx(total.std(), rel=0.01)
    above = (total > total.mean() + demand.Z95 * demand.chance(True)).mean()
    assert 0.03 < above < 0.07


def test_order_of_the_cases():
    for v in demand.scenarios().values():
        assert (v["average"] < v["busiest_hour"] < v["peak"]
                < v["short_peak"])
    s = demand.scenarios()
    assert s["base"]["peak"] < s["winter"]["peak"] < s["design"]["peak"]
    assert demand.emergency() > s["design"]["average"]


def test_against_published_figures():
    # pooled share of admitted adults with low blood oxygen, 95 % interval
    assert 0.049 < demand.adult_fraction() < 0.187
    # below the peak of the Indian standard for a 200-bed district hospital
    assert (demand.scenarios()["design"]["short_peak"]
            < 107 * 10 + 15 * 30)


# ---- outdoor --------------------------------------------------------------
def test_standard_atmosphere():
    assert outdoor.air_pressure(0) == pytest.approx(101.325)
    # steps of 1 m of the hydrostatic law, a different calculation
    p, rgas = 101325.0, 8.314462618 / 0.0289644
    for z in range(1790):
        p -= p * 9.80665 / (rgas * (288.15 - 0.0065 * (z + 0.5)))
    assert outdoor.air_pressure(1790) == pytest.approx(p / 1000, rel=1e-4)


@pytest.mark.parametrize("city", outdoor.CITIES)
def test_pressure_agrees_with_the_station(city):
    c = outdoor.conditions(city)
    assert c["pressure_standard"] == pytest.approx(
        c["pressure_measured"], rel=0.01)


@pytest.mark.parametrize("city", outdoor.CITIES)
def test_water_agrees_with_humidity_of_the_station(city):
    for r in outdoor.climate(city):
        from_rh = r["rh_mean"] / 100 * outdoor.psat(r["t_mean"]) * 10
        assert from_rh == pytest.approx(r["p_water"], rel=0.17)


def test_dew_point_inverts_psat():
    for t in (-20, 3, 21.2, 40):
        assert outdoor.dew_point(outdoor.psat(t)) == pytest.approx(t)


@pytest.mark.parametrize("city", outdoor.CITIES)
def test_design_lies_between_mean_and_record(city):
    c, rows = outdoor.conditions(city), outdoor.climate(city)
    assert (max(r["t_max_mean"] for r in rows) < c["temperature_hot"]
            < c["temperature_record_max"])
    assert (c["temperature_record_min"] < c["temperature_cold"]
            < min(r["t_min_mean"] for r in rows))
    assert c["free_air_hot"] > 1


# ---- rules ----------------------------------------------------------------
def test_air_factor_closes_the_oxygen_balance():
    psi = rules.recovery(11, 0.93)
    oxygen_in, product = 11 * 0.209476, 0.93
    waste = (oxygen_in - product) / (11 - 1)
    assert 0.3 < psi < 0.5
    assert 10 * waste + product == pytest.approx(oxygen_in)
    # the pilot plant, set 8: 11.3 Nm3 of air per Nm3 at 93.29 %
    assert rules.recovery(11.3, 0.9329) == pytest.approx(0.39, abs=0.01)


def test_published_bed_size_factor_counts_one_column():
    oxygen = 1.70 * 24 / 1000 * 0.9329 * 31.998 / (
        rules.product_density(0.9329) * rules.NORMAL_VOLUME)     # t/d
    assert 205 < 8.69 / oxygen < 286                # range in the abstract
    assert 2 * 8.69 / oxygen > 286


def test_normal_volume():
    assert rules.NORMAL_VOLUME == pytest.approx(
        8.314462618 * 273.15 / 101.325, abs=1e-3)


def test_strokes():
    assert rules.strokes(120, 8760, 1) == 262800


def test_rules_md_is_up_to_date():
    path = os.path.join(os.path.dirname(rules.__file__), "rules.md")
    with open(path, encoding="utf-8") as fh:
        assert fh.read() == rules.markdown()


# ---- records --------------------------------------------------------------
def test_records_are_complete_and_do_not_collide():
    parts = [m.records() for m in (demand, outdoor, rules)]
    together = {k: r for p in parts for k, r in p.items()}
    assert len(together) == sum(map(len, parts))
    for key, record in together.items():
        assert not problems(record), (key, problems(record))
        values = record["value"]
        for v in values if isinstance(values, list) else [values]:
            assert math.isfinite(v)
