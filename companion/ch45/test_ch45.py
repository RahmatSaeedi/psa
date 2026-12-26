"""Second roads for the chain of chapter 45: python -m pytest companion/ch45"""
from __future__ import annotations

import math
import os
import random
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from ch45 import chain45 as c45                                # noqa: E402
from ch45.basis45 import design, site                          # noqa: E402
from design import demand, process                             # noqa: E402


def test_basis_is_the_published_one():
    assert c45.basis() == pytest.approx(design("demand_design_peak"), abs=.01)


def test_basis_by_drawing_patients():
    """Draw every bed of the busiest hour (13 h) with a coin: 95 % point."""
    rng, hour, grow = random.Random(5), 13, demand.growth(10)
    fixed = demand.theatres(hour) * grow
    flows = []
    for _ in range(6000):
        q = fixed
        for a in demand.AREAS:
            p = demand.probability(a, True)
            q += a.flow * demand.wave(a, hour) * sum(
                rng.random() < p for _ in range(round(a.beds * grow)))
        flows.append(demand.nm3h(q / .95))
    flows.sort()
    assert flows[int(.95 * 6000)] == pytest.approx(c45.basis(), rel=.04)


def test_oxygen_is_conserved_along_the_chain():
    """Count molecules: suction volume -> oxygen in -> product and waste."""
    s = site("herat")
    volume = c45.feed(35.0) * c45.free_air(s["P"], s["T"], s["p_w"])
    dry = (s["P"] - s["p_w"]) * volume / 3600 / (c45.R * s["T"])    # mol/s
    oxygen_out = 35.0 * .93 * c45.MOL / 3600
    assert oxygen_out / (dry * c45.Y_O) == pytest.approx(.45)
    waste = design("balance_waste_o2") * c45.MOL / 3600
    assert dry * c45.Y_O == pytest.approx(oxygen_out + waste, rel=1e-3)


def test_power_by_integration():
    """integral of V dP along P V^1.4 = const, 20000 slices."""
    P1, P2, V = 90093.0, 840093.0, 454.5 / 3600
    n = 20000
    h = (P2 - P1) / n
    work = sum(V * (P1 / (P1 + (i + .5) * h))**(1 / 1.4) * h
               for i in range(n))
    assert c45.power(454.5, P1, P2, 1.0) == pytest.approx(work / 1000, rel=1e-5)


def test_published_design_agrees():
    assert c45.feed(35.0) == pytest.approx(design("feed_flow"), rel=1e-3)
    ratio = c45.lifting(process.lifting()["pressure"], 6e5)
    assert ratio == pytest.approx(design("bed_lift_ratio"), abs=2e-3)


def test_states_by_drawing():
    rng, n, hits = random.Random(3), 400_000, [0] * 4
    q, common, dark, plan = .9 * 48 / 2048, .1 * 48 / 2048, .001, 300 / 8760
    for _ in range(n):
        if rng.random() < common or rng.random() < dark:
            hits[0] += 1
            continue
        m = 3 - (rng.random() < plan)
        hits[m - sum(rng.random() < q for _ in range(m))] += 1
    for p, k in c45.states(3):
        assert hits[k] / n == pytest.approx(p, abs=4 * math.sqrt(p / n) + 1e-6)
    assert sum(p for p, _ in c45.states(3)) == pytest.approx(1)


def test_states_against_the_published_sum():
    assert c45.missing(2, 35, 25)[0] == pytest.approx(
        design("outage_hours_generation"), rel=.03)


def test_kabul_is_a_ratio_of_densities():
    h, k = c45.place("herat", 454.5), c45.place("kabul", 454.5)
    a, b = site("herat"), site("kabul")
    dens = ((b["P"] - b["p_w"]) / b["T"]) / ((a["P"] - a["p_w"]) / a["T"])
    assert k["product"] / h["product"] == pytest.approx(dens)
    assert k["product"] < design("demand_design_peak") < h["product"]


def test_vessel_against_chapter_31():
    assert c45.wall_pressure() == pytest.approx(3.579, abs=.002)
    assert c45.stress_range(5, 2.5) == pytest.approx(92.53, abs=.02)
    assert c45.stress_range(8, 2.0) == pytest.approx(42.5, abs=.1)
    years = c45.life(c45.stress_range(8, 2.0)) / design("cycles_per_year")
    assert years == pytest.approx(design("vessel_life_crown"), abs=.1)


def test_plate_in_kabul_followed_molecule_by_molecule():
    """Weakest machine that passes: filter, 5 % less flow, 3 % lost."""
    s = site("kabul")
    size = c45.place("kabul", 490.264)["plate"]
    behind = s["P"] - 1500.0
    dry = (behind * (1 - s["p_w"] / s["P"]) * .95 * size / 3600
           / (c45.R * s["T"]))                               # mol/s
    assert .97 * dry * 3600 / c45.MOL == pytest.approx(345.3, abs=.2)


def test_compressor_against_the_design():
    s = site("herat")
    volume = design("feed_flow") * c45.free_air(s["P"], s["T"], s["p_w"])
    assert c45.plate(volume, s["P"]) == pytest.approx(
        design("compressor_suction_needed"), abs=1)
    assert c45.package(510, s["P"], s["P"] + 7.5e5) == pytest.approx(
        design("compressor_power_rated"), abs=.1)
    assert c45.energy_full()[-1] == pytest.approx(
        design("energy_specific_full"), abs=.003)


def test_generator_against_the_design():
    assert c45.engine_limit(design("compressor_power_rated"), .836) == (
        pytest.approx(design("generator_limit_engine"), abs=.5))
    assert c45.start_limit() == pytest.approx(
        design("generator_limit_start"), abs=.5)


def test_booster_against_the_design():
    """n R T/(k eta) (r^k - 1) by slices of V dP, and the gas of the tank."""
    n, P1, P2, T = 35 * c45.MOL / 3600, 4.82e5, 8e5, 315.15
    m, h = 20000, (8e5 - 4.82e5) / 20000
    work = sum(n * c45.R * T / P1 * (P1 / (P1 + (i + .5) * h))**(1 / 1.4) * h
               for i in range(m))
    assert P2 > P1 and work / .6 / 1000 == pytest.approx(
        design("delivery_booster_power"), abs=.01)
    gas = c45.tank_gas(design("oxygen_tank_volume"), 7, 5.40093, T)
    assert gas == pytest.approx(design("oxygen_tank_gas"), abs=.01)


def test_tank_carries_the_restart():
    """Empty the tank in steps of 10 ms: gas kept warm, cooled by its own
    expansion with heat from the wall, and without any heat."""
    V, T, n_out = design("oxygen_tank_volume"), 315.15, 33.54 * c45.MOL / 3600
    each, bore = design("oxygen_tank_volume_each"), 1.2
    shell = (each - math.pi * bore**3 / 12) / (math.pi * bore**2 / 4)
    area = 2 * (math.pi * bore * shell + 2 * 1.084 * bore**2)
    cv, minutes = 2.5 * c45.R, []
    for h in (0.0, 5.0, 1e4):
        n, t, s = 7e5 * V / (c45.R * T), T, 0.0
        while n * c45.R * t / V > 5.40093e5:
            t += .01 * (h * area * (T - t) - n_out * c45.R * t) / (n * cv)
            n -= .01 * n_out
            s += .01
        minutes.append(s / 60)
    assert minutes[0] == pytest.approx(
        design("oxygen_tank_time_adiabatic"), abs=.1)
    assert minutes[1] == pytest.approx(
        design("oxygen_tank_time_cooling"), abs=.1)
    assert minutes[2] == pytest.approx(
        design("oxygen_tank_time_peak"), abs=.1)
    assert minutes[1] > design("plant_restart_time") > minutes[0]


def test_lifting_cases():
    rows = c45.openings()
    assert [round(r[2], 2) for r in rows] == [.61, .64, .66]
    assert all(r[2] < .70 for r in rows)
    assert c45.lifting(rows[2][1], 6e5) > c45.lifting(rows[1][1], 6e5) > .70


def test_bedside_flow_against_chapter_1():
    """Sea -> Herat -> Kabul must end where chapter 1 ends: 7.94 L/min."""
    wet, rich = 47 * .133322, .93 - c45.Y_O

    def flow(P):
        sea = c45.Y_O + rich * 6 / 30
        y = sea * (101.325 - wet) / (P - wet)
        return 30 * P / 101.325 * (y - c45.Y_O) / rich
    herat, kabul = (flow(site(c)["P"] / 1000) for c in ("herat", "kabul"))
    assert kabul == pytest.approx(7.94, abs=.02)
    assert c45.bedside_ratio(herat, 30 * site("herat")["P"] / 101325) == (
        pytest.approx(kabul / herat, rel=1e-3))


def test_bolts_against_the_design():
    assert c45.bolt_pull(.4) == pytest.approx(design("vessel_anchor_pull"),
                                              abs=.01)
    assert c45.bolt_pull(.475) == pytest.approx(2.46, abs=.02)     # Ch 31
