"""Second roads for chapter 22. Slow simulator runs are not repeated."""
import math

import numpy as np
import pytest

from bookdata import read
from ch22 import sizing22 as s


def d(name):
    return read("design", name)


def test_the_design_values_are_rebuilt():
    f, p, w = s.streams(s.CAP, s.PURITY, read("psa", "argon_in_product"),
                        s.PSI)
    assert f.sum() == pytest.approx(d("feed_flow"), rel=1e-3)
    assert w[1] / w.sum() == pytest.approx(d("balance_waste_o2_fraction"),
                                           abs=1e-4)
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    assert s.diameter(d("feed_flow_molar"), g) == pytest.approx(
        d("bed_diameter_needed"), abs=1e-3)
    assert s.zeolite(s.DIA, s.HEIGHT) == pytest.approx(d("bed_zeolite_mass"),
                                               rel=1e-3)
    assert s.dead()["factor"] == pytest.approx(
        d("recovery_factor_dead_gas"), abs=1e-3)
    assert s.estimates()["high"] == pytest.approx(d("recovery_estimate"),
                                                  abs=1e-3)
    q = s.swing()
    assert q["total"] == pytest.approx(d("bed_nitrogen_swing"), abs=1e-3)
    assert q["per_half"] / d("bed_zeolite_mass") == pytest.approx(
        d("bed_nitrogen_needed"), abs=1e-3)


def test_upper_head_without_balls():
    free = s.upper_free()
    assert 1000 * free == pytest.approx(d("vessel_top_free_volume"), abs=.05)
    b = s.DIA / 4                          # slices above the strainer end
    z = np.linspace(b - .08, b, 20001)
    mid = (z[1:] + z[:-1]) / 2
    slices = math.pi * (s.DIA / 2)**2 * (1 - (mid / b)**2) * (z[1] - z[0])
    assert slices.sum() == pytest.approx(free, rel=1e-6)
    assert s.dead_of_the_bed()[2] == pytest.approx(
        d("recovery_factor_dead_gas_bed"), abs=1e-3)
    assert s.dead_of_the_bed(free)[2] == pytest.approx(
        d("recovery_factor_dead_gas_filled"), abs=1e-3)


def test_air_of_the_bed_and_of_the_balance():
    g = read("psa", "product_flow") * read("psa", "specific_feed")
    own = g * d("bed_area") * 3600 / s.MOL_PER_NM3 * s.less_air()
    assert own == pytest.approx(d("feed_flow_simulated"), rel=1e-3)
    assert own * s.YO * s.PSI / s.PURITY == pytest.approx(
        d("feed_product_simulated"), abs=.06)
    kv = d("valve_feed_kv_start"), d("valve_feed_kv_second")
    assert kv[0] / sum(kv) == pytest.approx(s.FEED_START / s.VALVE, abs=2e-3)


def test_dead_factor_by_counting_moles():
    """One half cycle: the simulator needs n_f of air for n_p; now the lower
    space eats air and the upper space eats product."""
    n_f, n_p, low, top, x = 135.4, 18.65, 4.85, 3.34, .5
    before = n_p / n_f
    after = (n_p - x * top) / (n_f + low)
    assert s.dead_factor(low, top, n_f, n_p, x) == pytest.approx(
        after / before)


def test_every_recovery_closes_the_balance():
    for psi in np.linspace(.05, 1, 30):
        f, p, w = s.streams(10, .93, .0415, psi)
        assert f.sum() == pytest.approx((p + w).sum())
        y_w = w[1] / w.sum()
        assert s.recovery_from_analyses(s.YO, .93, y_w) == pytest.approx(psi)


def test_pilot_plant_against_the_numbers_of_the_paper():
    t = s.pilot()                      # table 4 and 5: 14.07 %, 0.39
    assert 100 * t["y_calc"] == pytest.approx(14.07, abs=.05)
    assert t["by_flow"] == pytest.approx(.39, abs=.005)
    e = 1e-6                           # slope by a small step
    a, b = (s.recovery_from_analyses(.2109, .9329, .1353 + k)
            for k in (-e, e))
    assert (a - b) / (2 * e) == pytest.approx(t["slope"], rel=1e-6)


def test_lift_velocity_balances_the_weight_and_agrees_with_chapter_6():
    from ch06.gasflow import lift_velocity
    for P in (1.2e5, 1.96e5, 6e5):
        a, b, rho, _ = s.ergun_terms(P)
        u = s.lift_velocity(P)
        assert a * u + b * u * u == pytest.approx(
            .61 * (1035 - rho) * 9.80665)
        assert u == pytest.approx(lift_velocity(P, 298.15, 1.6e-3, .39,
                                                1035.), rel=1e-3)


def test_diameter_and_product_are_inverse():
    n = s.CAP * s.PURITY / (s.YO * s.PSI) * s.MOL_PER_NM3 / 3600
    D = s.diameter(n, 15.38)
    assert s.product_of(D, 15.38, s.PSI) == pytest.approx(s.CAP)


def test_chance_by_counting():
    rng = np.random.default_rng(4)
    x = 33.5 * np.exp(rng.normal(0, .2, 400_000))
    assert (x < 35).mean() == pytest.approx(s.chance_enough(35, 33.5, .2),
                                            abs=.003)


def test_equal_purity_is_the_stricter_comparison():
    m, sim, f = s.factor_equal_purity()
    assert m == pytest.approx(.926 * 1.2 / (.21 * 16.9), rel=.01)
    assert f < 31.4 / 34


def test_height_does_not_change_the_zeolite_when_every_flow_follows():
    c = s.cases()
    a, b = c["design"], c["height 1.6 m"]
    assert a["bed_size"] == pytest.approx(b["bed_size"], rel=.03)
    assert math.isclose(b["length"], 1.6)


def test_the_cycle_is_that_of_the_project():
    from ch22 import variants22 as v
    assert [v.BASE.t_pr, v.BASE.t_ad, v.BASE.t_eq] == [
        d("cycle_pressurise_time"), d("cycle_adsorb_time"),
        d("cycle_equalise_time")] == [7, 32, 4]
    assert v.BASE.C_eq == pytest.approx(4.5e-5)
    assert v.FEED_FULL_AT == pytest.approx(1e5 * d("feed_valve_full_at"))
    assert s.opening_velocity(3.4e-5, 1.962e5) / s.lift_velocity(
        1.962e5) == pytest.approx(d("bed_lift_ratio"), abs=2e-3)
    assert s.opening_velocity(5e-5, v.FEED_FULL_AT) / s.lift_velocity(
        v.FEED_FULL_AT) == pytest.approx(d("bed_lift_ratio_full"), abs=2e-3)


def test_simulated_lift_stays_below_the_limit_only_in_the_chosen_design():
    c = s.cases()
    top = {k: max(x["ratio"] for x in r["loads"].values())
           for k, r in c.items()}
    assert max(top[k] for k in ("design", "Herat", "Kabul", "feed 10 C",
                                "feed 40 C")) < .7
    assert min(top[k] for k in ("one stage", "base equalising",
                                "height 1.6 m")) > .7
    assert top["height 2.0 m"] > 1


def test_hand_ratio_passes_the_limit_at_height_but_the_simulator_not():
    c = s.cases()
    for site, hand in (("Herat", .72), ("Kabul", .75)):
        P = c[site]["start"]
        assert s.opening_velocity(s.FEED_START, P) / s.lift_velocity(
            P) == pytest.approx(hand, abs=.005)
        assert c[site]["loads"]["pressurise"]["ratio"] < .7


def test_nitrogen_of_one_bed():
    net, eq, purge = s.one_bed()
    assert net == pytest.approx(d("bed_nitrogen_needed"), rel=.01)
    assert abs(eq - purge) < .01 * net


def test_head_by_slices():
    n, D = 20000, .6
    z = (np.arange(n) + .5) / n * D / 4
    area = math.pi * (D / 2)**2 * (1 - (z / (D / 4))**2)
    assert area.sum() * D / 4 / n == pytest.approx(math.pi * D**3 / 24,
                                                   rel=1e-6)


def test_energy_relation_gives_the_column_of_the_simulator():
    for t, _, psi, _, _, e, _ in s.cycle_table():
        assert .93 * s.compression_work() / (psi / 100 * s.YO) \
            == pytest.approx(e, abs=.011), t


def test_receiving_bed_velocity():
    u = 4.5e-5 * d("cycle_pressure_high") * 8.314 * 298.15 \
        / d("cycle_pressure_low")
    assert u == pytest.approx(d("bed_velocity_down_max"), abs=2e-3)
