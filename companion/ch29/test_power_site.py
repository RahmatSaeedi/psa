import json
import math
import os

import pytest
from ch29 import chapter29 as c29, power_site as p


def test_label_current_from_output_efficiency_and_cos():
    m = c29.MOTOR                                     # ABB: 100 A, 354 N m on the same line of the catalogue
    s = p.input_kw(m["kw"], m["eta"]) / m["cos"]
    assert p.line_current(s) == pytest.approx(m["amp"], rel=0.002)
    assert m["kw"] * 1000 / (2 * math.pi * m["rpm"] / 60) == pytest.approx(m["tn"], rel=0.002)


def test_power_factor_is_the_mean_of_u_times_i():
    n, phi = 5000, 0.7
    mean = sum(2 * math.sin(2 * math.pi * k / n) * math.sin(2 * math.pi * k / n - phi) for k in range(n)) / n
    assert mean == pytest.approx(math.cos(phi), abs=1e-9)


def test_three_phase_power_is_constant():
    for w in (0.0, 0.3, 1.1, 2.9):
        s = sum(2 * math.sin(w - 2 * math.pi * j / 3) * math.sin(w - 2 * math.pi * j / 3 - 0.6) for j in range(3))
        assert s == pytest.approx(3 * math.cos(0.6))


def test_load_sum_by_hand():
    P, Q, S = p.load_sum([(3.0, 0.6, 1), (4.0, 1.0, 1), (100.0, 0.5, 0)])
    assert (P, Q, S) == pytest.approx((7.0, 4.0, math.sqrt(65)))


def test_capacitor_brings_the_power_factor():
    q = 57.5 * math.tan(math.acos(.83)) - p.capacitor_kvar(57.5, .83, .95)
    assert 57.5 / math.hypot(57.5, q) == pytest.approx(.95)


def test_drop_approximation():
    assert p.drop(100, 60, .627, .08, .83) == pytest.approx(5.87, abs=.01)
    assert p.drop(100, 60, .627, .08, .83) == pytest.approx(p.drop_exact(100, 60, .627, .08, .83), rel=.01)
    # the approximation is worse at the start, and too low
    a, b = p.drop(780, 60, .627, .08, .3), p.drop_exact(780, 60, .627, .08, .3)
    assert a < b < 1.15 * a


def test_run_up_against_constant_torque():
    # J w / T with a constant surplus torque; the time step is the only error
    t = p.run_up(1.0, lambda w: 0.0, 2.0, 350.0, 157.08, lambda w: 1.0)
    assert t == pytest.approx(.95 * 2.0 * 157.08 / 350.0, rel=.005)
    assert p.run_up(1.0, lambda w: 1.1, 2.0, 350.0, 157.08, lambda w: 1.0) is None


def test_dip_and_its_inverse():
    assert p.dip(180, p.set_for_dip(180, .17, .25), .17) == pytest.approx(.25)
    assert p.dip(180, 1e9, .17) < 1e-6
    # the reactive formula is on the safe side of the complete one
    assert p.dip_exact(180, 150, .17, .3) < p.dip(180, 150, .17) < 1.1 * p.dip_exact(180, 150, .17, .3)


def test_cooling_model_brackets_the_maker_table():
    for h, v in p.ABB_H:
        assert 100 * p.motor_factor(h, .4) - .9 <= v <= 100 * p.motor_factor(h, .2) + 1e-9


def test_cooling_model_at_80_c_by_hand():
    # half the rise, and air thinned from 40 to 80 C
    assert p.motor_factor(1000, .3, t=80.0) == pytest.approx(math.sqrt(((313.15 / 353.15)**.8 * .5 - .3) / .7))


def test_air_and_noise():
    assert p.air_pressure(1790) == pytest.approx(81590, abs=5)
    q = p.air_flow(10, 10, 101325, 20)
    assert q == pytest.approx(10000 / (1.204 * 1005 * 10), rel=.001)
    assert p.add_levels([78, 78]) == pytest.approx(81.01, abs=.01)
    assert p.level_outdoor(86, 20) - p.level_outdoor(86, 40) == pytest.approx(6.02, abs=.01)
    assert 80 - 20 * math.log10(3) == pytest.approx(70, abs=.6)      # ABB guide: 80 dB at 1 m, 70 dB at 3 m


def test_factors_of_the_makers():
    assert p.alternator_factor(2000, 40) == pytest.approx(.94)
    assert p.engine_factor(1000, 25) == pytest.approx(.85)
    assert p.table(p.ABB_H, 1790) == pytest.approx(93.68)


def test_kabul_cycle_was_made_with_the_site_pressures():
    with open(os.path.join(os.path.dirname(c29.__file__), "expected", "kabul_cycle.json"), encoding="utf-8") as fh:
        r = json.load(fh)
    assert r["herat"]["low"] == pytest.approx(p.air_pressure(980), abs=1)
    assert r["kabul, same gauge"]["low"] == pytest.approx(p.air_pressure(1790), abs=1)
    g = [r[k]["high"] - r[k]["low"] for k in ("herat", "kabul, same gauge")]
    assert g[0] == pytest.approx(g[1])
    # feed / product = y_P / (y_F psi), the relation used in the lesson
    for v in r.values():
        assert v["air"] == pytest.approx(.93 / (.209476 * v["recovery"]), rel=.005)


def test_rotor_model_returns_the_plate():
    r, im = p.rotor_fit(100, 780, .83, 17 / 1500)
    assert p.running_current(17 / 1500, 780, r, im) == pytest.approx(100, rel=1e-6)
    # not used in the fit: the current at rest comes back within a tenth
    assert p.running_current(1.0, 780, r, im) == pytest.approx(780, rel=.1)
    assert p.running_current(.05, 780, r, im) > 260 > p.running_current(.03, 780, r, im)


def test_absorption_of_a_covered_wall():
    # the covered surface loses its old coefficient
    assert p.room_absorption([(94, .03), (100, .6)]) == pytest.approx(62.82)


def test_air_for_a_waste_leak_gives_the_limit():
    v = p.air_for_waste(310.0, .128, .2095, .195)
    assert (.2095 * v + .128 * 310) / (v + 310) == pytest.approx(.195)


def test_dip_against_the_curve_of_the_maker():
    # points read from the printed curve of the 150 kVA set: one reactance, 0.20, fits all of them
    for kva, d in ((100, .118), (150, .167), (250, .25), (400, .35)):
        assert p.dip(kva, 150, .20) == pytest.approx(d, abs=.006)


def test_adiabatic_share_by_small_steps():
    # n -> n - dn; the gas that stays expands without heat: dP/P = gamma dn/n
    n, pr, steps = 1.0, 6.0, 0
    while pr > 4.5:
        n -= 1e-5
        pr *= 1 - 1.4 * 1e-5 / n
        steps += 1
    assert steps * 1e-5 == pytest.approx(.25 * p.adiabatic_share(6.0, 4.5), rel=1e-3)
    assert p.adiabatic_share(6.0, 5.999) == pytest.approx(1 / 1.4, rel=1e-3)


def test_project_values_follow_the_design():
    d = lambda k: c29.read("design", k)                           # noqa: E731
    # own relations of the chapter against the published values
    assert p.set_for_dip(180.1, d("generator_reactance"), .25) == pytest.approx(d("generator_limit_start"), abs=.6)
    assert p.dip(180.1, d("generator_size"), d("generator_reactance")) == pytest.approx(d("generator_dip"), abs=.001)
    high, low = d("oxygen_tank_start"), d("oxygen_tank_pressure_needed")
    warm = 60 * d("oxygen_tank_gas") / d("demand_design_peak")
    assert warm * p.adiabatic_share(high, low) == pytest.approx(d("oxygen_tank_time_adiabatic"), rel=.01)
    assert warm > d("oxygen_tank_time_cooling") > d("plant_restart_time") > d("oxygen_tank_time_adiabatic")
