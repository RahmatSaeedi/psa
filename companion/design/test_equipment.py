"""Tests of equipment.py; expected values by hand or by a second route."""
import math

import pytest

from bookdata import constant, problems
from design import equipment as eq
from design import hospital, outdoor, process, publish

R = 8.314462618


def rec(key, _memo={}):
    if not _memo:
        _memo.update(eq.records())
    return _memo[key]["value"]


def test_suction_volume_by_hand():
    # 345.2 Nm3/h x 101.325/88.811 dry (1.28 kPa water) x 315.15/273.15
    # = 454.4; filter 90.093/88.593; / 0.97 / 0.95
    v = 345.24 * 101.325 / (90.093 - 1.28) * 315.15 / 273.15
    v *= 90.093 / 88.593 / 0.97 / 0.95
    assert eq.suction("herat") == pytest.approx(v, rel=1e-3)
    assert eq.suction("herat") <= eq.PLATE < 1.05 * eq.suction("herat")


def test_discharge_pressure_is_the_sum_of_the_line():
    # 6.0 + 0.15 + 0.05 + 0.25 + 0.05 + 0.35 + 0.20 + 0.05 = 7.10 bar
    assert eq.set_pressure() == pytest.approx(7.10e5)
    gauge = (eq.set_pressure() - 90093) / 1e5
    assert gauge < eq.RATED_GAUGE


def test_power_against_the_work_per_mole():
    # second route: n Cp T1 (r^k - 1) with n = P V/(R T)
    p1, p2, v, t = 88593.0, 7.1e5, 476.0, 315.15
    n = p1 * v / 3600 / (R * t)
    work = n * 3.5 * R * t * ((p2 / p1)**(2 / 7) - 1) / 1000
    assert eq.ideal_power(v, p1, p2) == pytest.approx(work, rel=1e-6)


def test_package_efficiency_by_hand():
    # 482.5 m3/h = 0.13403 m3/s at 1 bar; r = 9.618, r^(2/7) - 1 = 0.9094
    hand = 0.13403 * 100 * 3.5 * 0.9094 / 58.0
    assert eq.package_efficiency() == pytest.approx(hand, rel=2e-3)
    assert 0.69 < eq.package_efficiency() < 0.82   # law, best sheet read


def test_motor_carries_the_rated_point_in_both_cities():
    assert rec("compressor_shaft_power") < rec("compressor_motor_limit_herat")
    assert rec("kabul_compressor_shaft_power") < rec("kabul_motor_limit")


def test_water_is_conserved():
    for case in ("hot", "wet"):
        w = eq.water_split(case)
        p1, _, p_w = eq.site("herat", case)
        total = process.water(p_w / 1000, p1 / 1000)
        assert w["cooler"] + w["dryer"] == pytest.approx(total["condensate"])
        assert w["cooler"] >= 0 and w["dryer"] > 0


def test_dryer_factor_by_hand():
    # inlet 52 C: .55 - .4 x .10 = .510; room 42 C: .79 - .4 x .11 = .746
    # 7.1 - .3 = 6.8 bar = 5.8 gauge: .86 + .8 x .07 = .916
    d = eq.dryer("herat")
    assert d["factor"] == pytest.approx(0.510 * 0.746 * 0.916, rel=1e-3)
    assert d["plate"] <= eq.DRYER_PLATE
    assert eq.dryer("kabul")["plate"] < eq.DRYER_PLATE


def test_feed_profile_keeps_the_mean_and_receiver_is_large_enough():
    t, flows = eq.feed_profile()
    assert t[-1] == pytest.approx(process.PLAN.t_cycle / 2)
    assert sum(flows) / len(flows) == pytest.approx(4.278, rel=1e-3)
    r = eq.receiver()
    assert r["need"] <= eq.RECEIVER and r["swing"] <= eq.SWING
    assert r["cycle"] > 80         # two times the 40 s of the oil vessel


def test_kv_by_hand():
    # C A 1e5: 3.4e-5 x 0.28274 x 1e5 = 0.9613 mol/(s bar). Kv 1 passes,
    # choked, 0.1828 mol/(s bar) (Ch 25: 0.01828 for Kv 0.1)
    assert eq.kv_of(3.4e-5) == pytest.approx(0.9613 / 0.1828, rel=2e-3)


def test_waste_path_and_time_against_chapter_25():
    from ch25 import valves
    assert eq.in_series(3, 4) == pytest.approx(12 / 5)
    assert eq.held(4.0) == pytest.approx(valves.held(4.0), rel=1e-3)
    assert eq.blowdown_time(18.6, 4.0, 1.2) == pytest.approx(
        valves.time_down(18.6, 4.0, 1.2), rel=5e-3)
    assert eq.waste_path() > eq.kv_of(process.BASE.C_waste)


def test_two_feed_valves_add_up():
    # parallel valves add their Kv: 7.73 - 5.26 = 2.47
    assert rec("valve_feed_kv_second") == pytest.approx(
        rec("valve_feed_kv_full") - rec("valve_feed_kv_start"), abs=0.011)


def test_product_line_at_the_peak_by_hand():
    # 18.65 mol pass in 18.9 s: 0.989 mol/s; x 1.216 = 1.203 mol/s
    k = eq.product_peak()
    assert k["n"] == pytest.approx(18.65 / 18.86 * 1.2163, rel=2e-3)
    # 1.203 x 2479 / 5.595e5 = 5.33e-3 m3/s; / 3.4636e-4 m2 = 15.4 m/s
    p = eq.pipe("product_peak")
    assert p["v"] == pytest.approx(1.203 * 2479 / 5.595e5 / 3.4636e-4,
                                   rel=2e-3)
    # Haaland, k 0.045 mm, Re 1.15e5: f 0.0251; 0.0251 (190.5 + 120) + 1.5
    # = 9.30; x 6.54 x 15.4^2/2 = 7210 Pa
    rho = 5.595e5 * 0.028964 / 2479
    assert p["drop"] == pytest.approx(
        9.30 * rho * p["v"]**2 / 2 / 1e5, rel=0.01)
    # sqrt(4 x 5.33e-3/(pi x 30)) = 15.0 mm; the old 15.7 mm had 27.5 m/s
    assert eq.product_bore_needed() == pytest.approx(0.01504, abs=5e-5)
    assert p["v"] * (21 / 15.7)**2 == pytest.approx(27.5, abs=0.1)
    # even with the larger product of the simulator, 1.71 mol/s
    assert p["v"] * 1.71 / 1.203 < eq.V_OXYGEN


def test_dryer_needs_outdoor_air_for_both_coolers():
    # 54 C: .55 - .8 x .10 = .470; 44 C: .79 - .8 x .11 = .702
    room = eq.dryer("herat", 44.0)
    assert room["factor"] == pytest.approx(0.470 * 0.702 * 0.916, rel=1e-3)
    assert room["plate"] == pytest.approx(1280, abs=2)
    assert room["plate"] > eq.DRYER_PLATE
    # all air of the compressor: 510/501.4 x 1/0.95 x 1110 = 1189
    full = eq.dryer("herat")["full"]
    assert full == pytest.approx(
        eq.PLATE / eq.suction("herat", tolerance=0.0) * 1110.4, rel=1e-3)
    assert full < eq.DRYER_PLATE


def test_operations_by_hand():
    # 31 536 000 s / 86 s = 366 698
    ops = eq.operations()
    assert ops["once"] == pytest.approx(366698, abs=1)
    # 4 feed + 2 waste + 2 product open once, purge and equalising twice
    assert ops["all"] == pytest.approx((4 + 2 + 2 + 2 * 2) * ops["once"])
    assert rec("valve_count_train") == 4 + 2 + 2 + 2
    # 10 x 88.36 + 2 x 165.4 = 1214.4 cm3; x 7e5/(8.3145 x 293.15) =
    # 0.3488 mol a cycle; x 3600/86/44.615 = 0.327 Nm3/h
    assert ops["air"] == pytest.approx(0.327, abs=1e-3)
    assert eq.CYCLES_SERVICE / ops["once"] == pytest.approx(4.09, abs=0.01)


def test_delivery_tank_serves_the_short_event():
    # 7 m3 x 1.599 bar / 1.01325 x 273.15/315.15 = 9.575 Nm3
    s = eq.tank()
    assert s["gas"] == pytest.approx(7 * (7 - s["need"]) / 1.01325
                                     * 273.15 / 315.15, rel=1e-6)
    assert s["event"] > s["need"] == pytest.approx(hospital.tank())
    assert s["starts"] <= constant("ch26_starts_allowed")


def test_delivery_tank_covers_the_restart_by_hand():
    # 33.537 Nm3/h x 0.25 h = 8.384 Nm3; 1 m3 gives 1.599/1.01325 x
    # 273.15/315.15 = 1.3678 Nm3, so 6.13 m3; 9.575/33.537 h = 17.13 min
    new = eq.restart(eq.TANK, eq.TANKS)
    assert new["need"] == pytest.approx(8.384, abs=0.001)
    assert new["volume"] == pytest.approx(6.13, abs=0.005)
    assert new["gas"] == pytest.approx(9.575, abs=0.003)
    assert new["peak"] == pytest.approx(17.13, abs=0.01)
    # refill: 24.98 x 0.25/(35 - 24.98) h = 37.4 min
    assert new["refill"] == pytest.approx(37.4, abs=0.1)
    assert new["adiabatic"] < new["cooling"] < new["peak"]


def test_tank_is_the_smallest_that_covers_cooling_gas():
    # two vessels of 3.25 m3 are enough only if the gas stays warm
    small = eq.restart(6.5, 2)
    assert small["peak"] > 15 > small["cooling"]
    assert eq.restart(eq.TANK, eq.TANKS)["cooling"] > 15


def test_cooling_against_a_mean_temperature():
    # second route: at the end dT = -n R T/(h A) (1 - exp(-t/tau)), with
    # tau = n_gas Cv/(h A); n = 0.4157 mol/s, h A = 5 x 26.55 = 132.8 W/K
    wall = eq.H_WALL * eq.tank_wall(7.0, 2)[1]
    assert wall == pytest.approx(132.8, abs=0.3)
    inside = 6.2e5 * 7 / (R * 311)                    # mol, middle of it
    fall = 0.4157 * R * 311 / wall * (
        1 - math.exp(-942 * wall / (inside * 2.5 * R)))
    usable = 7 * (7 - 5.401 * 315.15 / (315.15 - fall)) * 1e5 / (R * 315.15)
    minutes = usable / 0.4157 / 60
    assert eq.restart(7.0, 2)["cooling"] == pytest.approx(minutes, rel=0.01)


def test_tank_shell_by_hand():
    # heads 2 x pi 1.2^3/24 = 0.4524 m3; (3.5 - 0.4524)/1.1310 = 2.695 m
    # surface 2 x (3.770 x 2.695 + 2 x 1.084 x 1.44) = 26.56 m2
    length, area = eq.tank_wall(7.0, 2)
    assert length == pytest.approx(2.695, abs=0.001)
    assert area == pytest.approx(26.56, abs=0.02)


def test_calls_of_the_reserve():
    # 0.05 x 8760/4.38 = 100 cuts; the quietest hour, 21.1 Nm3/h, needs
    # 5.3 Nm3 in 15 min: more than 4.1, less than 9.57
    plant = rec("reserve_calls")
    assert plant == pytest.approx(2.9, abs=0.05)
    assert rec("first_reserve_calls") == pytest.approx(plant + 100, abs=0.1)
    assert plant < eq.reserve_calls(6.0) < plant + 100


def test_air_to_the_beds_on_the_hot_day():
    assert eq.bed_air_hot() == pytest.approx(42 + 10 - 8.75)
    assert rec("bed_air_temperature_hot") == 43.25


def test_delivery_booster_by_hand():
    # n 0.4338 mol/s, 3.5 R T = 9171 J/mol, r = 8/4.82 = 1.660
    hand = 0.4338 * 9171 * (1.660**(2 / 7) - 1) / 0.6 / 1000
    b = eq.delivery()
    assert b["power"] == pytest.approx(hand, rel=3e-3)
    assert b["power"] < eq.MOTOR_DELIVERY
    assert b["hot"] < constant("ch26_ringed_limit")


def test_filling_booster():
    f = eq.filling()
    # r = 150/7 = 21.43; fourth root 2.152
    assert f["ratio"] == pytest.approx(21.43**0.25, rel=2e-3)
    assert f["stages"] <= eq.STAGES_FILLING
    assert f["hot"] < constant("ch26_ringed_limit")
    assert f["power"] < eq.MOTOR_FILLING


def test_loads_and_start():
    p, q, s = eq.total()
    assert s == pytest.approx(math.hypot(p, q))
    assert p == pytest.approx(sum(row[1] for row in eq.loads()))
    # sqrt(3) x 400 V x 780 A = 540 kVA; a third for star-delta
    assert eq.start()["kva_star"] == pytest.approx(180.1, abs=0.2)


def test_generator_covers_every_limit():
    for city, trains in (("herat", 1), ("herat", 2), ("kabul", 1),
                         ("kabul", 2)):
        g = eq.generator(city, trains)
        assert g["size"] >= max(g[k] for k in ("alternator", "engine",
                                               "start"))
        assert g["dip"] <= eq.DIP


def test_generator_by_hand():
    # start: 0.20 x 180.1 x 0.75/0.25 = 108; engine 60.94/0.8/0.836 = 91.1
    g = eq.generator("herat")
    assert g["start"] == pytest.approx(108.1, abs=0.1)
    assert g["engine"] == pytest.approx(91.1, abs=0.1)
    assert g["size"] == eq.generator("kabul")["size"] == 125
    # dip 0.20/(0.20 + 125/180.1) = 0.2237; with 100 kVA 0.2648 > 0.25
    assert g["dip"] == pytest.approx(0.2237, abs=2e-4)
    assert rec("first_generator_dip") == 0.265 > eq.DIP
    # both trains: 2 x 91.1 = 182 -> 200; Kabul 2 x 101.3 = 203 -> 250
    assert eq.generator("herat", 2)["size"] == 200
    assert eq.generator("kabul", 2)["size"] == 250


def test_generator_steps_by_hand():
    # Herat 0.8 x 125 x 0.836 = 83.6 kW: running 60.94/83.6 = 0.729;
    # start 180.1 x 0.3 x 0.7763^2/83.6 = 0.389;
    # load (1 - 0.2654) x 53.85/83.6 = 0.473
    s = eq.load_step("herat", 125)
    assert s["running"] == pytest.approx(0.729, abs=1e-3)
    assert s["start"] == pytest.approx(0.389, abs=1e-3)
    assert s["load"] == pytest.approx(0.473, abs=1e-3)
    # the larger compressor of Kabul still fits
    assert rec("kabul_generator_limit_engine_larger") < 125


def test_cable_by_hand():
    # r70 = 0.524 x 1.1965 = 0.627; 1.732 x 100 x 0.06 x (0.5204 + 0.0446)
    assert eq.cable()["run"] == pytest.approx(5.87 / 400, rel=2e-3)


def test_room_air_carries_the_heat():
    v, p = eq.ventilation(), outdoor.conditions("herat")[
        "pressure_standard"] * 1000
    rho = p * 0.0289644 / (R * 315.15)
    heat = rho * 1005 * (v["duct"] * 20 + v["room"] * 6) / 1000
    assert heat == pytest.approx(v["heat"], rel=1e-6)


def test_gas_hazard_gives_the_limits_back():
    h, w = eq.gas_hazard(), process.balance()["waste"]
    y = (0.2098 * h["waste"] + w[1]) / (h["waste"] + w.sum())
    assert y == pytest.approx(0.195, abs=5e-4)
    y = (0.2098 * h["product"] + 32.55) / (h["product"] + 35)
    assert y == pytest.approx(0.235, abs=5e-4)


def test_energy_is_plausible_and_part_load_costs_more():
    full, half = eq.energy(1.0), eq.energy(0.5)
    assert 0.621 < full["specific"] < 2.2       # sources in rules.yml
    assert half["specific"] > full["specific"]
    assert half["power"] < full["power"]


def test_energy_counts_the_idling_of_the_larger_compressor():
    # needed at 16.2 C: 345.2 x 101.325/88.593 x 289.36/273.15 / 0.97
    # = 431.2 m3/h; the plate is 510, so it is loaded 84.5 % of the time
    e = eq.energy(1.0)
    assert e["loaded"] == pytest.approx(431.2 / 510, rel=1e-3)
    idle = 79.9 / 301
    p2 = eq.set_pressure() - 0.27e5      # filters half way: 0.54/2 bar
    plate = eq.package_power(510, "herat", p2)
    hand = plate * (idle + (1 - idle) * 0.8455)
    assert e["screw"] == pytest.approx(hand, rel=1e-3)
    # more than a machine that just fits, less than one always loaded
    assert plate * 0.8455 < e["screw"] < plate


def test_kabul_by_hand():
    k = eq.kabul()
    # pressure behind the filter less water, over temperature
    y_h, y_k = 1.28 / 90.093, 1.08 / 81.590
    air = (80.090 * (1 - y_k) / 308.15) / (88.593 * (1 - y_h) / 315.15)
    assert k["air"] == pytest.approx(air, rel=1e-4)
    assert k["product"] == pytest.approx(
        35 * 510 / eq.suction("herat") * air * k["psi"], rel=1e-3)
    assert k["product"] < process.reserve()["peak"] < k["product_mean"]


def test_records_are_complete_and_new():
    ours = eq.records()
    assert not [k for k, r in ours.items() if problems(r)]
    publish.merge({"process": process.records(), "equipment": ours,
                   "hospital": hospital.records()})
    assert {eq.chapter(k) for k in ours} == {23, 24, 25, 26, 29}
