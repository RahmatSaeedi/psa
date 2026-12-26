"""Second routes: step by step in time, by enumeration, by simulation of many years."""
import itertools
import math
import random

from bookdata import read
from ch40 import risk40 as r


def test_room_by_small_time_steps():
    for air, leak, y in ((60, 20, .93), (720, 233.7, .1478), (0, 20, .93)):
        x, dt = r.Y0, 1e-5
        for _ in range(50000):
            x += dt * (air * r.Y0 + leak * y - (air + leak) * x) / 120
        assert math.isclose(x, r.after(.5, air, leak, y, 120), abs_tol=1e-5)


def test_time_to_limit_is_the_inverse():
    t = r.time_to(r.HI, 60, 20, .93, 120)
    assert math.isclose(r.after(t, 60, 20, .93, 120), r.HI)
    assert r.time_to(r.HI, 720, 20, .93, 120) == math.inf


def test_needed_air_gives_the_limit():
    assert math.isclose(r.steady(r.air_needed(20, .93, r.HI), 20, .93), r.HI)
    assert math.isclose(r.steady(r.air_needed(233.7, .1478, r.LO), 233.7, .1478), r.LO)


def test_release_without_air_in_many_small_portions():
    x, n = r.Y0, 100000
    for _ in range(n):
        x += (r.released(r.HI) * 120 / n) * (r.YP - x) / 120
    assert math.isclose(x, r.HI, abs_tol=1e-6)


def test_waste_closes_the_balances():
    f, w, y = r.waste(20, .93, .35)
    assert math.isclose(f, 20 + w) and math.isclose(f * r.Y0, 20 * .93 + w * y)


def test_vessel_gas_by_counting_moles():
    n = (7e5 - r.P0) * 2 / (r.R * 293.15)
    assert math.isclose(r.gas_out(2, 7e5), n * r.R * 293.15 / r.P0)


def test_water_gives_back_the_work_of_a_spring():
    n, pg = 10000, 7e5 - r.P0
    work = sum((i + .5) / n * pg * (2 * pg / n / 2.18e9) for i in range(n))
    assert math.isclose(work, r.water_work(7e5, 2), rel_tol=1e-6)


def test_warned_and_unwarned_add_to_all_enrichments():
    fan, mon = .0248, .00625
    warned = r.top_event(.1, fan, 1 - mon, 0)
    assert math.isclose(warned + r.top_event(.1, fan, mon, 0), .1 * fan)


def test_expansion_by_adding_p_dv():
    p1, v1 = 7e5, 2.0
    v2, n = v1 * (p1 / r.P0) ** (1 / 1.4), 200000
    dv = (v2 - v1) / n
    work = sum(p1 * (v1 / (v1 + (i + .5) * dv)) ** 1.4 for i in range(n)) * dv
    assert math.isclose(work, r.expansion(p1, v1), rel_tol=1e-6)
    assert math.isclose(r.P0 * (v2 - v1), r.on_air(p1, v1), rel_tol=1e-9)


def test_closed_bed_keeps_its_nitrogen():
    p = r.closed_bed(298.15, r.P0, 278.15)
    assert math.isclose(r.held(p, 298.15), r.held(r.P0, 278.15), rel_tol=1e-9)
    empty = r.closed_bed(298.15, r.P0, 278.15, void=1e3)      # almost only gas: Gay-Lussac
    assert math.isclose(empty / r.P0, 298.15 / 278.15, rel_tol=1e-3)


def test_tree_by_enumeration():
    p = {"fan": .02, "mon": .025, "breaker": .0048}
    total = 0
    for state in itertools.product((0, 1), repeat=3):
        weight = math.prod(q if s else 1 - q for s, q in zip(state, p.values()))
        fan, mon, breaker = state
        total += weight if breaker or (fan and mon) else 0
    assert math.isclose(.1 * total, r.top_event(.1, .02, .025, .0048))


def test_pfd_by_random_failures():
    rng, n, hit = random.Random(3), 400000, 0
    for _ in range(n):
        hit += rng.expovariate(.5) < rng.random()              # failed before the demand
    assert math.isclose(hit / n, r.pfd(.5, 1), abs_tol=.003)


def test_two_devices_fail_together_more_than_the_product_says():
    n = 100000
    mean = sum((.05 * (i + .5) / n) ** 2 for i in range(n)) / n
    assert math.isclose(mean, r.pair(.05, 1, 0)[0], rel_tol=1e-6) and mean > .025 ** 2


def test_frequency_by_simulated_years():
    """Rates multiplied by 10 to 40 so that the rare event is seen; the formula must follow."""
    rng, years = random.Random(11), 400000
    leak, fan, rate, trip, down = 1.0, .1, .4, 2.0, 7 / 365     # breaker open for a fixed time
    top = 0
    for _ in range(years):
        fail = rng.expovariate(rate)                          # monitor as new each year
        trips, t = [], rng.expovariate(trip)
        while t < 1:
            trips.append(t)
            t += rng.expovariate(trip)
        t = rng.expovariate(leak)
        while t < 1:
            off = any(a < t < a + down for a in trips)
            top += off or (rng.random() < fan and t > fail)
            t += rng.expovariate(leak)
    want = r.top_event(leak, fan, r.pfd(rate, 1), -math.expm1(-trip * down))
    assert math.isclose(top / years, want, rel_tol=.03)


def test_noise_rule():
    allowed = lambda L: 8 * 2 ** (-(L - 85) / 3)                                # noqa: E731
    assert math.isclose(allowed(85), 8) and math.isclose(allowed(88), 4) and math.isclose(allowed(100), .25)


def test_project_tanks_against_the_design():
    """Second route to the published gas and time: gas law between start and needed pressure."""
    d = lambda name: read("design", name)                                       # noqa: E731
    T = 273.15 + d("site_herat_temperature_hot")
    gas = d("oxygen_tank_volume") * (d("oxygen_tank_start") - d("oxygen_tank_pressure_needed")) * 1e5
    gas *= 273.15 / T / r.P0
    assert math.isclose(gas, d("oxygen_tank_gas"), rel_tol=.005)
    assert math.isclose(60 * gas / d("demand_design_peak"), d("oxygen_tank_time_peak"), rel_tol=.005)
    assert math.isclose(d("oxygen_tank_volume"), d("oxygen_tank_count") * d("oxygen_tank_volume_each"))
    assert d("oxygen_tank_time_cooling") > d("plant_restart_time") > d("oxygen_tank_time_peak") / 2
    assert d("oxygen_tank_time_adiabatic") < d("plant_restart_time")       # the text says so


def test_project_air_for_a_product_leak():
    air = r.air_needed(read("design", "train_capacity"), read("design", "product_purity"), r.HI)
    assert math.isclose(air, read("design", "room_air_for_product_leak"), rel_tol=.005)
