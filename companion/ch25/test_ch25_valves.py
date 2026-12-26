"""Hand calculations and second routes for chapter 25."""
import math
import random

import numpy as np

from ch06 import gasflow as gas
from ch25 import valves as v


def test_valve_is_the_relation_of_chapter_6():
    for P1, P2 in ((6, 5.8), (4, 1.013), (1.4, 1.013), (6, 0.2)):
        a = gas.valve_mass_flow(10, P1 * 1e5, P2 * 1e5, 0.7, v.T) / v.M
        assert math.isclose(v.flow(10, P1, P2), a, rel_tol=1e-10)


def test_capacity_is_the_slope_of_held():
    for P in (1.0, 2.5, 6.0):
        slope = (v.held(P + 1e-4) - v.held(P - 1e-4)) / 2e-4
        assert math.isclose(slope, v.capacity(P), rel_tol=1e-6)


def test_blowdown_by_marching_in_time():
    """Second route: moles leave step by step and the pressure is found from what is left."""
    Kv, P, t, dt = 20.0, 4.0, 0.0, 0.002
    n = v.held(P)
    while P > 1.2:
        n -= v.flow(Kv, P, v.P_L) * dt
        for _ in range(3):
            P -= (v.held(P) - n) / v.capacity(P)
        t += dt
    assert math.isclose(t, v.time_down(Kv, 4.0, 1.2), rel_tol=3e-3)


def test_closed_form_when_the_valve_stays_choked():
    assert math.isclose(v.time_choked(10, 6.0, 4.0), v.time_down(10, 6.0, 4.0), rel_tol=1e-5)
    assert v.time_choked(8, 4.0, 1.2) < v.time_down(8, 4.0, 1.2)


def test_hand_time_of_the_opening():
    a = 8.093 * math.log(4 / 1.2) + 490.5 * 0.7430 * (0.0 + (
        math.log(2.972 / 3.972) + 1 / 3.972) - (math.log(0.8916 / 1.8916) + 1 / 1.8916))
    assert math.isclose(a / 1.4628, v.time_choked(8, 4.0, 1.2), rel_tol=2e-3)


def test_hand_blowdown_against_the_simulator():
    """Isothermal equilibrium bed against companion/psa (heat, rate of uptake, pressure drop)."""
    path = v.HERE.replace("ch25", "psa") + "/expected/base_pressures.txt"
    rows = [[float(x) for x in s.split()] for s in open(path, encoding="utf-8").read().splitlines()[1:]]
    Kv = v.kv_of_size(v.CY.C_waste)
    for t, _, P, *_ in rows[1:8]:
        assert 1.0 < v.time_down(Kv, rows[0][2], P) / t < 1.40
        assert v.time_down(Kv, rows[0][2], P, zeolite=False) / t < 0.35


def test_series_adds_pressure_losses_of_water():
    parts, n = (60.4, 74.9, 80.0), 25.0                    # m3/h of water
    loss = sum((n / k) ** 2 for k in parts)                 # bar, definition of Kv
    assert math.isclose(n / math.sqrt(loss), v.in_series(*parts), rel_tol=1e-12)


def test_chain_close_to_total_kv_near_the_end():
    parts = (60.4, 74.9, 80.0)
    r = v.chain(parts, 1.1, v.P_L) / v.flow(v.in_series(*parts), 1.1, v.P_L)
    assert 0.98 < r < 1.03
    assert math.isclose(v.chain((40.0,), 4, 1), v.flow(40.0, 4, 1), rel_tol=1e-6)


def test_best_diameter_by_search():
    args = (4.6, 40, 2.99, 9353.0, 0.65, 0.02)
    D = np.linspace(0.02, 0.08, 6001)
    cost = [sum(v.line_cost(d, 1.0, 0, *args)) for d in D]
    assert abs(D[int(np.argmin(cost))] - v.best_diameter(*args)) < 2e-5


def test_feed_opening():
    limit = v.lift_flow(2.0, 0.7)
    assert v.ramp_needed(5.0, 2.0, 0.7) < 0.1 < v.ramp_needed(7.73, 2.0, 0.7)
    assert v.flow(5.43, 6, 2.0) <= limit * 1.001
    a = v.filling(7.7, 2.0, 0.0, 10)
    assert math.isclose(v.held(a[-1, 1]) - v.held(2.0), a[:-1, 2].sum() * 0.005, rel_tol=2e-3)


def test_first_failure_by_random_lives():
    random.seed(4)
    N10, beta, strokes = 3e6, 2.0, [1] * 8 + [2, 2]
    N = v.replace_at(N10, beta, strokes, 0.05)
    eta = N10 / (-math.log(0.9)) ** (1 / beta)
    first = [min(random.weibullvariate(eta, beta) / a for a in strokes) for _ in range(40000)]
    assert abs(sum(x < N for x in first) / 40000 - 0.05) < 0.005


def test_lift_velocity_from_the_printed_terms():
    for P in (2.0, 4.0, 5.0):
        a, b, w = v.ergun_terms(P)
        u = (math.sqrt(a * a + 4 * b * w) - a) / (2 * b)
        assert math.isclose(u, gas.lift_velocity(P * 1e5, v.T), rel_tol=2e-3)


def test_rise_with_the_receiver_by_marching():
    """Second route: moles enter step by step, the pressure is found from what bed and receiver hold."""
    P, t, per = 6.0, 0.0, 6.0 * 1e5 / (v.R * v.T)
    while P < 11.0:
        P += 4.278 * 0.05 / (v.capacity(P) + per)
        t += 0.05
    assert math.isclose(t, v.rise_time(4.278, 6.0, 11.0, 6.0), rel_tol=2e-3)


def test_delay_choked_is_the_lower_bound():
    choked, full = v.pilot_delay(8.84e-5, 5.613, 0.1, 7.0)
    assert math.isclose(choked, 8.84e-5 * 4.6e5 / (8.314 * 298.15 * 0.018285 * 7), rel_tol=1e-3)
    assert choked < full < 1.15 * choked


def test_relief_area():
    a = v.relief_area(4.278, 8.713, 313.15, 0.7)
    G = 0.6847 * 8.713e5 * math.sqrt(0.028964 / (8.314 * 313.15))
    assert math.isclose(a, 4.278 * 0.028964 / (0.7 * G), rel_tol=2e-3)


def test_relief_against_a_valve_by_hand():
    a = 31.62 * 2 / 3 / 3600 * math.sqrt(1e5 * 0.7) / (0.7 * 0.6847 * 1e5)      # gas and T cancel
    assert math.isclose(v.relief_of_valve(1.0, 1.0, 1.0, 0.7), a, rel_tol=2e-3)


def test_product_valve_passes_the_whole_product():
    """The flow found from the pressure of the tank adds up to the product, and starts long after the feed."""
    from ch25 import product25
    t, dt, n, P, mean = product25.valve_history()
    assert math.isclose((n * dt)[n > 0.02 * mean].sum(), mean * 43, rel_tol=0.01)
    k = product25.numbers()
    assert 17 < k["start"] < 23 and 1.0 < k["ratio"] < 1.5


def test_product_line_of_the_design():
    """By hand: 1.22 x 18.65 mol / 18.9 s through 21 mm at 5.6 bar; below the limit, above the least bore."""
    from bookdata import read
    from ch25 import product25
    k, D = product25.numbers(), read("design", "line_product_bore")
    speed = product25.velocity(k["peak"], D, k["P"])
    assert math.isclose(speed, 1.22 * 18.65 / 18.9 * 2479 / 5.6e5 / (math.pi / 4 * 0.021**2), rel_tol=0.01)
    assert math.isclose(speed, read("design", "line_product_peak_velocity"), rel_tol=0.01)
    assert D > read("design", "line_product_bore_needed") and speed < product25.LIMIT


def test_ten_valves_and_twelve_openings():
    from bookdata import read
    strokes = [1] * 8 + [2, 2]
    assert len(strokes) == read("design", "valve_count_train")
    assert math.isclose(sum(strokes) * 8760 * 3600 / 86, read("design", "valve_openings_train"), rel_tol=1e-6)


def test_first_failure_after_one_year():
    """The inverse of replace_at: exponent 16 x (N/N10)^2 on 0.9 gives the accepted probability back."""
    N = v.replace_at(3e6, 2.0, [1] * 8 + [2, 2], 0.05)
    assert math.isclose(1 - 0.9 ** (16 * (N / 3e6) ** 2), 0.05, rel_tol=1e-9)
