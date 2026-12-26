"""Hand calculations and second routes for chapter 27."""
import math
import random

from ch27 import oxygen_instruments as o


def test_signal_by_hand():
    assert math.isclose(o.from_current(12, 0, 10), 5) and math.isclose(o.to_current(100, 0, 100), 20)


def test_pt100_table():
    # the maker's table prints 119.40 at 50 C, 138.51 at 100 C, 175.86 at 200 C
    for t, r in ((50, 119.40), (100, 138.51), (200, 175.86)):
        assert abs(o.pt100(t) - r) < 0.006 and abs(o.pt100_inverse(o.pt100(t)) - t) < 1e-9


def test_orifice_closes_bernoulli_and_continuity():
    rho, d, D, dp = 6.5, .0125, .025, 1e4
    q = o.orifice_mass(dp, rho, d, D, c=1)
    v2, v1 = q / rho / (math.pi / 4 * d * d), q / rho / (math.pi / 4 * D * D)
    assert math.isclose(0.5 * rho * (v2**2 - v1**2), dp)


def test_density_factor_against_the_orifice_equation():
    """Second route: true flow of the real gas, and the flow the scale shows for its dp."""
    def rho(P, T, m):
        return P * 1e5 * m / 1000 / o.R / T

    def normal(dp, P, T, m):
        return o.orifice_mass(dp, rho(P, T, m), .01, .02) / m
    ratio = normal(5e3, 4.5, 313.15, 32.17) / normal(5e3, 5.0, 298.15, 28.95)
    assert math.isclose(ratio, o.normal_flow_factor(4.5, 313.15, 32.17, 5.0, 298.15, 28.95))


def test_curie_by_counting_states():
    """Second route: mean moment of S = 1 from the Boltzmann weights of its three states."""
    T, B = 293.15, 0.001
    w = {m: math.exp(-2 * o.MU_B * m * B / o.K_B / T) for m in (-1, 0, 1)}
    moment = sum(-2 * o.MU_B * m * v for m, v in w.items()) / sum(w.values())
    assert math.isclose(o.N_A * moment * o.MU0 / B, o.chi_molar(T), rel_tol=1e-6)
    assert math.isclose(o.chi_molar(T), o.constant("oxygen_molar_susceptibility"), rel_tol=2e-3)


def test_nernst_by_work():
    """Second route: isothermal work of expansion, summed over small steps."""
    n, T, y = 20000, 923.0, 0.92
    vs = [1 / y + (1 / o.YO - 1 / y) * (k + .5) / n for k in range(n)]
    work = sum(o.R * T / v for v in vs) * (1 / o.YO - 1 / y) / n
    assert math.isclose(-1000 * work / 4 / o.FARADAY, o.nernst(y, T), rel_tol=1e-6)


def test_sound_from_a_wave():
    """Second route: c^2 = dP/drho along an adiabat, by a small compression."""
    y, T = o.product(.92), 299.15
    cp = sum(v * o.shomate(o.SHOMATE[g], T) for g, v in y.items())
    molar = sum(v * o.M[g] for g, v in y.items()) / 1000
    g = cp / (cp - o.R)
    rho = 1e5 * molar / o.R / T
    c2 = 1e5 * ((1 + 1e-6)**g - (1 - 1e-6)**g) / (2e-6 * rho)
    assert math.isclose(math.sqrt(c2), o.sound(y, T), rel_tol=1e-7)
    assert 328 < o.sound({"O2": 1.0}, 299.15) < 331


def test_two_gas_instrument():
    assert math.isclose(o.two_gas_reading(o.sound({"O2": .4, "N2": .6}, 300), 300), .4, abs_tol=1e-9)
    assert o.two_gas_reading(o.sound(o.product(.92), 300), 300) > .99


def test_dew_point_round_trip():
    assert abs(o.dew(o.e_water(12.0)) - 12) < 1e-9 and abs(o.dew(o.e_ice(-30.0)) + 30) < 1e-9
    assert 2.9 < o.e_water(24.0) < 3.05              # steam tables: 2.98 kPa


def test_delay_and_tank_in_time_steps():
    # 1 litre at the state of the flow meter, 1 L/min: 60 s
    d = math.sqrt(4 * .001 / math.pi)
    assert math.isclose(o.transport_delay(1, d, 91, 300, 1, 91, 300), 60)
    y, dt = 92.0, 0.001                              # tank, tau = 27.13 min
    t = 0.0
    while y > 90:
        y += dt / 27.13 * (80 - y)
        t += dt
    assert abs(t - 27.13 * math.log(1.2)) < 0.01


def test_calibration_returns_the_gases():
    assert math.isclose(o.calibrated(93.5, .3, 93.5, 0, 95), 95) and abs(o.calibrated(.3, .3, 93.5, 0, 95)) < 1e-12


def test_uncertainty_by_random_draws():
    """Second route: draw every input, look at the spread of the result."""
    rnd = random.Random(27)
    out = []
    for _ in range(60000):
        a = [rnd.gauss(v, u) for _, v, u in o.PANEL[:4]]
        a += [rnd.uniform(-.3, .3), rnd.uniform(-.2, .2)]
        out.append(o.panel_model(*a))
    m = sum(out) / len(out)
    s = math.sqrt(sum((x - m)**2 for x in out) / (len(out) - 1))
    x, u, _ = o.combined(o.panel_model, [v for _, v, _ in o.PANEL], [q for *_, q in o.PANEL])
    assert abs(m - x) < 0.01 and abs(s / u - 1) < 0.02
    inside = sum(abs(v - x) < 2 * u for v in out) / len(out)
    assert 0.945 < inside < 0.965


def test_argon_correction_with_the_ratios_of_a_patent():
    """Second route: solve the speed of sound itself instead of using the constant factor w."""
    for ar, o2 in ((6.4, 93.5), (5.2, 94.0), (5.4, 93.5)):
        q = ar / o2
        exact = 100 * o.oxygen_from_two_gas(1.003, q, 299.15)
        assert abs(exact - 100.3 / (1 + 2.02 * q)) < 0.05 and exact < 92.0 and q > o.AR_PER_O2


def test_remaining_time_before_the_tank_passes_the_limit():
    """Second route: analyser cell and tank followed in small steps after the feed has fallen to 80 %."""
    delay, tau, y_cell, y_tank, dt, t = 82.9, 27.13 * 60, 92.0, 92.0, 0.01, 0.0
    seen = None
    while y_tank > 90:
        y_tank += dt / tau * (80 - y_tank)
        if t > delay:
            y_cell += dt / 5 * (80 - y_cell)
        if seen is None and y_cell < 90:
            seen = t
        t += dt
    assert abs(seen - (delay + 5 * math.log(1.2))) < 0.05 and abs((t - seen) / 60 - 3.55) < 0.01


def test_one_scale_for_wet_reference_air_and_wet_setting():
    wet = o.YO * (1 - 0.5 * o.e_water(26) / 91)
    shown = o.YO * math.exp(-o.nernst(0.92, y_ref=wet) * 4 * o.FARADAY / (1000 * o.R * 923))
    assert math.isclose(100 * shown, 92 / (1 - 0.5 * o.e_water(26) / 91), rel_tol=1e-9)


def test_project_tanks_in_time_steps():
    """Second route: product tank and delivery tank of the project followed in small steps."""
    first, second = o.project_tanks()
    y0, limit = 100 * o.read("design", "product_purity"), 100 * o.read("design", "rule_product_purity_min")
    a = b = y0
    t, dt, passed = 0.0, 0.001, None
    while b > limit:
        a, b = a + dt / first * (80 - a), b + dt / second * (a - b)
        t += dt
        if passed is None and a < limit:
            passed = t
    assert abs(passed - o.time_to_limit(first, y0, 80, limit)) < 0.01
    assert abs(t - o.two_tanks_to_limit(first, second, y0, 80, limit)) < 0.02
