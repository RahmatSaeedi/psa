"""Hand calculations and second routes for appendix A. No test writes a file."""
import math
import random

from app_a import app_a_math as m


def test_time_against_small_steps():
    """Second route: follow dP/dt = -P/tau in very small steps, no logarithm anywhere.

    The time constant is arbitrary: only the ratio of the two times is used."""
    tau, p, t, dt, t5 = 1.0, 6.0, 0.0, 1e-5, None
    while p > 3:
        p -= dt * p / tau
        t += dt
        if t5 is None and p <= 5:
            t5 = t
    assert abs(10 * t / t5 - m.time_to(3)) < 0.01


def test_shelf_against_simulation():
    """Second route: orders followed one by one, not a sum of probabilities."""
    for rate, stock in ((2, 1), (2, 2), (6, 4), (6, 5)):
        empty = 1 - m.shelf(stock, rate * .25)
        assert abs(m.shelf_empty_simulated(rate, stock) - empty) < 0.006
    for rate in (2, 6):                                      # one valve that stops: m/(1+m)
        q = rate * .25
        assert abs(m.shelf_empty_simulated(rate, 1, stops=True) - q / (1 + q)) < 0.006


def test_t_and_valve_limits():
    assert abs(m.within_t(2.365, 8) - 0.95) < 1e-3          # table value of Student's t, 7 degrees of freedom
    assert math.isclose(m.valve(6) / 6, m.valve(4) / 4)      # choked: proportional to the pressure
    assert abs(m.valve_time(3) - m.time_to(3)) < 0.01


def test_thomas_against_fractions():
    x = m.thomas([0, -1, -1], [3, 3, 3], [-1, -1, 0], [120, 20, 40])
    assert all(math.isclose(a, b) for a, b in zip(x, (1060 / 21, 220 / 7, 500 / 21)))


def test_thomas_against_full_elimination():
    rng, n = random.Random(3), 12
    low, up = [rng.uniform(-1, 1) for _ in range(n)], [rng.uniform(-1, 1) for _ in range(n)]
    main, rhs = [rng.uniform(3, 4) for _ in range(n)], [rng.uniform(-5, 5) for _ in range(n)]
    a = [[main[i] if i == j else low[i] if j == i - 1 else up[i] if j == i + 1 else 0 for j in range(n)] for i in range(n)]
    x = m.thomas(low, main, up, rhs)
    assert all(math.isclose(u, v, abs_tol=1e-12) for u, v in zip(m.matvec(a, x), rhs))


def test_two_vessels_against_small_steps():
    p, q, dt = 6.0, 1.0, 1e-4
    for _ in range(20000):
        f = p - q
        p, q = p - dt * .1 * f, q + dt * .5 * f
    a, b = m.two_vessels(2, 6, 1, .1, .5)
    assert abs(p - a) < 1e-3 and abs(q - b) < 1e-3


def test_gas_is_conserved_between_vessels():
    # volumes are in the ratio 1/a1 : 1/a2
    for t in (0, 1, 7):
        a, b = m.two_vessels(t, 6, 1, .1, .5)
        assert math.isclose(a / .1 + b / .5, 6 / .1 + 1 / .5)


def test_sensitivities_against_differences():
    d, h = m.sensitivities(), 1e-5
    assert math.isclose(d["p1"], (m.time_to(3, p1=5 + h) - m.time_to(3, p1=5 - h)) / 2 / h, rel_tol=1e-6)
    assert math.isclose(d["p0"], (m.time_to(3, p0=6 + h) - m.time_to(3, p0=6 - h)) / 2 / h, rel_tol=1e-6)
    assert math.isclose(d["pf"], (m.time_to(3 + h) - m.time_to(3 - h)) / 2 / h, rel_tol=1e-6)
    assert math.isclose(d["t1"], (m.time_to(3, t1=10 + h) - m.time_to(3, t1=10 - h)) / 2 / h, rel_tol=1e-6)


def test_uniform_mean_density_has_area_one_and_unit_spread():
    for n in (1, 2, 4):
        zs = [-3.5 + .001 * i for i in range(7001)]
        f = [m.mean_of_uniform(z, n) for z in zs]
        assert abs(m.trapezoid(f, .001) - 1) < 2e-3
        assert abs(m.trapezoid([z * z * y for z, y in zip(zs, f)], .001) - 1) < 3e-3


def test_poisson_against_random_arrivals():
    """Second route: exponential waiting times, counted in one year."""
    rng, hits, n = random.Random(5), [0] * 30, 40000
    for _ in range(n):
        t, k = rng.expovariate(2), 0
        while t < 1:
            t, k = t + rng.expovariate(2), k + 1
        hits[k] += 1
    assert all(abs(hits[k] / n - m.poisson(k, 2)) < 0.01 for k in range(6))


def test_molar_volume_by_hand():
    # 8.314463 x 273.15 / 101325 = 0.0224140 m3/mol
    assert math.isclose(m.R * 273.15 / m.ATM, 0.022414, rel_tol=1e-5)


def test_steps_printed_in_the_lessons():
    """The intermediate numbers a reader follows with a pencil."""
    assert abs(6 * (5 / 6) ** 2 - m.pressure(20)) < 1e-12 and abs(-5 / m.TAU + 0.0912) < 5e-5
    for p, ratio in ((3, .999), (2, .963)):
        x = 1 - 1.01325 / p
        assert abs(1.5 * math.sqrt(x / .7) * (1 - x / 2.1) - ratio) < 5e-4
        assert abs(m.valve(p) / p / (m.valve(6) / 6) - ratio) < 5e-4
    d = m.sensitivities(p1=m.pressure(20), t1=20)
    for name, u, part in (("p1", .02, .50), ("p0", .02, .16), ("t1", .1, .19), ("pf", .02, .37)):
        assert abs(abs(d[name]) * u - part) < 0.0051
