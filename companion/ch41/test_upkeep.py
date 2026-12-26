"""Every check uses a hand value, a published value or a route that does not use the formula."""
import math
import random
from statistics import NormalDist

from ch41 import upkeep as U

T0 = U.scale(U.MEAN, 3)


def draw(rng, t0, beta):
    return t0 * (-math.log(1 - rng.random())) ** (1 / beta)


def test_rounds_by_simulation():
    rng, n = random.Random(1), 60000
    for window, every, p in ((12, 5, .7), (48, 168, .8)):
        hit = 0
        for _ in range(n):
            t = rng.random() * every                 # time from the fault to the next round
            while t < window:
                if rng.random() < p:
                    hit += 1
                    break
                t += every
        assert abs(hit / n - U.seen(window, every, p)) < 0.008


def test_reference_pressure_drop_by_hand():
    assert math.isclose(U.at_reference(0.4, 2, 2), 0.1)
    assert math.isclose(U.at_reference(0.4, 2, 1), 0.2)


def test_power_slope_against_a_small_step():
    def w(p):
        return (p / 1.01325) ** (0.4 / 1.4) - 1
    assert math.isclose(U.power_per_bar(8), (w(8.0005) - w(7.9995)) / 0.001 / w(8), rel_tol=1e-5)


def test_filter_interval_by_search():
    def cost(t):
        return 150 / t + 175.5 * 0.05 * t / 2
    best = min((cost(t / 1000), t / 1000) for t in range(1000, 20000))[1]
    assert abs(best - U.filter_interval(150, 175.5, 0.05)) < 0.002


def test_run_lengths_against_nist_and_simulation():
    for shift, value in ((0.5, 26.6), (1, 8.38), (2, 3.34), (3, 2.19)):     # NIST 6.3.2.3.1
        assert abs(U.run_length_cusum(shift) - value) < 0.1
    assert abs(U.run_length_cusum(0) - 336) < 1.5
    rng, total = random.Random(5), 0
    for _ in range(20000):
        c = d = 0
        while c <= 4:
            c, d = max(0.0, c + rng.gauss(1, 1) - 0.5), d + 1
        total += d
    assert abs(total / 20000 - 8.38) < 0.12
    assert math.isclose(U.run_length_shewhart(1), 44.0, abs_tol=0.05)


def test_cusum_by_hand():
    assert [round(c, 6) for c in U.cusum([10, 9, 9, 12], 10, 1)] == [0, .5, 1.0, 0]


def test_life_formulas():
    assert math.isclose(U.lived(400, T0, 3), U.MEAN, rel_tol=1e-6)          # area under 1 - F
    assert math.isclose(U.failed(T0, T0, 3), 1 - math.exp(-1))
    eps = 1e-6
    slope = (U.failed(12 + eps, T0, 3) - U.failed(12 - eps, T0, 3)) / (2 * eps)
    assert math.isclose(slope / (1 - U.failed(12, T0, 3)), U.hazard(12, T0, 3), rel_tol=1e-6)
    rng = random.Random(2)
    first = [min(draw(rng, T0, 3) for _ in range(4)) for _ in range(40000)]
    assert abs(sum(first) / 40000 - U.MEAN / 4 ** (1 / 3)) < 0.1


def test_fit_finds_known_values_and_the_top():
    rng, bad, good = random.Random(8), [], []
    for _ in range(4000):
        life, now = draw(rng, 25, 3), rng.uniform(5, 40)
        (bad if life < now else good).append(min(life, now))
    b, s = U.fit(bad, good)
    assert abs(b - 3) < 0.12 and abs(s - 25) < 0.5
    b, s = U.fit(U.FAILED, U.RUNNING)
    top = U.loglik(U.FAILED, U.RUNNING, b, s)
    for x in (.9, 1.1):
        assert U.loglik(U.FAILED, U.RUNNING, b * x, s) < top
        assert U.loglik(U.FAILED, U.RUNNING, b, s * x) < top


def test_best_age_by_scan_and_by_simulation():
    a = U.best_age(T0, 3, 8)
    scan = min((U.cost_rate(t / 100, T0, 3, 8), t / 100) for t in range(300, 2300))[1]
    assert abs(a - scan) < 0.02
    rng, cost, time = random.Random(4), 0.0, 0.0
    for _ in range(100000):
        life = draw(rng, T0, 3)
        cost, time = cost + (8 if life < 12 else 1), time + min(life, 12)
    assert abs(cost / time / U.cost_rate(12, T0, 3, 8) - 1) < 0.02
    assert U.best_age(T0, 1, 8) is None
    rates = [U.cost_rate(t, 20, 1, 8) for t in (5, 10, 20, 60)]             # constant hazard
    assert rates == sorted(rates, reverse=True)


def test_spares_by_simulation():
    rng, there, n, now, orders = random.Random(6), 0, 100000, 0.0, []
    for _ in range(n):                               # stock 2, one ordered for one used
        now += rng.expovariate(0.1)
        orders = [t for t in orders if t > now - 4]
        there += len(orders) < 2
        orders.append(now)
    assert abs(there / n - U.on_shelf(2, 0.4)) < 0.004


def test_spares_when_the_plant_waits():
    for stock in (1, 2):                             # failure number i uses the part of order i - stock
        rng, there, n, up, orders = random.Random(16), 0, 100000, 0.0, []
        for i in range(n):
            fail = up + rng.expovariate(0.1)
            arrives = orders[i - stock] + 4 if i >= stock else 0.0
            there += arrives <= fail
            up = max(fail, arrives)                  # the plant stands still until the part is there
            orders.append(fail)
        assert abs(there / n - U.on_shelf_plant_waits(stock, 0.4)) < 0.004


def test_project_tank_by_small_steps():
    y, air = 20.95, 0.90093 / 7                      # fill to 7 bar and vent, by moles of oxygen
    for _ in range(4):
        y = y * air + 93 * (1 - air)
    assert 93 - y < 0.1 < (93 - 20.95) * air ** 3


def test_poisson_by_small_steps():
    p, h = [1.0] + [0.0] * 6, 1e-4
    for _ in range(10000):                           # rate 0.4 over time 1
        p = [p[j] + h * 0.4 * ((p[j - 1] if j else 0) - p[j]) for j in range(7)]
    for j in range(4):
        assert abs(p[j] - U.poisson(j, 0.4)) < 1e-4


def test_receiver_flush_by_small_steps():
    y, tau, h = 20.95, 13.34, 0.001
    for _ in range(round(U.flush_time(tau, 73.05, 0.1) / h)):
        y += h * (94 - y) / tau
    assert abs(94 - y - 0.1) < 0.001


def test_filling_and_flushing_by_small_steps():
    air, gas, y, h, tau = 1.01325 / 5, 1.01325 / 5, 20.95, 0.001, 13.34     # in receiver volumes at 5 bar
    for _ in range(30000):                                                  # 30 min of product
        d = h / tau
        if gas < 1:
            y, gas = (y * gas + 94 * d) / (gas + d), gas + d                # closed outlet
        else:
            y += d * (94 - y)                                               # constant pressure
    assert air < gas and abs(y - U.purity_at(30, tau, 5)) < 0.01


def test_dependent_days_with_rho_zero_and_direction():
    assert abs(U.days_to_false_alarm("cusum", 0) / 335 - 1) < 0.08
    assert U.days_to_false_alarm("cusum", .5) < 100
    assert U.days_to_false_alarm("point", .5, runs=1500) > 650


def test_yearly_renewal_by_simulation():
    rng, n, count = random.Random(9), 100000, 0
    for _ in range(n):
        t = draw(rng, T0, 3)
        while t < 12:
            count, t = count + 1, t + draw(rng, T0, 3)
    assert abs(count / n - U.renewals(12, T0, 3, 400)) < 0.004


def test_rounds_needed():
    n = U.rounds_needed(.95, .8)
    assert math.isclose(1 - .2 ** n, .95) and U.seen(48, 24, .8) >= .95


def test_one_sided_limit():
    assert math.isclose(NormalDist().cdf(-3), 0.00135, abs_tol=1e-5)
