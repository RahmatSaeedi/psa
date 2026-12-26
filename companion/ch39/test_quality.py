"""Hand calculations and second routes. A test never writes a file the book prints."""
import math
import random

from ch39 import quality as q


def test_balance_with_a_made_up_plant():
    # 1000 mol/h feed, 7 ppm; 5 % of the CO leaves with the product. Count moles directly.
    feed_o2 = 1000 * q.Y_OF
    product = q.PSI * feed_o2 / q.Y_OP
    ratio = (0.05 * 1000 * 7e-6 / product) / 7e-6
    assert math.isclose(ratio, q.enrichment(0.05))
    assert math.isclose(q.penetration(q.enrichment(0.3)), 0.3)


def test_balance_argon_like_gas_follows_oxygen():
    assert math.isclose(q.enrichment(q.PSI), q.Y_OP / q.Y_OF)


def test_mass_concentration_by_hand():
    # 24.055 L/mol at 20 C and 1 atm
    assert abs(q.mass_conc(1, 28.01) - 28.01 / 24.055) < 1e-3


def test_ice_table_value_of_iapws():
    # verification value printed in the release: 230 K, 8.947 35 Pa
    assert abs(q.p_ice(230.0) - 8.94735) < 1e-4


def test_heat_is_the_slope_and_frost_inverts():
    h = 1e-3
    slope = (math.log(q.p_ice(q.TT)) - math.log(q.p_ice(q.TT - h))) / h
    assert math.isclose(q.R * q.TT**2 * slope, q.sublimation_heat(), rel_tol=1e-4)
    assert abs(q.p_ice(q.frost(6.789)) - 6.789) < 1e-6
    assert abs(q.p_ice_cc(q.frost_cc(6.789)) - 6.789) < 1e-9


def test_purge_by_time_steps():
    c, dt, t = 9234.0, 1e-4, 0.0
    while c > 5:
        c -= c * dt
        t += dt
    assert abs(t - q.purge_volumes(9234, 5)) < 1e-2


def test_risks_by_random_plants():
    rng = random.Random(39)
    u = q.u_mean(1)
    A = 5.0
    n, bad, good = 200000, 0, 0
    for _ in range(n):
        y = rng.gauss(3, 1)
        x = y + rng.gauss(0, q.S_REP) + rng.gauss(0, q.U_CAL)
        bad += y > 5 and x <= A
        good += y <= 5 and x > A
    b, g = q.global_risks(A, u)
    assert abs(bad / n - b) < 6e-4 and abs(good / n - g) < 8e-4


def test_risks_by_the_other_order_of_integration():
    # Sum over the READING x: x is normal(m, s^2 + u^2) and y given x follows posterior().
    # The two orders share only Phi. A cell that straddles the limit (a former fault) fails here.
    u, m, s = q.u_mean(1), q.PRIOR_MEAN, q.PRIOR_SD
    sx = math.hypot(u, s)

    def over_x(lo, hi, chance, n=8000):
        h = (hi - lo) / n
        xs = [lo + (i + 0.5) * h for i in range(n)]
        return sum(math.exp(-0.5 * ((x - m) / sx)**2) * chance(x) for x in xs) * h \
            / (sx * math.sqrt(2 * math.pi))

    def above(x):
        mean, sd = q.posterior(x, u)
        return q.Phi((mean - 5) / sd)
    for A in (5.0, q.acceptance(q.K95, u)):
        out, within = q.global_risks(A, u)
        assert abs(over_x(m - 9 * sx, A, above) - out) < 1e-7
        assert abs(over_x(A, m + 9 * sx, lambda x: 1 - above(x)) - within) < 1e-7


def test_lower_limit_mirrors_the_upper():
    # a true value on the lower limit is accepted with chance Phi(-k)
    assert math.isclose(q.Phi((90 - q.acceptance_low(1.645, 0.4, 90)) / 0.4), q.Phi(-1.645))


def test_mean_of_three_tubes_shares_the_batch_error():
    rng = random.Random(7)
    err = []
    for _ in range(60000):
        batch = rng.gauss(0, q.U_CAL)
        err.append(sum(batch + rng.gauss(0, q.S_REP) for _ in range(3)) / 3)
    assert abs(math.sqrt(sum(e * e for e in err) / len(err)) - q.u_mean(3)) < 5e-3


def test_posterior_by_sorting_random_days():
    rng = random.Random(3)
    u, hits = q.u_mean(1), []
    for _ in range(600000):
        y = rng.gauss(3, 1)
        if abs(y + rng.gauss(0, u) - 4.2) < 0.05:
            hits.append(y)
    m, s = q.posterior(4.2, u)
    assert abs(sum(hits) / len(hits) - m) < 0.02
    assert abs(sum(y > 5 for y in hits) / len(hits) - q.Phi((m - 5) / s)) < 0.004


def test_detection_time_by_simulation():
    rng = random.Random(5)
    total, n = 0.0, 100000
    for _ in range(n):
        t = rng.uniform(0, 24)
        while rng.random() > 0.8:
            t += 24
        total += t + 1
    assert abs(total / n - q.mean_undetected(24, 0.8, 1)) < 0.15


def test_clean_tests():
    p = q.bad_share_bound(30)
    assert math.isclose((1 - p)**30, 0.05)


def test_flush_by_time_steps():
    y, t, dt = 4.2, 0.0, 1e-5
    y_in = 0.54
    while y > 1.0:
        y += dt * q.FLOW * (y_in - y) / q.tank_content()
        t += dt
    assert abs(t - q.flush_time(4.2, y_in, 1.0)) < 1e-3
