import math
import random
from datetime import date

from ch21 import basis21 as B


def test_conversion_by_hand():
    # 1 mol of ideal gas: 22.414 L at 0 C, 24.055 L at 20 C
    assert math.isclose(B.convert(24.055, B.P0, 293.15, B.P0, 273.15), 22.414, rel_tol=1e-3)
    assert math.isclose(B.convert(10, 2e5, 300, 1e5, 300), 20)


def test_sensitivities_against_small_steps():
    f = lambda **k: B.suction(**{**dict(oxygen=37, recovery=.4, p=9e4, t=315), **k})       # noqa: E731
    base, h = f(), 1e-6
    for name, value, expected in (("oxygen", 37, 1), ("recovery", .4, -1), ("p", 9e4, -1), ("t", 315, 1)):
        assert math.isclose((f(**{name: value * (1 + h)}) / base - 1) / h, expected, rel_tol=1e-4)


def test_margin_against_random_draws():
    """Second route: draw the three factors and count; the formula for the sum of variances is not used."""
    rng, us = random.Random(21), (.15, .05, .08)
    n = 200_000
    m = B.margin(B.combine(us), .95)
    short = sum(math.prod(math.exp(rng.gauss(0, B.spread(u))) for u in us) > m for _ in range(n)) / n
    assert abs(short - .05) < .002


def test_margin_with_another_shape():
    """Uniform factors with the same uncertainty: the formula is only approximate, but close."""
    rng, us = random.Random(3), (.15, .05, .08)
    n = 200_000
    m = B.margin(B.combine(us), .95)
    short = sum(math.prod(rng.uniform(1 - 3 ** .5 * u, 1 + 3 ** .5 * u) for u in us) > m for _ in range(n)) / n
    assert .01 < short < .05


def test_spread_gives_back_the_relative_uncertainty():
    s = B.spread(.15)
    assert math.isclose(math.sqrt(math.exp(s * s) - 1), .15)
    assert abs(s - .15) < .001


def test_revision_rate_is_the_maximum_of_the_likelihood():
    lam, n = B.revision_rate()
    total = sum(B.ages())
    like = lambda x: n * math.log(x) - x * total                                          # noqa: E731
    assert n == 9 and all(like(lam) > like(lam * k) for k in (.9, .99, 1.01, 1.1))
    assert math.isclose((date(2007, 3, 28) - date(2002, 8, 29)).days / 365.25, B.ages()[0])


def test_poisson_by_random_waiting_times():
    rng, lam = random.Random(5), .07
    n = 50_000
    hit = sum(min(rng.expovariate(lam) for _ in range(12)) < 1 for _ in range(n)) / n
    assert abs(hit - B.changed(12, lam, 1)) < .01


def test_paths_by_walking():
    c = B.paths(B.A, B.B)
    for i in range(6):
        for k in range(3):
            assert c[i][k] == sum(1 for j in range(6) if B.A[i][j] and B.B[j][k])


def test_limits():
    assert B.allowed([90], [96, 95.7]) == (90, 95.7) and B.allowed([99], [100, 95.7]) is None
    assert B.allowed([5], [5]) == (5, 5)


def test_weather_file():
    d = B.daily_max()
    assert len(d) > 3900 and 40 < max(d) < 46 and B.days_above([1, 2, 3, 4], 2) == 365.25 / 2


def test_two_counts_of_warm_days():
    """The spread between the two rules is the days recorded exactly at the limit, counted here directly."""
    d = B.daily_max()
    same = 365.25 * d.count(42.0) / len(d)
    assert math.isclose(B.days_from(d, 42) - B.days_above(d, 42), same)
    assert B.days_above(d, 42) < 0.5 < 1.6 < B.days_from(d, 42) < 1.7


def test_product_of_margins_is_short_by_random_draws():
    """The chance that three 95 % margins together are too small is not 0.05 cubed."""
    rng, s = random.Random(8), [B.spread(u) for u in (.15, .05, .08)]
    m, n = math.exp(1.6449 * sum(s)), 400_000
    short = sum(sum(rng.gauss(0, v) for v in s) > math.log(m) for _ in range(n)) / n
    assert abs(short - B.shortage(m, B.combine((.15, .05, .08)))) < 5e-4 and short > 30 * .05 ** 3


def test_interval_and_spread_of_the_rate():
    assert math.isclose(B.changed(12, .07, B.check_interval(12, .07, .2)), .2)
    rng, lam = random.Random(4), .07                      # nine ended lives, drawn many times
    est = [9 / sum(rng.expovariate(lam) for _ in range(9)) for _ in range(40_000)]
    logs = [math.log(x) for x in est]
    mean = sum(logs) / len(logs)
    sd = math.sqrt(sum((x - mean) ** 2 for x in logs) / len(logs))
    assert abs(sd - 1 / 3) < .03                          # 1/sqrt(9) is the large-sample value


def test_herat_pressure_near_the_barometer_estimate():
    # isothermal estimate with 15 C: exp(-980/8435)
    assert abs(B.air_pressure(980) / B.P0 - math.exp(-980 / 8435)) < .01
