import math
import random

from ch20 import hospital as H
from ch20 import simultaneous as S
from design import demand as D


def test_three_beds_by_hand():
    p = S.binomial(3, 0.25)
    assert all(math.isclose(x, y / 64) for x, y in zip(p, (27, 27, 9, 1)))


def test_moments_match_the_formulas():
    m, v = S.moments(S.binomial(28, 0.25))
    assert math.isclose(m, 7) and math.isclose(v, 28 * 0.25 * 0.75)
    m, v = S.moments(S.poisson(7, 80))
    assert math.isclose(m, 7) and math.isclose(v, 7)


def test_poisson_is_the_limit_of_the_binomial():
    for x, y in zip(S.binomial(1000, 7e-3), S.poisson(7, 20)):
        assert abs(x - y) < 1e-3


def simulate(rate, stay, days, seed):
    """Patients one by one: random arrivals, random stay; time share of each number."""
    rng, t, ev = random.Random(seed), 0.0, []
    while t < days:
        t += rng.expovariate(rate)
        ev += [(t, 1), (t + stay(rng), -1)]
    ev.sort()
    share, n, last, up, warm = {}, 0, 0.0, {}, 100
    for time, step in ev:
        if time > days:
            break
        if last > warm:
            share[n] = share.get(n, 0) + time - last
            if step > 0:
                up[n + 1] = up.get(n + 1, 0) + 1
        last, n = time, n + step
    total = sum(share.values())
    return {k: v / total for k, v in share.items()}, {k: v / total for k, v in up.items()}


def test_random_admissions_give_poisson_for_two_kinds_of_stay():
    p = S.poisson(7, 30)
    for stay in (lambda r: r.expovariate(1 / 4), lambda r: r.uniform(0, 8)):
        share, up = simulate(1.75, stay, 40000, 3)
        assert all(abs(share.get(j, 0) - p[j]) < 0.006 for j in range(16))
        high = sum(v for k, v in share.items() if k >= 12)
        length = high / up[12]
        assert abs(length / (sum(p[12:]) / (1.75 * p[11])) - 1) < 0.08


def test_error_of_a_short_measurement():
    rng, means = random.Random(5), []
    for i in range(500):
        t, area = -40.0, 0.0                    # 40 days of run-in, then 14 days
        while t < 14:
            t += rng.expovariate(1.75)
            end = t + rng.expovariate(1 / 4)
            area += max(0, min(end, 14) - max(t, 0)) if t < 14 else 0
        means.append(area / 14)
    m = sum(means) / 500
    sd = math.sqrt(sum((x - m)**2 for x in means) / 499)
    assert abs(sd / 7 / S.mean_error(7, 4, 14) - 1) < 0.1


def test_compound_flow():
    one = [0, .6, .3, 0, 0, 0, .1]
    m, v = S.moments(S.total_flow(S.poisson(7, 45), one, 250))
    assert math.isclose(5 * m, 63, rel_tol=1e-6) and math.isclose(25 * v, 945, rel_tol=1e-5)


def test_published_simulation_bradley_2014():
    lines = " ".join(S.lesson_d())
    assert "43.5 % (paper 43.8" in lines and "28.9 % (paper 29.3" in lines


def test_least_variance_by_search():
    x, u = S.combine([(10.4, .5), (11.6, .8)])
    w = min((k / 1000 for k in range(1001)), key=lambda w: (w * .5)**2 + ((1 - w) * .8)**2)
    assert abs(w * 10.4 + (1 - w) * 11.6 - x) < 0.001
    assert math.isclose(u, math.hypot(w * .5, (1 - w) * .8), rel_tol=1e-4)


def test_window_peak_never_grows_with_a_multiple():
    _, f = S.day()
    for n in (1, 3, 6):
        for k in (2, 4, 6):
            assert S.window_peak(f, n * k) <= S.window_peak(f, n) + 1e-9


def test_hospital_agrees_with_the_design_program():
    for w, y in ((False, 0), (True, 0), (True, D.YEARS)):
        v = D.summary(w, y)
        a, b, c = H.basis(w, y)
        assert abs(a - D.nm3h(v["average"])) < 0.01
        assert abs(b - D.nm3h(v["busiest_hour"])) < 0.01
        assert abs(c - D.nm3h(v["peak"])) < 0.01


def test_normal_level_against_exact_distribution():
    p = H.exact()
    m, v = S.moments(p)
    lim = m + 1.645 * math.sqrt(v)
    assert 0.04 < sum(q for i, q in enumerate(p) if i > lim) < 0.06


def test_one_relation_gives_the_design_demand():
    v, s = H.model()
    assert abs(v - H.basis()[2]) < 1e-9 and abs(s - H.spread(True, D.YEARS)) < 1e-9


def test_normal_curve_from_the_ratio_of_two_probabilities():
    """The step of ln P is -y/s^2; the sum of the steps gives the area beyond kappa."""
    n, a = 20000, 0.25
    s2 = n * a * (1 - a)
    p = [1.0]
    for y in range(1, 1000):
        p.append(p[-1] * math.exp(-(y - 0.5) / s2))
    total = 2 * sum(p) - 1
    j = round(1.645 * math.sqrt(s2))
    assert abs(sum(p[j:]) / total - S.tail(1.645)) < 0.002
    assert abs(S.tail(1.645) - 0.05) < 1e-4 and abs(S.tail(2.326) - 0.01) < 1e-4


def test_real_cylinder_agrees_with_chapter_2():
    from ch02 import sources
    assert abs(S.cylinder(50, 150, 10) - sources.usable_volume(50, 6.5735, 0.4131)) < 2e-3
    assert abs(S.oxygen_z(150) - 0.936) < 1e-3


def test_parts_of_a_poisson_total_are_independent():
    m, g = 7, 0.3
    for i in range(6):
        for j in range(8):
            joint = S.poisson(m, 20)[i + j] * math.comb(i + j, i) * g**i * (1 - g)**j
            assert math.isclose(joint, S.poisson(m * g, 20)[i] * S.poisson(m * (1 - g), 20)[j])


def test_mean_excess_above_a_level():
    k, dz = 1.645, 1e-3
    pdf = [math.exp(-z * z / 2) / math.sqrt(2 * math.pi) for z in (k + dz * (i + .5) for i in range(8000))]
    excess = sum(dz * (i + .5) * q for i, q in enumerate(pdf)) / sum(pdf)
    lost = math.exp(-k * k / 2) / math.sqrt(2 * math.pi)
    assert abs(excess - (lost / 0.05 - k)) < 2e-3
