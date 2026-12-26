"""Hand values and routes that do not use the formula under test."""
import itertools
import math
import os
import random

import yaml

from app_f import forms_f as F


def test_slope_by_hand():
    mean, b, sb = F.slope([1, 2, 4])                 # line 0.8333 + 1.5 t, squared residuals 1/6
    assert math.isclose(mean, 7 / 3) and math.isclose(b, 1.5)
    assert math.isclose(sb, math.sqrt(1 / 6 / 1 / 2))


def test_slope_has_the_least_squares():
    y = F.READINGS[-6:]
    m, b, _ = F.slope(y)

    def sse(a, c):
        return sum((v - a - c * (i - 2.5)) ** 2 for i, v in enumerate(y))
    assert all(sse(m, b) <= sse(m + da, b + db) for da in (-.01, 0, .01) for db in (-.01, 0, .01))


def test_uncertainty_of_the_slope_on_random_series():
    rng, inside, n = random.Random(3), 0, 20000
    for _ in range(n):
        y = [50 + 0.1 * i + rng.gauss(0, 0.2) for i in range(6)]
        _, b, sb = F.slope(y)
        inside += abs(b - 0.1) < F.T4 * sb
    assert abs(inside / n - 0.95) < 0.006


def test_flow_by_counting_moles():
    r = F.results()
    moles = 101325 * 37.5 / 1.02 / (8.314462618 * 293.15)       # true volume at the state of the display
    assert math.isclose(moles * 8.314462618 * 273.15 / 101325, r["flow"], rel_tol=1e-9)
    assert r["a"] > F.LIMIT > r["c"] > r["flow"] and r["again"] > r["accept"]
    assert F.PEAK < r["lower"] < r["upper"] < F.LIMIT              # the clause fails, the peak is still covered


def test_limits_are_those_of_the_project():
    from bookdata import read
    assert F.LIMIT == read("design", "train_capacity")
    assert read("design", "changeover_set_min") <= 3.98 <= read("design", "changeover_set_max")      # form 6, row 2
    assert F.normal_flow(F.ALARM_DISPLAY) < F.ALARM_SET


def test_shortage_is_air_not_recovery():
    r = F.results()
    oxygen_in, oxygen_out = 0.2095 * r["feed"], F.Y_READ * r["flow"]
    assert math.isclose(oxygen_out / oxygen_in, r["psi"], rel_tol=1e-3) and r["psi"] > read_recovery()
    assert math.isclose(r["feed"], air_by_volume(0.075), rel_tol=2e-3)


def air_by_volume(drop):
    """Second route: 95 % of the plate, 3 % of the air lost, outdoor m3 per Nm3 of the hot day (Ch 21)."""
    from bookdata import read
    return 510 * 0.95 * 0.97 / read("design", "site_herat_free_air_hot") * (F.P_ATM - drop) / F.P_ATM


def test_small_clogging_only_shortens_the_idling():
    assert F.air(0.015) == F.air(0.030) == F.FEED > F.air(0.032)
    assert abs(air_by_volume(F.drop_limit()) - F.FEED) < 0.5


def read_recovery():
    from bookdata import read
    return read("design", "recovery_design")


def test_look_back_by_stepping():
    m = 0.0
    while F.E_LEFT + (F.E_FOUND - F.E_LEFT) * m / F.MONTHS < F.E_LIMIT:
        m += 1e-4
    assert abs(m - F.results()["back"]) < 2e-4


def test_little_by_daily_count_and_random_items():
    rate, life, mean = F.little(F.ITEMS, 20)
    count = [sum(a <= d < b for a, b in F.ITEMS) for d in range(20)]
    assert math.isclose(sum(count) / 20, mean) and math.isclose(rate * life, mean)
    rng, t, items = random.Random(5), 0.0, []
    while t < 20000:
        t += rng.expovariate(0.25)
        items.append((t, t + rng.uniform(1, 12)))
    seen = sum(sum(a <= d < b for a, b in items) for d in range(1000, 19000, 60)) / 300
    assert abs(seen - 0.25 * 6.5) < 0.15


def test_downtime_event_by_event():
    total = 0.0
    for _, n, w, r in F.LOG:
        for _ in range(n):
            total += w + r
    n = sum(x[1] for x in F.LOG)
    up, down = (F.HOURS - total) / n, total / n
    assert math.isclose(up / (up + down), 1 - total / F.HOURS)


def test_scores_order_like_the_sum():
    small = list(itertools.product(range(1, 6), repeat=3))
    for a, b in itertools.product(small[::7], small[::5]):
        assert (F.risk(*a) > F.risk(*b) * 1.5) == (sum(a) > sum(b))
    assert F.risk(5, 5, 1) / F.risk(3, 3, 3) > 99


def test_stale_records_by_hand():
    assert F.stale(F.EDGES, F.CHANGES, F.TESTED) == ["R5", "R7", "R8", "R9", "R10", "R12"]
    new = {**F.TESTED, "R5": 17.5, "R7": 20, "R8": 20, "R9": 20, "R10": 20}
    assert F.stale(F.EDGES, F.CHANGES, new) == ["R12"]
    assert "R5" in F.stale(F.EDGES, F.CHANGES, {**new, "R5": 17})          # same moment is not after


def test_every_filled_form_is_complete():
    with open(os.path.join(F.HERE, "forms.yml"), encoding="utf-8") as fh:
        forms = yaml.safe_load(fh)
    assert [f["n"] for f in forms] == list(range(1, 13))
    for f in forms:
        assert all(len(r) == len(f["columns"]) == len(f["widths"]) and all(str(c).strip() for c in r) for r in f["rows"])


def test_student_factors():
    from scipy.stats import t
    assert [round(t.ppf(0.975, k), 3) for k in (2, 3, 4)] == [4.303, 3.182, F.T4]


def test_wrong_order_only_for_unequal_scores():
    small = list(itertools.product(range(1, 6), repeat=3))
    bad = [a for a in small for b in small if math.prod(a) < math.prod(b) and sum(a) > sum(b)]
    assert len(bad) == 165 and min(max(a) - min(a) for a in bad) == 3


def test_rounding_can_reverse_sums_one_or_two_apart():
    ends = [(k, k - .49, k + .49) for k in range(1, 6)]                 # a score and the ends of what rounds to it
    def reversed_at(gap):
        rows = [r for r in itertools.product(ends, repeat=3)]
        return any(sum(a[0] for a in x) - sum(b[0] for b in y) == gap
                   and F.risk(*(a[1] for a in x)) < F.risk(*(b[2] for b in y)) for x in rows[::3] for y in rows[::7])
    assert reversed_at(1) and reversed_at(2) and not reversed_at(3)
