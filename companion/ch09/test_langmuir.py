import math
import random

from ch09 import langmuir as L


def test_constants_give_back_the_two_numbers():
    q, b = L.constants(1.29, 0.98)
    assert math.isclose(L.loading(1, q, b), 1.29)
    assert math.isclose(L.working(1.2, 0.2, q, b), 0.98)


def test_limits_by_hand():
    assert math.isclose(L.loading(2, 3, 0.5), 1.5)              # b p = 1: half full
    assert math.isclose(L.loading(1e-6, 3, 0.5), 1.5e-6, rel_tol=1e-5)
    assert math.isclose(L.loading(1e9, 3, 0.5), 3, rel_tol=1e-6)


def test_sites_filled_and_emptied_at_random():
    """Second route: single sites change at random, no formula for the balance."""
    rng, n = random.Random(4), 4000
    for bp in (0.5, 5.0):
        full, count, total, c = [False] * n, 0, 0, 1 / (1 + bp)
        for step in range(400_000):
            i, u = rng.randrange(n), rng.random()
            if full[i]:
                if u < c:                       # desorption, rate 1
                    full[i], count = False, count - 1
            elif u < c * bp:                    # adsorption, rate b p
                full[i], count = True, count + 1
            if step >= 100_000:
                total += count
        assert abs(total / 300_000 / n - bp / (1 + bp)) < 0.01
