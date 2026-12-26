import math

from ch04 import argon as a

O2, AR, N2 = 0.209476, 0.00934, 0.78084


def test_by_hand():
    # 209.5 mol O2 and 9.3 mol Ar: 209.5 / 218.8
    assert math.isclose(a.purity(O2, AR, N2, 1), 209.476 / 218.816)
    # nothing removed: air again (0.034 % trace gases are neglected)
    assert math.isclose(a.purity(O2, AR, N2, 0), O2, rel_tol=5e-4)


def test_product_sums_to_one_and_agrees_with_removal():
    n, ar = a.product(O2, AR, 0.93)
    assert math.isclose(n + ar + 0.93, 1)
    removed = 1 - n / 0.93 * O2 / N2
    assert math.isclose(a.purity(O2, AR, N2, removed), 0.93)


def test_loss_together_keeps_ceiling():
    assert math.isclose(a.purity(O2 / 2, AR / 2, N2, 1), a.purity(O2, AR, N2, 1))
