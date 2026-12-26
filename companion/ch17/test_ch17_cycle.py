"""Tests of chapter 17 (some seconds; the long runs are read, not made).

    python -m pytest companion/ch17 -q
"""
import json
import math
import os

import numpy as np
import pytest

from ch17 import ch17_sensitivity as sens
from ch17 import ch17_steady as steady
from ch17 import ch17_validation as val
from ch17 import sun_cases as sun
from psa import physics
from psa.column import Column, Port
from psa.cycle import Plant, load_start
from psa.parameters import AIR, Bed, Cycle, R, Sorbent

HERE = os.path.dirname(os.path.abspath(__file__))


def mirrored(steps=20):
    """Largest relative difference of P between a run and its mirror."""
    a = Column(Sorbent(), Bed(length=0.6), cells=8, beds=2)
    b = Column(Sorbent(), Bed(length=0.6), cells=8, beds=2)
    n = a.n
    P = np.linspace(3e5, 1.2e5, n)
    y, air = np.array([0.5, 0.49, 0.01]), np.array(AIR)
    T = np.linspace(290.0, 310.0, n)
    a.fill(P, y, T)
    b.fill(P[::-1], y, T[::-1])
    for _ in range(steps):
        for col, feed, waste in ((a, 0, n - 1), (b, n - 1, 0)):
            col.step(0.05, [Port(feed, 6e5, air, C=5e-5, way=1),
                            Port(waste, 1.01e5, C=1.2e-4, way=-1)],
                     link=6e-5)
    return np.abs(b.P[::-1] / a.P - 1).max()


def test_mirrored_column_gives_the_mirrored_result(monkeypatch):
    """Phi_B = S Phi_A S. The friction of a face is that of its left
    cell, which leaves a small difference; with one friction for all
    faces only round-off is left."""
    assert 1e-7 < mirrored() < 1e-4
    monkeypatch.setattr(physics, "ergun_mobility",
                        lambda s, b, u, T, rho: np.full_like(T, 1e-3))
    assert mirrored() < 1e-10


def test_two_exchanges_change_nothing():
    pl = Plant(Cycle(), 20)
    pl.set_state(load_start(20))
    before = pl.col.c.copy(), pl.col.T.copy()
    pl.exchange()
    assert not np.allclose(pl.col.T, before[1])
    pl.exchange()
    assert np.array_equal(pl.col.c, before[0])
    assert np.array_equal(pl.col.T, before[1])


def test_tank_pressure_while_the_product_valve_is_closed():
    by_hand = -R * 298.15 / 2.4 * 2.119
    assert by_hand == pytest.approx(-2189, abs=1)
    with open(os.path.join(HERE, "expected", "e_base.txt"),
              encoding="utf-8") as fh:
        assert "2188" in fh.read()


def test_error_from_change_on_a_geometric_run():
    limit, mu, x = 60.0, 0.7, [58.0]
    for _ in range(3):
        x.append(limit - mu * (limit - x[-1]))
    d = x[2] - x[1]
    left = steady.error_from_change(d, (x[2] - x[1]) / (x[1] - x[0]))
    assert x[2] + left == pytest.approx(limit)


def test_long_runs_reach_one_state():
    f = np.load(steady.STORE)
    last = [f[k + "_row"][-1] for k in ("cold", "hot", "stored")]
    for r in last:
        assert 100 * r[0] == pytest.approx(93.01, abs=0.02)
        assert 100 * r[1] == pytest.approx(59.4, abs=0.05)
    assert 100 * f["cold_row"][100, 0] > 94.2      # the false end


def test_limit_of_three_grids():
    exact = [5 + 3 / n**2 for n in (10, 20, 40)]
    ratio, end = val.richardson(*exact)
    assert ratio == pytest.approx(4)
    assert end == pytest.approx(5)


def test_scan_and_least_squares_step_agree():
    runs = np.load(os.path.join(HERE, "sun_cases.npz"))
    pick, h = sun.FIT, 1.02
    for name in ("Pe", "rate", "bO"):
        m = 0.6 if name != "bO" else 1.2
        for _ in range(60):
            f = sun.predict(runs, name, m)[pick]
            up, dn = (sun.predict(runs, name, v)[pick]
                      for v in (m * h, m / h))
            J = (up - dn) / (2 * math.log(h))
            m *= math.exp(0.5 * (J @ (sun.Y[pick] - f)) / (J @ J))
        assert m == pytest.approx(sun.fit(runs, name)[0], rel=0.02)


def test_runs_of_the_small_unit_are_steady():
    for name in ("sun_cases", "sun_feed"):
        n, bad, halves, stored = np.load(
            os.path.join(HERE, name + ".npz"))["steady"]
        assert n > 100 and bad == 0 and halves < 1500 and stored < 5e-5


def test_bias_and_rms():
    assert val.bias([3, -3, 2, -2], [0] * 4) == pytest.approx(
        (0, math.sqrt(6.5)))
    assert val.bias([2.5] * 4, [0] * 4) == pytest.approx((2.5, 2.5))


def test_combined_uncertainty_against_random_draws():
    e = {k: sens.relative(k) for k in sens.U}
    rng = np.random.default_rng(1)
    total = sum(e[k] * rng.normal(0, u, 200_000)
                for k, u in sens.U.items())
    assert total.std() == pytest.approx(sens.combine(e, sens.U), rel=0.01)


def test_single_effects_add_up():
    base = sens.SWEEP["flow||2.06"]["product"]
    with open(os.path.join(HERE, "pair_check.json"),
              encoding="utf-8") as fh:
        for p in json.load(fh):
            pred = math.prod(v**sens.relative(k)
                             for k, v in p["change"].items())
            assert p["product"] / base == pytest.approx(pred, abs=0.02)


def test_uneven_flow_only_lowers_the_purity():
    even = sens.uneven(2.06, 0.0)[0]
    a, b = sens.uneven(2.06, 0.05)[0], sens.uneven(2.06, 0.1)[0]
    assert even > a > b


def test_wall_time_against_solved_conduction():
    from ch17 import ch17_examples as ex
    for D, h in ((0.026, 50), (0.5, 10)):
        ratio = ex.wall_time(D, h) / ex.wall_time_exact(D, h)
        assert 0.8 < ratio < 1.0            # the simple form is too short


def test_distance_after_the_last_change():
    e, mu = 1.0, 0.99
    d = (mu - 1) * e
    assert abs(d) / (1 - mu) == pytest.approx(e)              # before
    assert steady.error_from_change(abs(d), mu) == pytest.approx(mu * e)


def test_recovery_from_the_waste():
    y_P, y_F, psi = 0.93, 0.2095, 0.6115
    f = y_P / psi / y_F
    y_W = (f * y_F - y_P) / (f - 1)
    assert y_P * (y_F - y_W) / y_F / (y_P - y_W) == pytest.approx(psi)


def test_supplier_report_and_margin():
    F, P = 780, 120
    assert 0.93 * P / (0.2095 * F) == pytest.approx(0.683, abs=5e-4)
    assert (0.2095 * F - 0.93 * P) / (F - P) == pytest.approx(0.0785,
                                                              abs=1e-4)
    q, y = sens.purity_curve()
    flow = np.interp(-94.5, -y[3:], q[3:])
    assert 1 - flow / 2.06 == pytest.approx(0.047, abs=0.002)
    assert y.max() < 95.9
