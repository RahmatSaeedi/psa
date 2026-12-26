"""Tests of chapter 16. The simulator itself is tested in companion/psa/test_psa.py."""
import math

import numpy as np
import pytest

from bookdata import read
from ch16 import column16 as c16
from ch16 import exact16, faults16, pencil16
from psa.parameters import AIR


def test_pencil_step_is_the_step_of_the_simulator():
    r, c = pencil16.step(), pencil16.by_column()
    assert c.c[:2, 0] == pytest.approx(r["c1"], rel=1e-9)
    assert c.q[:2, 0] == pytest.approx(r["q1"], rel=1e-9)
    assert c.J[0] == pytest.approx(r["J"], rel=1e-6)
    assert c.T[0] == pytest.approx(r["T1"], abs=1e-7)


def test_pencil_step_closes_the_balance_of_nitrogen():
    r = pencil16.step()
    held = r["eps"] * r["c1"][0] + r["rho"] * r["q1"][0]
    assert held == pytest.approx(pencil16.DT / r["dz"] * c16.FLOW * pencil16.Y_AIR[0], rel=1e-12)


def test_exact_front_satisfies_both_balances():
    """dC/dX = Q - C and dQ/dS = C - Q, where Q(X, S) is the loading: P(M > N) of the same numbers."""
    X, S, h = 6.0, 5.0, 1e-4
    C = exact16.exact
    dX = (C(X + h, S) - C(X - h, S)) / (2 * h)
    Q = C(X, S) + dX
    dS = (C(X, S + h) + (C(X + h, S + h) - C(X - h, S + h)) / (2 * h)
          - C(X, S - h) - (C(X + h, S - h) - C(X - h, S - h)) / (2 * h)) / (2 * h)
    assert dS == pytest.approx(C(X, S) - Q, abs=1e-5)
    assert C(0, S) == pytest.approx(1.0) and C(X, 0) == 0


def test_exact_front_by_following_molecules():
    """Each molecule stops N times (Poisson, mean X); each stop lasts an exponential time of mean 1."""
    rng, X, S = np.random.default_rng(1), 6.0, 7.0
    stops = rng.poisson(X, 40000)
    waited = np.where(stops > 0, rng.gamma(np.maximum(stops, 1)), 0.0)
    assert (waited <= S).mean() == pytest.approx(exact16.exact(X, S), abs=0.01)


def test_hand_value_of_the_exact_front():
    assert exact16.exact(2, 3) == pytest.approx(0.753, abs=5e-4)


def test_simulator_reaches_the_exact_front():
    e = [exact16.error(n) for n in (8, 16)]
    assert e[1] < 0.02 and e[1] < 0.6 * e[0]


def test_with_the_assumptions_of_chapter_12_the_time_of_chapter_12():
    _, s, b = c16.LADDER[0]
    t = c16.time_of(c16.run(s, b, cells=60))
    assert t == pytest.approx(read("ch12", "column_breakthrough_time"), abs=0.15)


def test_heat_makes_the_time_shorter_and_the_rise_is_that_of_the_balance():
    from ch12 import bed_heat
    o = c16.run(cells=30, t_end=30)
    assert 23.5 < c16.time_of(o) < 25.0
    assert o.column.T.max() - c16.T0 == pytest.approx(bed_heat.hand_rise()[0], abs=1.0)


def test_steepest_slope_keeps_the_fraction_positive():
    """The face value times the share that leaves is never more than the cell holds."""
    y = np.linspace(0.01, 1, 50)
    for nu in np.linspace(0.01, 1, 50):
        half = min((1 - nu) / nu, 1)
        assert ((y + y * half) * nu <= y + 1e-12).all()


@pytest.mark.parametrize("name,sees", [("none", None), ("sign of the heat reversed", "warming"),
                                       ("rate k twice too large", "exact")])
def test_the_fault_is_seen_by_one_test_only(name, sees):
    r = faults16.battery(dict(faults16.FAULTS)[name])
    bad = {k for k in faults16.TESTS if r[k] > faults16.ALLOWED[k]}
    assert bad == ({sees} if sees else set())


def test_hand_time_of_the_regenerated_bed():
    dq, t, _ = c16.hand_regenerated()
    c = AIR[0] * c16.P / (8.314462618 * c16.T0)
    assert dq == pytest.approx(0.861, abs=1e-3)
    assert t == pytest.approx((0.39 * c + 631.35 * dq) / (c16.FLOW * AIR[0]), rel=1e-4)
    assert math.isclose(c16.FLOW, 52.70, rel_tol=1e-3)


def test_the_few_lines_printed_in_the_tools_section():
    from psa import Bed, breakthrough
    b = breakthrough(flow=52.7, P=648820, T=296.15, t_end=30,
                     cells=60, bed=Bed(length=1.0))
    assert b.t[b.y_out[0] > 0.01][0] == pytest.approx(24.48, abs=0.05)


def test_hand_rate_is_the_rate_of_the_simulator():
    """k from the two resistances, with the tortuosity outside D_p, against physics.transfer."""
    x = c16.closures()
    k, a = c16.local_rate(0.0, c16.P / (8.314462618 * c16.T0))
    assert 1 / (c16.REAL.pellet_density * a * (x["pore"] + x["film"])) == pytest.approx(k, rel=2e-3)
    eps, rho = 0.5913, 631.35
    assert x["limit"] == pytest.approx(eps / (rho * k * a), rel=2e-3)      # the isotherm drops out


def test_state_behind_the_front_of_the_regenerated_bed():
    """The balance of heat by hand against the simulator, and the time from the nitrogen the bed can still take."""
    p1 = 0.8
    h = c16.hot_state(np.array([p1, 1 - p1, 0.0]) * c16.ATM)
    r = c16.regenerated(200, cells=60)
    assert h["rise"] == pytest.approx(r["plateau"][0], abs=0.4)
    assert h["n2"] == pytest.approx(r["plateau"][1], abs=0.01)
    t = (0.5913 * (h["c"] - r["c1"]) + 631.35 * (h["n2"] - r["q1"])) / (c16.FLOW * AIR[0])
    assert t == pytest.approx(r["t50"], abs=0.8)


def test_which_unfavourable_changes_together_are_earlier_than_second_19():
    kw = dict(c16.CHANGES)
    two, three, coarse = (c16.time_of(c16.run(cells=60, t_end=26, **kw[n])) for n in
                  ("tortuosity 6 and q_max 10 % lower", "tortuosity 6 q_max -10 % flow +5 %",
                   "tortuosity 6 and pellet 2.0 mm"))
    assert two > 19 > three > coarse
