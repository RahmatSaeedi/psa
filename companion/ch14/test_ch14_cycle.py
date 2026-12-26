"""Hand calculations and second routes for chapter 14."""
import math

import numpy as np
import pytest

from ch14 import cycle_lessons as c
from ch14 import stage_model as sm

ISO = sm.lilsx()


def test_hold_by_hand():
    # b_N = 6.6988e-7/kPa x 14769 x 100 = 0.98935 1/bar (chapter 9: exp(9.6003) = 14769)
    assert math.isclose(ISO.b_n, 0.98935, rel_tol=2e-4)
    # voids: (0.39 + 0.61 x 0.33) / 630 m3/kg at 1 bar and 296.15 K
    assert math.isclose(ISO.void, 0.5913 / 630 * 1e5 / (8.31446 * 296.15), rel_tol=1e-4)
    tot, n = ISO.hold(0.78, 6.0)
    x, z = 0.98923 * 4.68, 0.087657 * 1.32
    assert math.isclose(n, 0.0381172 * 4.68 + 2.29 * x / (1 + x + z), rel_tol=1e-4)
    assert math.isclose(tot - n, 0.0381172 * 1.32 + 2.29 * z / (1 + x + z), rel_tol=1e-4)


@pytest.mark.parametrize("iso", [ISO, sm.Linear(0.43, 0.07)])
def test_slopes_against_differences(iso):
    y, P, h = np.array([0.3]), 2.7, 1e-6
    hy, hP, gy, gP = iso.slopes(y, P)
    up, dn = iso.hold(y + h, P), iso.hold(y - h, P)
    Up, Dn = iso.hold(y, P + h), iso.hold(y, P - h)
    for got, a, b in ((hy, up[0], dn[0]), (gy, up[1], dn[1]), (hP, Up[0], Dn[0]), (gP, Up[1], Dn[1])):
        assert np.allclose(got, (a - b) / 2 / h, rtol=1e-5)


def test_blowdown_against_exact_formula():
    a_n, a_l = 0.40, 0.12
    y = c.blowdown(sm.Linear(a_n, a_l), 0.5, 5, 1)[0]
    assert math.isclose(y, c.blowdown_linear(0.3, 0.5, 5), rel_tol=1e-6)


def test_blowdown_against_small_portions():
    """Second route: let 20 000 small portions of gas out and find the new state each time."""
    y, P = 0.78, 6.0
    tot, n = ISO.hold(y, P)
    portion = c.blowdown(ISO, 0.78, 6, 1)[1] / 20000
    for _ in range(20000):
        tot, n = tot - portion, n - portion * y
        hy, hP, gy, gP = ISO.slopes(y, P)                    # Newton step on (tot, n)
        e = ISO.hold(y, P)
        a, b = tot - e[0], n - e[1]
        det = hy * gP - hP * gy
        y, P = y + (a * gP - hP * b) / det, P + (hy * b - a * gy) / det
    assert math.isclose(P, 1.0, abs_tol=2e-3)
    assert math.isclose(y, c.blowdown(ISO, 0.78, 6, 1)[0], abs_tol=1e-3)


def test_ideal_cycle_formula_is_its_own_balance():
    for beta in (0.05, 0.3):
        d = c.ideal(1.0, beta, 7.0, 1.0)
        assert math.isclose(d["recovery"], d["formula"], rel_tol=1e-12)
    # nothing is left at a ratio of 1 / (light gas in air)
    assert abs(c.ideal(1.0, 0.1, 1 / c.AIR_L, 1.0)["net"]) < 1e-12


def test_stages_approach_the_ideal_cycle():
    """Straight isotherms, complete purge, filling with product. The stages spread the front, so a
    coarse bed differs from the formula; four times as many stages must leave well under half the gap."""
    lin, d = sm.Linear(0.432, 0.073), c.ideal(0.432, 0.073, 6.0, 1.0)
    gap = []
    for N in (10, 40):
        r = sm.run(lin, d["feed"], d["purge"], 6, 1, N=N, cycles=60, product_fill=True, start="light")
        gap.append([float(r["y_eff"][0, 0]), float(r["effluent"][0, 0]) - d["effluent"],
                    float(r["net"][0, 0]) - d["net"], float(r["recovery"][0, 0]) - d["recovery"]])
    for coarse, fine in zip(*gap):
        assert 0 < fine < 0.4 * coarse


def test_trace_purge_of_the_curved_isotherm():
    # slope of the nitrogen held at y = 0 and 1 bar, by hand: 0.0381 + 2.29 x 0.98935 / 1.08766
    assert math.isclose(c.trace_purge(ISO, 1.0), 2.1211, abs_tol=1e-3)


def test_moles_are_conserved():
    r = sm.run(ISO, 0.4, 0.1, 6, 1, N=12, cycles=200)
    i, o = (float(x[0, 0]) for x in (r["air"] + r["purge"], r["effluent"] + r["waste"]))
    assert math.isclose(i, o, rel_tol=5e-4)
    n_in = float((r["air"] * sm.AIR_N + r["purge"] * r["y_eff"])[0, 0])
    n_out = float((r["effluent"] * r["y_eff"] + r["waste"] * r["y_waste"])[0, 0])
    assert math.isclose(n_in, n_out, rel_tol=2e-3)


def test_closed_purge_never_reaches_93_percent():
    r = sm.run(ISO, [0.01, 0.1, 0.4], 0.0, 6, 1, N=15, cycles=60)
    assert float(r["purity"].max()) < 0.75


def test_two_starts_one_steady_state():
    a = sm.run(ISO, 0.4, 0.15, 6, 1, N=15, cycles=80, start="light")
    b = sm.run(ISO, 0.4, 0.15, 6, 1, N=15, cycles=80, start="air")
    assert math.isclose(float(a["purity"][0, 0]), float(b["purity"][0, 0]), abs_tol=1e-5)


@pytest.mark.parametrize("fixed", [0.0, 6.4])
def test_best_time_by_search(fixed):
    loss = 0.47
    grid = np.linspace(0.05, 12, 40000)
    best = grid[np.argmax((np.tanh(grid / 2) - loss) / (grid + fixed))]
    assert math.isclose(best, c.best_time(loss, fixed), abs_tol=1e-3)


def test_share_used_against_repeated_steps():
    """Second route for tanh(x/2): follow one pellet through many equal steps."""
    x, f = 1.7, 0.0
    for _ in range(60):
        top = 1 - (1 - f) * math.exp(-x)
        f = top * math.exp(-x)
    assert math.isclose(top - f, c.used(x), rel_tol=1e-9)
    # exact sphere: close to the linear form for long steps (chapter 11), above it for short ones
    assert c.used_exact(0.01, 1.0) > 2 * c.used(15 * 0.01)
    assert math.isclose(c.used_exact(1.0, 1.0), 1.0, abs_tol=1e-3)


def test_pair_of_beds_reaches_the_same_steady_state():
    one = sm.run(ISO, 0.4, 0.15, 6, 1, N=12, cycles=120, tol=1e-9)
    for start in ("light", "air"):
        two = sm.pair(ISO, 0.4, 0.15, 6, 1, N=12, cycles=40, start=start)
        assert math.isclose(float(two[-1]["purity"][0, 0]), float(one["purity"][0, 0]), abs_tol=1e-6)
        assert np.allclose(two[-1]["y"], one["y"], atol=1e-5)
