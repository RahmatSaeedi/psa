import math

from scipy.integrate import solve_ivp

from ch07 import bed as W


def test_constants_match_chapter_nine():
    per_atm = 101325 / (W.R * W.T)
    assert abs(W.B * per_atm - 1.002) < 0.001
    assert abs(W.loading(5 * per_atm) - 1.909) < 0.002


def test_cell_against_a_library_solver():
    """One open cell: many small implicit steps against scipy's Radau."""
    c, q, dt = 0.0, 0.0, 1e-3
    for _ in range(2000):
        c, q = W.solve_cell(20.0, c, q, 4.0 * dt, W.K * dt)

    def f(t, y):
        r = W.K * (W.loading(y[0]) - y[1])
        return [(4.0 * (20.0 - y[0]) - W.RHO * r) / W.EPS, r]
    s = solve_ivp(f, (0, 2), [0, 0], method="Radau", rtol=1e-9, atol=1e-10)
    assert abs(c - s.y[0, -1]) < 2e-3 * s.y[0, -1]
    assert abs(q - s.y[1, -1]) < 2e-3 * s.y[1, -1]


def test_bed_closes_and_front_obeys_the_overall_balance():
    cf = 20.0
    ts = (W.EPS * cf + W.RHO * W.loading(cf)) / (0.04 * cf)
    t, y, *_, err = W.run_bed(40, 1.0, 0.04, cf, 2.0, 900)
    assert abs(err) < 1e-10
    area = ((1 - y[1:] / cf) * 2.0).sum()             # nitrogen that stayed, as a time
    assert abs(area - ts) < 1.0


def test_lossy_form_loses_and_step_refinement_hides_it():
    e = [W.run_equilibrium(30, 1.0, 0.04, 20.0, dt, 200, False)[1] for dt in (5.0, 0.5)]
    assert e[0] > 0.01 and e[1] < e[0] / 4
    assert abs(W.run_equilibrium(30, 1.0, 0.04, 20.0, 5.0, 200, True)[1]) < 1e-12


def test_explicit_limit_of_the_fast_exchange():
    H = W.QM * W.B
    rate = W.K * (1 + W.RHO * H / W.EPS)
    for factor, grows in ((1.9, False), (2.1, True)):
        x, dt = 1.0, factor / rate
        c, q = 20.0, 0.0
        for _ in range(100):
            r = W.K * (H * c - q)
            c, q = c - W.RHO * r * dt / W.EPS, q + r * dt
        x = abs(H * c - q) / (H * 20)
        assert (x > 1) == grows
        assert math.isclose(W.EPS * c + W.RHO * q, W.EPS * 20, rel_tol=1e-6)
