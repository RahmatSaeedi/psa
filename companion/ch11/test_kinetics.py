"""Hand calculations and second routes for Chapter 11. No test writes a file the book prints."""
import math

import numpy as np

from ch11 import kinetics as k


def test_gas_by_hand():
    # sqrt(8 x 8.31446 x 296.15 / (pi x 0.0280134)) = sqrt(223 834)
    assert math.isclose(k.mean_speed(), 473.1, rel_tol=2e-4)
    # 296.15^1.724 = exp(1.724 x 5.69086) = 18 232; x 1.13e-5 cm2/s
    assert math.isclose(k.d_molecular(1), 1.13e-5 * 18232e-4, rel_tol=5e-4)
    # Knudsen value of the thesis (1.44e-5 m2/s at 303 K) has a factor 9/13
    assert math.isclose(k.d_knudsen(303.15) * 9 / 13, 1.44e-5, rel_tol=5e-3)


def test_random_flights_spread_as_diffusion():
    """Free flights with exponential lengths: <x^2> = 2 D t with D = lambda v/3."""
    rng = np.random.default_rng(1)
    n, flights, lam, v = 20000, 200, 1.0, 1.0
    x = np.zeros(n)
    for _ in range(flights):
        x += rng.exponential(lam, n) * rng.uniform(-1, 1, n)
    assert math.isclose(x.var(), 2 * (lam * v / 3) * flights * lam / v, rel_tol=.03)


def test_sphere_series_against_shells():
    d, D = 2.0, 1.0
    t, f = k.sphere(d, 2.5e-4, 1200, 0.0, 1.0, lambda c: c, lambda c: 1 + 0 * c, D=D, cells=200)
    for x in (.02, .1, .2, .3):
        assert abs(np.interp(x, t, f) - k.uptake(x)) < 2e-3


def test_fifteen_from_a_slow_rise():
    """Surface value rises at a constant rate: the mean lags by exactly R^2/15D."""
    n, R = 400, 1.0
    r = np.linspace(0, R, n + 1)
    vol, mid = np.diff(r**3) / 3, (r[1:] + r[:-1]) / 2
    g = r[1:-1] ** 2 / np.diff(mid)
    A = np.zeros((n, n))
    for i, w in enumerate(g):
        A[i, i] += w; A[i, i + 1] -= w; A[i + 1, i + 1] += w; A[i + 1, i] -= w
    A[-1, -1] += R**2 / (R - mid[-1])
    lag = np.linalg.solve(A, vol)                     # A (q_s - q) = vol * rate, rate = 1
    assert math.isclose(np.sum(lag * vol) / vol.sum(), 1 / 15, rel_tol=1e-4)
    # third route: the area above the uptake curve
    x = np.linspace(0, 2, 20001)
    area = np.trapezoid([1 - k.uptake(a, 60) for a in x[::10]], x[::10])
    assert math.isclose(area, 1 / 15, rel_tol=2e-2)


def test_ldf_cycle_against_time_steps():
    y, q, target = 1.3, 0.0, 1.0
    for half in range(40):
        q0 = q
        for _ in range(2000):
            q += y / 2000 * (target - q)
        target = 1.0 - target
    assert math.isclose(abs(q - q0), k.swing_ldf(y), rel_tol=2e-3)


def test_sphere_cycle_against_shells():
    x, c = .03, 0.0                                   # one step of a cyclic sphere, D = R = 1
    n = np.arange(1, 400)
    w, a, q, goal = 6 / (math.pi * n) ** 2, (n * math.pi) ** 2, np.zeros(399), 1.0
    for _ in range(400):
        old = q.copy()
        q = goal + (q - goal) * np.exp(-a * x)
        goal = 1 - goal
    assert math.isclose(abs(np.sum(w * (q - old))), k.swing_exact(x), rel_tol=5e-3)


def test_lag_is_like_dispersion():
    """Molecules that change at random between gas (speed v) and pellet: their spread is
    that of a dispersion coefficient K' v^2/((1+K')^2 k)."""
    rng = np.random.default_rng(2)
    kp, rate, v, total, dt = 3.0, 1.0, 1.0, 60.0, .02
    n = 40000
    gas = rng.random(n) < 1 / (1 + kp)
    x = np.zeros(n)
    for _ in range(int(total / dt)):
        x += v * dt * gas
        u = rng.random(n)
        gas = np.where(gas, u >= rate * kp * dt, u < rate * dt)
    lag = kp * v**2 / ((1 + kp) ** 2 * rate)          # of the balance divided by (1 + K')
    assert math.isclose(x.mean(), v * total / (1 + kp), rel_tol=.02)
    assert math.isclose(x.var(), 2 * lag / (1 + kp) * total, rel_tol=.06)


def test_series_and_pressure_drop_by_hand():
    d = 1e-3
    rate, pore, out = k.rate(d)
    assert math.isclose(1 / rate, pore + out)
    assert math.isclose(pore, k.LAM * 1e-6 / (60 * k.d_effective(k.P_FEED)))
    # 150 x 1.828e-5 x .61^2 x .15/(.39^3 x 1e-6) + 1.75 x 7.632 x .61 x .0225/(.39^3 x 1e-3)
    assert math.isclose(k.ergun(d), 2580 + 3090, rel_tol=2e-3)


def test_step_belongs_to_chapter_9():
    from bookdata import read
    assert math.isclose(k.DQ, read("ch09", "working_capacity_n2_isothermal"), abs_tol=1e-3)


def test_flights_through_a_plane():
    """Mean distance of the last collision from the plane 2/3 lambda, one-way flow c v/4,
    and the exact hard-sphere theory over lambda v/3 is 9 pi/16."""
    rng = np.random.default_rng(3)
    cos, path = np.sqrt(rng.random(200000)), rng.exponential(1.0, 200000)   # crossing: weight cos
    assert math.isclose(np.mean(cos * path), 2 / 3, rel_tol=.01)
    assert math.isclose(np.mean(np.maximum(rng.uniform(-1, 1, 200000), 0)), 1 / 4, rel_tol=.01)
    assert math.isclose(k.d_hard_spheres() / k.d_kinetic(), 9 * math.pi / 16, rel_tol=1e-9)


def test_wall_to_wall_flight_is_four_volume_over_surface():
    """Molecules leaving a cylinder wall at random (cosine law) fly 2 r on average."""
    rng = np.random.default_rng(4)
    n = 400000
    cos, phi = np.sqrt(rng.random(n)), rng.uniform(0, 2 * math.pi, n)       # to the inner normal
    sin = np.sqrt(1 - cos**2)
    across = np.hypot(cos, sin * np.sin(phi))                               # part across the axis
    chord = 2 * cos / across**2                                             # r = 1
    assert math.isclose(chord.mean(), 2.0, rel_tol=.02)


def test_swing_with_film():
    stiff = k.swing_film(2e-3, .3, u=1e9)                                    # film without resistance
    assert math.isclose(stiff, k.swing_exact(.3 * k.d_apparent() / 1e-6), rel_tol=.01)
    d, t = 2e-3, .3                                                         # slow limit: LDF in series
    assert k.swing_film(d, t) < stiff
    assert math.isclose(k.swing_film(d, 10.0), k.swing_ldf(10 * k.rate(d)[0]), rel_tol=.03)


def test_drift_and_local_slope():
    y = np.linspace(.125, .78, 20001)
    dm, dk = k.d_molecular(k.P_FEED), k.d_knudsen()
    f = 1 / (1 / dk + (1 - y) / dm)
    assert math.isclose(f.mean() * (1 / dm + 1 / dk), k.drift_factor(.125, .78), rel_tol=1e-3)
    h = 1e-4
    slope = (k.loading(.8 + h, .2) - k.loading(.8 - h, .2)) / (2 * h)
    assert math.isclose(k.local_storage(.8, .2), k.EPS_P + k.RHO_P * slope / k.conc(1), rel_tol=1e-5)
    assert math.isclose(k.largest_pellet(k.shortest_step(1e-3), 50), 1e-3, rel_tol=1e-9)
