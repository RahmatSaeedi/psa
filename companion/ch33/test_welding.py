"""Second routes for chapter 33: numerical heat flow, diffusion in steps, a bar that yields,
polygons and rays. None of them uses the closed formula that it tests."""
import math
import random

from ch33 import welding as W

K, A = 0.024, 3.1                        # W/(mm K), mm2/s


def test_line_source_by_radial_heat_flow():
    """Half cylinder of 80 mm in shells; all heat starts in the inner shell of 1 mm."""
    n, h, q = 160, .5, 950.0
    rc = K / A
    vol = [math.pi / 2 * ((i + 1)**2 - i**2) * h * h for i in range(n)]
    T = [q / rc / (vol[0] + vol[1]) if i < 2 else 0.0 for i in range(n)]
    dt, t = .2 * h * h / A, 0.0
    while t < 13:
        f = [0.0] + [K * math.pi * i * (T[i - 1] - T[i]) for i in range(1, n)] + [0.0]
        T = [T[i] + dt * (f[i] - f[i + 1]) / (rc * vol[i]) for i in range(n)]
        t += dt
    for i in (0, 10, 20):
        assert math.isclose(T[i], W.line_thick(q, (i + .5) * h, t, K, A), rel_tol=.03, abs_tol=1)


def test_moving_source_behind_the_arc():
    """Puff after puff along the seam, each spreading as a point: T behind the arc = Q/(2 pi k t)."""
    q, v = 2750.0, 2.9
    for t in (4.0, 10.0):
        s, n = 0.0, 400000
        # puff laid u seconds ago lies v(t - u) from the point; u = x^2 removes the singularity
        for j in range(n):
            x = (j + .5) * 60 / n
            u = x * x + 1e-12
            s += (2 * x * 60 / n * 2 * q / (K / A) / (4 * math.pi * A * u)**1.5
                  * math.exp(-(v * (t - u))**2 / (4 * A * u)))
        assert math.isclose(s, W.line_thick(q / v, 0, t, K, A), rel_tol=.01)


def test_published_cooling_time_has_the_form_of_the_theory():
    q, t0 = 1.0, 20.0
    k, rc = W.implied(t0)
    times = [1000 * q / (2 * math.pi * k * (T - t0)) for T in (800, 500)]
    assert math.isclose(times[1] - times[0], W.t85(q, 40, t0, 1, 1)[0], rel_tol=1e-9)
    thin = [(1000 * q / 10)**2 / (4 * math.pi * k * rc * (T - t0)**2) for T in (800, 500)]
    assert math.isclose(thin[1] - thin[0], W.t85(q, 10, t0, 1, 1)[1], rel_tol=1e-9)
    d = W.transition(q, t0)
    assert math.isclose(*W.t85(q, d, t0, 1, 1), rel_tol=1e-9)


def test_peak_radius_by_following_the_temperature():
    k, rc = W.implied()
    r = W.peak_radius(950, 700, rc)
    peak = max(W.line_thick(950, r, i * .01, k, k / rc) for i in range(1, 6000))
    assert math.isclose(peak, 700, rel_tol=1e-4)
    y = W.thin_reach(950, 10, 207)
    peak = max(W.line_thin(950, y, i * .05, 10, .05, .05 / W.RHOC) for i in range(1, 20000))
    assert math.isclose(peak, 207, rel_tol=1e-3)


def test_carbon_equivalents_and_hardness_by_hand():
    assert math.isclose(W.ce(), .20 + 1.10 / 6 + .073 / 5 + .15 / 15, abs_tol=1e-12)
    assert math.isclose(W.cet(), .20 + 1.12 / 10 + .15 / 20 + .05 / 40, abs_tol=1e-12)
    h, m, b, tm, tb = W.hardness(math.sqrt(1))
    assert abs(m - 468.7) < .1 and abs(b - 209.0) < .1
    mid = math.sqrt(tm * tb)                                # half way on the log scale
    assert math.isclose(W.hardness(mid)[0], (m + b) / 2, rel_tol=1e-9)
    assert W.hardness(1)[0] > W.hardness(10)[0] > W.hardness(100)[0] > b - 15


def test_hydrogen_by_steps():
    """Explicit steps: surface at zero, no flow at the depth of 5 mm."""
    L, n, T = 5.0, 50, 125
    D, h = W.diffusivity(T), L / 50
    c, dt = [1.0] * n, .2 * h * h / D
    for _ in range(round(3 * 3600 / dt)):
        f = [2 * D * c[0] / h] + [D * (c[i] - c[i - 1]) / h for i in range(1, n)] + [0.0]
        c = [c[i] + dt / h * (f[i + 1] - f[i]) for i in range(n)]
    assert math.isclose(sum(c) / n, W.left(3 * 3600, L, T), rel_tol=5e-3)


def test_bar_between_walls_step_by_step():
    for dT in (80, 150, 300):
        s = 0.0
        for step in [-1] * dT + [1] * dT:
            s = max(-W.SY, min(W.SY, s + step * W.E * W.ALPHA))
        assert abs(s - W.bar_residual(dT)) < 3


def test_shrinkage_does_not_depend_on_time():
    for t in (20, 200):
        k = .05
        s = sum(W.ALPHA * W.line_thin(950, (i + .5) * .1, t, 10, k, k / W.RHOC) * .1 for i in range(20000)) * 2
        assert math.isclose(s, W.shrink(950, 10), rel_tol=1e-4)


def test_groove_area_by_strips():
    d, n = 20.0, 100000
    single = double = 0.0
    for i in range(n):
        y = (i + .5) * d / n
        single += (2 + 2 * max(0, y - 2) * math.tan(math.pi / 6)) * d / n
        double += (2 + 2 * max(0, abs(y - d / 2) - 1) * math.tan(math.pi / 6)) * d / n
    assert math.isclose(single, W.groove(d, 60, 2, 2), rel_tol=1e-4)
    assert math.isclose(double, W.groove(d, 60, 2, 2, True), rel_tol=1e-4)


def test_ray_through_a_tilted_crack():
    """Points along a vertical ray are asked one by one whether they lie in the gap."""
    rng = random.Random(1)
    for tilt in (5, 10, 30):
        a, inside, n = math.radians(tilt), 0, 200000
        for _ in range(n):
            y = rng.uniform(-2, 2)
            across, along = y * math.sin(a), y * math.cos(a)
            inside += abs(across) < .025 and abs(along) < 1.5
        assert math.isclose(4 * inside / n, W.crack_path(3, .05, tilt), rel_tol=.06)


def test_window_edges_meet_the_limits():
    for t0, lo, hi in W.window(W.RING, .67, .67, 352, 25)[::5]:
        assert W.preheat(W.RING, lo)[1] <= t0 and W.hardness(max(W.t85(lo, 40, t0, .67, .67)))[0] <= 352
        assert max(W.t85(hi, 40, t0, .67, .67)) <= 25


def test_plate_of_finite_thickness_by_steps():
    """Heat spreads through the thickness in explicit steps (no images); along the plate it is a bell curve."""
    k, rc = W.implied(20.0)
    a, q, n = k / rc, 950.0, 60
    for d in (8.0, 10.0, 12.0, 20.0):
        h = d / n
        dt, c, t, seen = .4 * h * h / a, [1 / h] + [0.0] * (n - 1), 0.0, {}
        while 500 not in seen:
            c = [c[i] + .4 * (c[max(i - 1, 0)] - 2 * c[i] + c[min(i + 1, n - 1)]) for i in range(n)]
            t += dt
            T = 20 + q / rc * c[0] / math.sqrt(4 * math.pi * a * t)
            for limit in (800, 500):
                if t > .5 and T < limit:
                    seen.setdefault(limit, t)
        assert math.isclose(seen[500] - seen[800], W.t85_plate(.95, d, 20.0), rel_tol=.01)
    assert W.t85_plate(.95, 10, 20.0) < .85 * max(W.t85(.95, 10, 20.0, 1, 1))      # the larger value is not safe


def test_limits_by_going_back():
    t = W.time_for_hardness(352)
    assert math.isclose(W.hardness(t)[0], 352, abs_tol=1e-6)
    for d, t0, f in ((10, 50, .9), (40, 125, .67), (12, 100, .9)):
        assert math.isclose(max(W.t85(W.h_limit(t, d, t0, f, f), d, t0, f, f)), t, rel_tol=1e-9)


def test_short_time_formula_against_the_series():
    for T in (20, 50, 100, 125):
        assert abs(W.left_short(10800, 5, T) - W.left(10800, 5, T)) < .01


def test_project_seams_agree_with_the_design():
    """The lives printed in the lesson are the published ones, and the weld list gives the same groove."""
    from bookdata import read
    from design.vessel import fatigue, v_groove
    lines = W.project_seams(0.0)
    assert f"{fatigue()['longitudinal seam'][2]:.1f} y" in lines[2]
    assert f"class 71 {read('design', 'vessel_life_closing')} y" in lines[5]
    assert math.isclose(v_groove(8), W.groove(8, 60, 2, 2), rel_tol=1e-9)
    assert max(W.t85(W.small()[2], 8, W.INTERPASS, 1, 1)) < 25
