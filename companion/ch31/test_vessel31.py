"""Each relation of chapter 31 against a second route."""
import math
import random

import numpy as np
import pytest
from scipy.integrate import quad, solve_bvp

from ch31 import vessel31 as v


def test_hoop_by_adding_pressure_on_half_a_ring():
    P, D, t = 1.0, 900.0, 6.0
    force = quad(lambda a: P * D / 2 * math.sin(a), 0, math.pi)[0]
    assert v.hoop(P, D, t) == pytest.approx(force / (2 * t))
    assert v.axial(P, D, t) == pytest.approx(P * math.pi * D ** 2 / 4 / (math.pi * D * t))


def test_head_radii_and_equilibrium():
    a, b, P, t = 450., 225., 1., 6.
    z = lambda r: b * math.sqrt(1 - (r / a) ** 2)                                     # noqa: E731
    for r in (50., 200., 350., 420.):
        h = .05
        d1, d2 = (z(r + h) - z(r - h)) / 2 / h, (z(r + h) - 2 * z(r) + z(r - h)) / h ** 2
        r1 = (1 + d1 ** 2) ** 1.5 / abs(d2)
        assert v.ellipse_radii(r, a, b)[0] == pytest.approx(r1, rel=1e-3)
        s1, s2 = v.head_stress(P, r, a, b, t)
        sin = abs(d1) / math.sqrt(1 + d1 ** 2)
        assert 2 * math.pi * r * t * s1 * sin == pytest.approx(P * math.pi * r * r, rel=1e-3)
        # radial balance of a meridian strip: d(r s1 cos)/ds = s2 - P r cos/t ... checked by differences
        def n(x):
            d = (z(x + h) - z(x - h)) / 2 / h
            return x * v.head_stress(P, x, a, b, t)[0] / math.sqrt(1 + d * d)
        ds = math.sqrt(1 + d1 ** 2)
        lhs = (n(r + 1) - n(r - 1)) / 2 / ds
        assert lhs == pytest.approx(s2 - P * r * sin / t, rel=2e-2, abs=.5)
    assert v.head_stress(P, 0, a, b, t) == pytest.approx((75., 75.))
    assert v.head_stress(P, a, a, b, t) == pytest.approx((37.5, -75.))


def test_junction_against_the_differential_equation():
    """D w'''' + E t w/R^2 = 0 on both sides solved numerically; also Timoshenko's hemisphere, 1.293."""
    R, t, nu, E = 450., 6., .3, 1.
    k, Db = E * t / R ** 2, E * t ** 3 / 12 / (1 - nu ** 2)
    L = 400.
    free = R ** 2 / t * 1.0                                       # half of the mismatch, P = 1
    f = lambda x, y: np.vstack([y[1], y[2], y[3], -k / Db * y[0]])                   # noqa: E731
    bc = lambda a, b: np.array([a[0] - free, a[2], b[0], b[1]])                      # noqa: E731
    s = solve_bvp(f, bc, np.linspace(0, L, 400), np.zeros((4, 400)), tol=1e-6, max_nodes=20000)
    for x in (0., 10., 30., 60.):
        w, m = s.sol(x)[0], Db * s.sol(x)[2]
        hoop = 1 - w / (R ** 2 / t) + nu * abs(6 * m / t ** 2) / (R / t) * (1 if m else 0)
        got = v.junction(x, R, t)
        assert got[1] == pytest.approx(.5 + abs(6 * m / t ** 2) / (R / t), abs=2e-3)
        assert got[0] == pytest.approx(hoop, abs=2e-3)
    peak = max(v.junction(x, R, t, mismatch=.5)[1] for x in np.linspace(0, 100, 2001))
    assert 2 * peak == pytest.approx(1.293, abs=2e-3)


def test_lame_by_finite_differences():
    P, Ri, Ro, n = 1., 450., 520., 4000
    r = np.linspace(Ri, Ro, n)
    rad = np.array([v.lame(P, Ri, Ro, x) for x in r])
    lhs = np.gradient(rad[:, 0], r)
    assert np.allclose(lhs[2:-2], ((rad[:, 1] - rad[:, 0]) / r)[2:-2], rtol=1e-3)
    assert rad[0, 0] == pytest.approx(-P) and rad[-1, 0] == pytest.approx(0, abs=1e-12)
    # mean hoop stress carries the pressure force
    assert np.trapezoid(rad[:, 1], r) == pytest.approx(P * Ri, rel=1e-6)
    t = v.t_lame(P, Ri, 100.)
    assert v.lame(P, Ri, Ri + t, Ri)[1] == pytest.approx(100.)


@pytest.mark.parametrize("x", [.01, .05, .1, .2, .3, .38])
def test_code_form_is_never_thinner_than_lame(x):
    assert v.t_lame(x, 1, 1) <= v.t_shell(x, 1, 1) < 1.04 * v.t_lame(x, 1, 1)
    assert v.t_sphere_lame(x, 1, 1) <= v.t_sphere(x, 1, 1) < 1.04 * v.t_sphere_lame(x, 1, 1)


def test_the_code_curve_crosses_lame_at_0385():
    """This is where the published rule stops (P <= 0.385 S E, t <= R/2)."""
    a, b = .3, .45
    for _ in range(60):
        m = (a + b) / 2
        a, b = (m, b) if v.t_shell(m, 1, 1) > v.t_lame(m, 1, 1) else (a, m)
    assert a == pytest.approx(.385, abs=5e-4) and v.t_lame(a, 1, 1) == pytest.approx(.5, abs=2e-3)


def test_published_vessel():
    """Livingston and Scavuzzo, figure 9.2 (psi, inch): 1.30, 0.64 and 0.17 in; areas 10.4 and 11.7 in2."""
    assert v.t_shell(700, 30, 16600) == pytest.approx(1.30, abs=.005)
    assert v.t_sphere(700, 30, 16600) == pytest.approx(.64, abs=.006)
    tn = v.t_shell(700, 4, 16600)
    assert tn == pytest.approx(.17, abs=.005)
    assert 8 * 1.3 == pytest.approx(10.4) and 2 * 2.5 * 1.5 * (1.75 - .17) == pytest.approx(11.7, abs=.2)


def test_mawp_inverts_thickness():
    assert v.t_shell(v.mawp_shell(7, 450, 117), 450, 117) == pytest.approx(7)
    assert v.t_head(v.mawp_head(7, 900, 117), 900, 117) == pytest.approx(7)


def test_hole_in_a_plate():
    assert v.hole_hoop(1, 0, 1) == pytest.approx(3)
    assert v.hole_hoop(1, .5, 1) == pytest.approx(2.5) and v.hole_hoop(1, 1, 1) == pytest.approx(2)
    for ratio in (0, .5, 1):
        for k in (2., 50.):
            extra = quad(lambda q: v.hole_hoop(1, ratio, q) - 1, 1, k)[0]
            assert v.carried(k, ratio) == pytest.approx(extra)
    assert v.carried(1e6, .5) == pytest.approx(1, abs=1e-5)


def test_kirsch_by_a_finite_difference_check_of_the_field():
    """The full field: free edge, equilibrium in x and compatibility (harmonic sum of stresses)."""
    def polar(r, q):
        p = 1 / r ** 2
        sr = (1 - p) / 2 + (1 - 4 * p + 3 * p * p) / 2 * math.cos(2 * q)
        st = (1 + p) / 2 - (1 + 3 * p * p) / 2 * math.cos(2 * q)
        tt = -(1 + 2 * p - 3 * p * p) / 2 * math.sin(2 * q)
        return sr, st, tt
    for q in (0., .4, 1.2, math.pi / 2):
        assert polar(1, q)[0] == pytest.approx(0) and polar(1, q)[2] == pytest.approx(0)
        r, h = 1.7, 1e-4
        f = lambda i, a, b: polar(a, b)[i]                                           # noqa: E731
        sr, st, tt = polar(r, q)
        e1 = (f(0, r + h, q) - f(0, r - h, q)) / 2 / h + (f(2, r, q + h) - f(2, r, q - h)) / 2 / h / r \
            + (sr - st) / r
        e2 = (f(2, r + h, q) - f(2, r - h, q)) / 2 / h + (f(1, r, q + h) - f(1, r, q - h)) / 2 / h / r + 2 * tt / r
        assert abs(e1) < 1e-6 and abs(e2) < 1e-6
        g = lambda a, b: f(0, a, b) + f(1, a, b)                                     # noqa: E731
        H = 1e-3
        lap = (g(r + H, q) - 2 * g(r, q) + g(r - H, q)) / H ** 2 + (g(r + H, q) - g(r - H, q)) / 2 / H / r \
            + (g(r, q + H) - 2 * g(r, q) + g(r, q - H)) / H ** 2 / r ** 2
        assert abs(lap) < 1e-5
    assert polar(2, math.pi / 2)[1] == pytest.approx(v.hole_hoop(1, 0, 2))
    assert polar(2, 0)[1] == pytest.approx(v.hole_hoop(0, 1, 2))


def test_area_by_hand():
    """60.0 mm opening, no corrosion, same steel: need 60 x 5/0.994; shell 60 x (8 - 5.03)."""
    r = v.reinforcement(1, 500, 100, 8, 72, 6, 100, 0)
    tr = 500 / 99.4
    assert r["need"] == pytest.approx(60 * tr)
    assert r["shell"] == pytest.approx(60 * (8 - tr))
    assert r["nozzle"] == pytest.approx(5 * 6 * (6 - 30 / 99.4))


def test_life_curve():
    assert v.life(90, gamma=1) == pytest.approx(2e6)
    assert v.life(66.313, gamma=1) == pytest.approx(5e6, rel=1e-3)
    assert v.life(36.5, gamma=1) == pytest.approx(1e8, rel=.02)       # source prints 36 MPa as the limit
    assert v.life(36, gamma=1) == math.inf
    assert v.life(100) / v.life(200) == pytest.approx(8)


def test_life_from_crack_growth():
    """Grow a crack step by step, da/dN = C (Y ds sqrt(pi a))^3: life falls with the third power of ds."""
    def grow(ds, a=.5, n=0, C=5.21e-13):
        while a < 8:
            step = 50
            a += C * (ds * math.sqrt(math.pi * a)) ** 3 * step
            n += step
        return n
    assert grow(200) / grow(300) == pytest.approx(1.5 ** 3, rel=.01)


def test_miner_in_random_order():
    hist = [(3000, .5), (40, 1.0)]
    f = 110.
    one = [1 / v.life(f * dp) for n, dp in hist for _ in range(n)]
    random.Random(1).shuffle(one)
    assert sum(one) == pytest.approx(v.damage(hist, f))


def test_axial_stress_by_summing_round_the_ring():
    W, M, D, t = 2e4, 1.2e7, 900., 9.
    n = 3600
    top = [v.axial(.5, D, t) - W / (math.pi * D * t) + 4 * M / (math.pi * D ** 2 * t) * math.sin(2 * math.pi * i / n)
           for i in range(n)]
    back = sum(s * D / 2 * math.sin(2 * math.pi * i / n) for i, s in enumerate(top)) * math.pi * D * t / n
    assert back == pytest.approx(M, rel=1e-6)
    assert max(top) == pytest.approx(v.shell_axial(.5, W, M, D, t)[0])


def test_flat_plate_by_adding_moments_on_a_diameter():
    """Half of a round plate on a free support: support force on the edge minus pressure, about the diameter."""
    P, R, t = 1., 300., 40.
    down = quad(lambda x: P * 2 * math.sqrt(R * R - x * x) * x, 0, R)[0]
    line = P * math.pi * R * R / (2 * math.pi * R)                   # support force per length of the edge
    up = quad(lambda a: line * R * math.sin(a) * R, 0, math.pi)[0]
    assert 6 * (up - down) / (2 * R) / t ** 2 == pytest.approx(P * (R / t) ** 2)
    assert v.flat_plate(P, R, P * (R / t) ** 2) == pytest.approx(t)


def test_head_area_by_strips():
    a, b, n = 300., 150., 200001
    q = np.linspace(0, math.pi / 2, n)
    r, z = a * np.sin(q), b * np.cos(q)
    ds = np.hypot(np.diff(r), np.diff(z))
    assert v.head_area(600.) == pytest.approx(float(np.sum(math.pi * (r[1:] + r[:-1]) * ds)), rel=1e-6)
    assert v.head_area(1.) == pytest.approx(1.084, abs=5e-4)


def test_seam_factor_and_offset():
    assert v.seam_factor(.5, 600, 7, 3) == pytest.approx(v.oval_factor(.5, 600, 7, 3))
    assert v.offset_factor(1, 7) == pytest.approx(1 + 3 / 7)
    assert v.seam_factor(.5, 600, 7, offset=1) == pytest.approx(v.offset_factor(1, 7))
    # peaked seam, stiff strip: force F = s t at the distance w, stress by adding fibres over the wall
    s, t, w = 20., 7., .8
    y = np.linspace(-t / 2, t / 2, 20001)
    bend = s * t * w * (t / 2) / np.trapezoid(y * y, y)
    assert v.seam_factor(.5, 600, t, peak=w) == pytest.approx(1 + bend / s, rel=1e-6)


def test_anchor_pull_by_adding_bolts():
    """Eight bolts, pull proportional to the distance from the axis of bending."""
    pull = v.anchor_pull(4000., 0., 8, .7)
    q = [2 * math.pi * i / 8 for i in range(8)]
    assert sum(pull * math.cos(a) * .35 * math.cos(a) for a in q) == pytest.approx(4000.)


def test_relief_against_a_scan_of_the_nozzle_flow():
    P1, T, k, M, R = 1.2e6, 313., 1.4, .028964, 8.314462618
    best = max(P1 * math.sqrt(2 * k / (k - 1) * M / R / T * (x ** (2 / k) - x ** ((k + 1) / k)))
               for x in np.linspace(.3, .9, 60001))
    assert v.relief_area(1., P1, T, 1.) == pytest.approx(1 / best, rel=1e-6)


def test_quake_ratio_by_hand():
    """Worked by hand from the displayed relation: 0.4 x 2.5 x (2/3) Fa Ss x 1.5/Rp, and its two limits."""
    assert v.quake_ratio(1.13, 1.05, 2.5) == pytest.approx(.4746, abs=5e-4)
    assert v.quake_ratio(.62, 1.3, 1.25) == pytest.approx(.6448, abs=5e-4)
    assert v.quake_ratio(1.5, 1, 10) == pytest.approx(.3 * 1.5)
    assert v.quake_ratio(1.5, 1, .5) == pytest.approx(1.6 * 1.5)


def test_published_design_agrees_with_this_chapter():
    """companion/design/vessel.py publishes the values that the other chapters read."""
    from bookdata import read
    from ch31 import report31 as r
    hist = [(r.PER_YEAR, r.DP), (r.c("upsets_per_year"), r.PD), (1, 1.43 * r.PD)]
    crown, port = 2 * r.mean_range(r.CHOSEN) / r.DP, 2.5 * r.mean_range(r.INSERT) / r.DP
    tc = r.CHOSEN - r.CA
    assert read("design", "vessel_wall_needed") == pytest.approx(v.t_shell(r.PD, r.RC, r.SE), abs=6e-4)
    assert read("design", "vessel_mawp_shell") == pytest.approx(10 * v.mawp_shell(tc, r.RC, r.SE), abs=.06)
    assert read("design", "vessel_pressure_range") == pytest.approx(10 * r.DP, abs=6e-4)
    assert read("design", "vessel_hoop_range") == pytest.approx(r.mean_range(r.CHOSEN), abs=6e-3)
    assert read("design", "vessel_cycles_design") == pytest.approx(r.N_LIFE, rel=1e-6)
    assert read("design", "vessel_life_crown") == pytest.approx(1 / v.damage(hist, crown), abs=.6)
    assert read("design", "vessel_life_port") == pytest.approx(1 / v.damage(hist, port), abs=.6)
    herat = [(r.PER_YEAR, r.DP_HERAT)] + hist[1:]
    assert read("design", "vessel_life_crown_herat") == pytest.approx(1 / v.damage(herat, crown), abs=.15)
    jun = max(v.junction(x / 2, r.RC, tc)[1] for x in range(300))
    girth = jun + .5 * (v.offset_factor(r.OFFSET, tc) - 1)
    closing = 1 / v.damage(hist, girth * r.mean_range(r.CHOSEN) / r.DP, cat=r.CAT_CLOSING)
    assert read("design", "vessel_life_closing") == pytest.approx(closing, abs=.6)
    W = read("design", "vessel_mass_operating") * r.constant("standard_gravity")
    for a, pull in ((r.c("quake_acceleration"), read("design", "vessel_anchor_pull")),
                    (r.c("ss_herat"), read("design", "vessel_anchor_pull_herat"))):
        M = a * W * read("design", "vessel_centre_height") / 1000
        assert pull == pytest.approx(v.anchor_pull(M, W, r.BOLTS, r.CIRCLE) / 1000, abs=6e-3)
