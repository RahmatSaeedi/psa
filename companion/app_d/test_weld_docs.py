"""Hand calculations and second routes for appendix D."""
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import weld_docs as W  # noqa: E402


def test_stress_by_force_balance():
    p, D, t, L = 1.0, 1000.0, 8.0, 1.0
    assert math.isclose(W.hoop(10, D, t), p * D * L / (2 * t * L))
    assert math.isclose(W.axial(10, D, t), p * math.pi * D ** 2 / 4 / (math.pi * D * t))


def test_wall_fulfils_its_own_balance():
    t = W.wall(10, 602, 138, .85, .5)                   # mean diameter gives the term 0.5 P
    assert math.isclose(1.0 * (602 + t) / (2 * t), 138 * .85)


def test_same_wall_and_stress_as_the_design():
    """companion/ch31 calculates them with its own functions."""
    assert math.isclose(W.wall(10, 602, 138, .85), W.v31.t_shell(1.0, 301, 138 * .85))
    assert abs(W.wall(W.PS, W.D + 2 * W.CA, W.S, W.E) - W.read("design", "vessel_wall_needed")) < 1e-3
    bend, _ = W.near_head(10, 40, 304, 8)
    assert math.isclose(bend + 19, W.v31.junction(40, 304, 8)[1] * 38, rel_tol=1e-9)


def test_same_cooling_time_as_chapter_33():
    for q, d, T in ((.7, 8, 20), (.95, 8, 136), (1.0, 30, 50)):
        assert math.isclose(W.t85(q, d, T), max(W.w33.t85(q, d, T, .9, .9)))


def test_shortest_bead_does_not_depend_on_the_current():
    def length(i):
        v = W.ETA * 60 * 23 * i / (1000 * .946)
        return v * 68 * 126 / i / 60
    assert math.isclose(length(90), length(140))


def test_thickness_range():
    assert W.thickness_range(3, 1) == pytest.approx((3, 3.3)) and W.thickness_range(8, 4) == (3.2, 16)


def test_wave_is_perpendicular_to_the_groove_wall():
    """Follow the wave: probe, far face, flaw at depth 4; the wall leans 30 degrees."""
    x = W.skip(8, 4, 60)
    down = 8 * math.tan(math.radians(60))
    step = (-(x - down), 4)                             # after the reflection
    wall = (math.sin(math.radians(30)), math.cos(math.radians(30)))
    assert abs(step[0] * wall[0] + step[1] * wall[1]) < 1e-9


def test_interpass_limit_gives_the_limit():
    for Q in (.883, .946):
        T = W.interpass_limit(Q, 8)
        assert abs(W.t85(Q, 8, T, 1, 1) - W.T85_MAX) < .01
    assert W.interpass_limit(.946, 8) < W.interpass_limit(.883, 8)
    assert W.t85(.946, 8, W.T_PASS, 1, 1) < W.T85_MAX


def test_finite_plate_reaches_both_limits_and_is_faster_between_them():
    for d in (3, 25):
        assert math.isclose(W.t85_full(.6912, d), W.t85(.6912, d), rel_tol=2e-3)
    assert W.t85_full(.6912, 8) < W.t85(.6912, 8)


def test_finite_plate_by_heat_conduction_across_the_thickness():
    """Second route: cosine series over the thickness instead of mirror sources."""
    k, rc = W.w33.implied(20)
    a, d, H = k / rc, 8.0, 691.2

    def rise(s):
        waves = 1 + 2 * sum(math.exp(-(n * math.pi / d) ** 2 * a * s) for n in range(1, 200))
        return H / (d * math.sqrt(4 * math.pi * k * rc * s)) * waves
    for s in (1.0, 5.0, 20.0):
        assert math.isclose(rise(s), W.w33.line_plate(H, s, d, k, a), rel_tol=1e-9)


def test_groove_by_strips():
    n, s = 20000, 0.0
    for i in range(n):
        y = 8 * (i + .5) / n
        s += (2 + max(0, y - 2) * 2 * math.tan(math.radians(30))) * 8 / n
    assert math.isclose(W.groove_area(8, 2, 2, 60), s, rel_tol=1e-6)


def test_cap_by_strips():
    n = 20000
    s = sum(1.5 * (1 - (2 * (i + .5) / n - 1) ** 2) * 9 / n for i in range(n))
    assert math.isclose(W.cap_area(9, 1.5), s, rel_tol=1e-6)


def test_bead_from_burnt_electrode():
    """Data-sheet row of 3.2 x 350: 68 s and 1.24 kg/h at 126 A: metal of one electrode over its bead length."""
    grams = 1.24 / 3600 * 68 * 1000
    length = 150 * 68 / 60
    assert math.isclose(W.bead_area(3.2, 126, 150), grams / 7.85 * 1000 / length, rel_tol=1e-6)


def test_heat_input_by_hand():
    assert math.isclose(W.arc_energy(24, 90, 150), 24 * 90 / 2.5 / 1000)


def test_cooling_time_from_two_temperatures():
    """Thin plate: solve T(t) for 800 and 500 numerically."""
    Q, d, k = .7, 8.0, 4300e5 * .98 * .9
    T = lambda s: 20 + math.sqrt(k / s) * Q / d                 # noqa: E731

    def when(target):
        lo, hi = 1e-3, 1e4
        for _ in range(200):
            m = (lo * hi) ** .5
            lo, hi = (m, hi) if T(m) > target else (lo, m)
        return lo
    assert math.isclose(when(500) - when(800), W.t85(Q, d), rel_tol=1e-6)


def test_thin_solution_conserves_heat():
    a, s, n = 6e-6, 10.0, 40000
    half = 20 * math.sqrt(a * s)
    y = [(-1 + (i + .5) * 2 / n) * half for i in range(n)]
    total = sum(math.exp(-x * x / (4 * a * s)) for x in y) * 2 * half / n / math.sqrt(4 * math.pi * a * s)
    assert math.isclose(total, 1, rel_tol=1e-6)


def test_transition_is_where_both_agree():
    d = W.transition(.7)
    assert math.isclose(W.t85(.7, d * .9999), W.t85(.7, d * 1.0001), rel_tol=1e-3)


def test_fitted_constants_have_the_size_of_the_physical_ones():
    k3, k2 = W.physical_constants()
    assert .6 < k3 / 6700 < 1.4 and .8 < k2 / 4300 < 1.2


def test_carbon_equivalent_by_hand():
    assert math.isclose(W.carbon_equivalent(W.CERTIFICATE), W.w33.ce())


def test_bend_strain_from_arc_lengths():
    r = 16.0
    assert math.isclose(W.bend_strain(8, 32), ((r + 8) - (r + 4)) / (r + 4))


@pytest.mark.parametrize("tilt", [1, 5, 10, 30])
def test_flaw_path_by_ray(tilt):
    """March along the beam through a tilted rectangle."""
    w, h, a, ds = .02, 2.0, math.radians(tilt), 1e-5
    best = 0
    for shift in [i * .1 for i in range(-10, 11)]:
        inside = 0
        for i in range(-110000, 110000, 50):
            s = i * ds
            x, y = shift * w, s
            u, v = x * math.cos(a) + y * math.sin(a), -x * math.sin(a) + y * math.cos(a)
            inside += abs(u) <= w / 2 and abs(v) <= h / 2
        best = max(best, inside * 50 * ds)
    assert math.isclose(best, W.flaw_path(w, h, tilt), rel_tol=.02)


def test_excavation_by_strips():
    n = 20000
    s = sum((4 + 2 * math.tan(math.radians(30)) * 7 * (i + .5) / n) * 7 / n for i in range(n))
    assert math.isclose(W.excavation(7, 4, 30)[0], s, rel_tol=1e-6)


def test_life_of_the_closing_seam():
    """Formula of the text, by hand, against the design (which adds the rare loads)."""
    stress, cycles, years = W.seam_life(71)
    by_hand = 5e6 * .4 ** (5 / 3) * (71 / 1.35 / stress) ** 5
    assert math.isclose(cycles, by_hand, rel_tol=1e-9)
    assert abs(years - W.read("design", "vessel_life_closing")) < 1
    assert math.isclose(cycles / W.seam_life(90)[1], (71 / 90) ** 5, rel_tol=1e-9)
    assert W.seam_life(36)[2] < 10 < years              # only an unfused root is below the design life
    in_herat = W.d31.fatigue(W.read("design", "vessel_pressure_range_herat") / 10)["closing seam C2 (class 71)"][2]
    assert abs(W.seam_life(71, W.herat())[2] - in_herat) < 1


def test_figures_show_the_calculated_numbers():
    """The labels of the drawings are typed; they must follow the program."""
    def tex(name):
        with open(os.path.join(W.HERE, "..", "..", "diagrams", f"app-d-{name}.tex"), encoding="utf-8") as fh:
            return fh.read().translate(str.maketrans("۰۱۲۳۴۵۶۷۸۹٫", "0123456789."))
    t, q = W.WALL, W.heat(W.PASSES[0])
    inside, outside = W.excavation(3, 4, 30), W.excavation(7, 4, 30)
    corner = W.ETA * W.arc_energy(23, 130, 120) / W.heat(W.PASSES[3])
    for name, labels in {
            "map": (f"{W.hoop(W.PS, W.D, t):.1f}", f"{W.axial(W.PS, W.D, t):.2f}", f"D={W.D:.0f}"),
            "cooling": (f"{W.t85(q, W.PIECE):.0f} ثانیه", f"{W.t85(q, t):.1f} ثانیه"),
            "transition": (f"(3,{W.t85(q, 3):.1f})", f"(8,{W.t85(q, 8):.1f})", f"cs:{W.transition(q):.1f},0"),
            "window": (f"{corner:.2f}",),
            "groove": (f"t_w={t:.0f}", f"g={W.GROOVE['gap']:.0f}", f"h_r={W.GROOVE['land']:.0f}", f"theta={W.GROOVE['angle']:.0f}"),
            "xray": (f"x_p={W.skip(t, 4, 60):.1f}", f"{W.flaw_path(W.GAP_W, W.GAP_H, 30):.2f}"),
            "repair": tuple(f"{x:.1f}" for x in inside + outside)}.items():
        text = tex(name)
        for label in labels:
            assert label in text, (name, label)
