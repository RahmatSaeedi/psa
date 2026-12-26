"""Appendix C: each relation against a hand value or a second route."""
import math

import pytest

from companion.app_c import vessel_c as c

R, d, v = c.R, c.d, c.v


def test_sizes_are_those_of_the_project():
    assert (c.D, c.T, d.LENGTH) == pytest.approx((600, 8, 1500))
    assert R["blank"] == pytest.approx(math.pi * 608)
    assert (R["mass"]["steel"], R["mass"]["total"], R["mass"]["test"]) == pytest.approx((372, 761, 852), abs=0.6)
    assert R["volume"] == pytest.approx(0.4807, abs=1e-4)


def test_head_vertical_balance():
    # hoop force over half a meridian balances the pressure on half the ellipse
    n, total, a, b = 200000, 0.0, 304.0, 152.0
    for i in range(n):
        u = (i + 0.5) / n * math.pi / 2
        x, ds = a * math.sin(u), math.hypot(a * math.cos(u), b * math.sin(u)) * math.pi / 2 / n
        total += v.head_stress(1.0, x, a, b, 8)[1] * 8 * ds
    assert total == pytest.approx(math.pi * a * b / 4, rel=1e-4)


def test_head_area_by_integration():
    n, area = 200000, 0.0
    for i in range(n):
        a = (i + 0.5) / n * math.pi / 2
        area += 2 * math.pi * math.sin(a) * math.hypot(math.cos(a), 0.5 * math.sin(a)) * math.pi / 2 / n
    assert area / math.pi == pytest.approx(c.head_area_factor(2), rel=1e-6)
    assert c.head_area_factor(1.000001) == pytest.approx(2, rel=1e-4)       # half a sphere


def test_bending_near_head_same_as_chapter_31():
    r, t = 304.0, 8.0
    for x in (0, 10, 40, 100):
        ours = c.bending_near_head(x, r, t)[0] / (1.0 * r / t)
        assert ours == pytest.approx(v.junction(x, r, t)[1] - 0.5, rel=1e-9, abs=1e-12)


def test_bending_near_head_by_differences():
    """Second route: K w'''' + (E t/R^2) w = 0 solved on a grid; the two halves of the joint share the free
    difference of growth 2 P R^2/(E t), so w(0) is half of it and the moment there is zero."""
    np = pytest.importorskip("numpy")
    r, t, young, nu = 304.0, 8.0, 2.1e5, 0.3
    stiff, bed = young * t**3 / 12 / (1 - nu**2), young * t / r**2
    n, h = 801, 0.5
    a, b = np.zeros((n, n)), np.zeros(n)
    for i in range(2, n - 2):
        a[i, i - 2:i + 3] = stiff / h**4 * np.array([1, -4, 6, -4, 1])
        a[i, i] += bed
    a[0, 0], b[0] = 1, -r**2 / (young * t)
    a[1, :4] = [2, -5, 4, -1]                              # second derivative at the joint = 0
    a[-1, -1] = a[-2, -2] = 1
    w = np.linalg.solve(a, b)
    i = 80                                                 # x = 40 mm, the girth seam
    bend = 6 * stiff * abs(w[i - 1] - 2 * w[i] + w[i + 1]) / h**2 / t**2
    assert bend == pytest.approx(R["near"], rel=0.01)


def test_girth_seam_above_mean_hoop():
    assert R["hoop"] / R["axial"] == pytest.approx(2)
    assert R["axial"] + R["near"] > R["hoop"]              # the point of lesson g


def test_offset():
    assert R["e"] == pytest.approx(4.0, abs=0.01)
    # moment balance written out: N e shared by two sides, W = t^2/6
    n = R["axial"] * 8
    assert c.offset_bending(R["e"], 8, R["axial"]) == pytest.approx(n * R["e"] / 2 / (64 / 6))
    assert c.girth_life(1, 90)[1] == pytest.approx(R["fat"]["girth seams"][2], rel=1e-9)
    assert c.girth_life(R["e"], 71)[1] > d.YEARS > c.girth_life(R["e"], 36)[1]
    assert c.girth_life(1, 71)[1] == pytest.approx(R["fat"][c.CLOSING][2], rel=1e-9)


def test_factors_by_hand():
    """The printed relations of the box on K, written out again."""
    q, t = 1 / 2.4265**2, 7.0
    near = (2 + q + 3 * q * q) / 2 + (q - 3 * q * q) / 4
    step = 1 + 12 / t * t**1.5 / (t**1.5 + 11**1.5)
    chi = d.pressure_range() * 0.91 / 4.2e5 * (609 / t)**3
    hand = {"edge of the insert": near * step, "longitudinal seam": 1 + 4.5 / t / (1 + chi) + 3 / t,
            "girth seams": 0.5 + 3 / math.sqrt(3 * 0.91) * math.exp(-math.pi / 4) * math.sqrt(0.5) + 1.5 / t}
    for name, k in hand.items():
        assert R["fat"][name][0] == pytest.approx(k, rel=1e-3)


def test_root_faces():
    shell_in, head_in = c.CUT / 2 / math.pi - 4, 300.0
    assert min(shell_in + d.FACE, head_in + d.FACE) - max(shell_in, head_in) == pytest.approx(d.FACE - R["e"], abs=1e-9)


def test_three_balls_by_geometry():
    x, y = 13 / 2, 13 / (2 * math.sqrt(3))                 # centre of the triangle of centres
    assert 2 * (math.hypot(x, y) - 6.5) == pytest.approx(c.s.throat_of_three(13))


def test_bolts_against_sum():
    n, circle, m = 8, 700.0, 6.2e6
    top = c.bolt_pull(m, 0, n, circle)
    for turn in (0, 0.2):
        ys = [circle / 2 * math.cos(turn + 2 * math.pi * k / n) for k in range(n)]
        assert sum(top * y / (circle / 2) * y for y in ys) == pytest.approx(m)
    assert R["quake"][0.62][1] == pytest.approx(d.skirt(0.62)["pull"])


def test_ring_beside_the_opening():
    dm, w, n = 610.0, 300.0, 200000
    f = math.asin(w / dm)
    left = sum(math.cos(a)**2 for a in ((i + 0.5) / n * 2 * math.pi - math.pi for i in range(n)) if abs(a) > f) / n * 2
    assert left == pytest.approx(R["left"], abs=1e-4)
    assert c.ring_stress(R["W"], R["quake"][0.62][0], dm, 6, R["left"])[0] == pytest.approx(d.skirt(0.62)["press"])


def test_groove_area_by_strips():
    n = 100000
    a = sum(2 + 2 * max((i + 0.5) * 8 / n - 2, 0) * math.tan(math.pi / 6) for i in range(n)) * 8 / n
    assert a == pytest.approx(R["groove"], rel=1e-6)


def test_higher_pressure():
    assert c.years(2) == pytest.approx(28, abs=0.5) and c.years(2, more=0.1) == pytest.approx(12, abs=0.3)


def test_strainer_and_balls_of_n2():
    """Second routes: open area hole by hole in one pitch cell; free volume by slices of the head."""
    cell = math.pi / 4 * d.HOLE**2 / (d.PITCH**2 * math.sqrt(3) / 2) * (d.MESH / (d.MESH + d.WIRE))**2
    side = cell * math.pi * d.STRAINER_OD * d.STRAINER_TOP
    bore = math.pi / 4 * (d.STRAINER_OD - 2 * d.STRAINER_T)**2
    assert side / bore == pytest.approx(R["strain"]["ratio_top"], rel=1e-9) and side > bore
    a, b, low, n = 0.3, 0.15, c.TOP_BALLS / 1000 - d.LENGTH / 1000, 100000
    dz = (b - low) / n
    free = sum(math.pi * a**2 * (1 - ((low + (i + 0.5) * dz) / b)**2) for i in range(n)) * dz
    assert low == pytest.approx(0.070) and free == pytest.approx(R["poured"]["free"], rel=1e-6)
    lower = R["fill"][0][2]
    assert lower + c.on_top() == pytest.approx(R["poured"]["balls"])


def test_rows_of_holes_of_n2():
    """The open area hole by hole: the share of the first row below the crown is counted on a grid."""
    n, row, first, six, seven = c.ROWS
    assert n == 20 and first + 6 * row + 5 < d.STRAINER_TOP - d.STRAINER_T
    k = 400
    pts = [(x, y) for x in range(-k, k) for y in range(-k, k) if (x + .5)**2 + (y + .5)**2 < k * k]
    below = sum(first + (y + .5) / k * d.HOLE / 2 > 0 for _, y in pts) / len(pts)
    one = 20 * d.HOLE**2 * (d.MESH / (d.MESH + d.WIRE))**2 / (d.STRAINER_OD - 2 * d.STRAINER_T)**2
    assert (six, seven) == pytest.approx((6 * one, (6 + below) * one), rel=1e-3)
    assert six < 1 < seven


def test_life_in_herat():
    assert R["herat"]["crown nozzles N1 N2"][2] == pytest.approx(22.7, abs=0.05)
