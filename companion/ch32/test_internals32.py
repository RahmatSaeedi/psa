"""Hand calculations and second routes for chapter 32."""
import math

import numpy as np

from bookdata import read
from ch32 import internals as s
from ch32 import numbers32

MU, RHO, DP, L = 1.846e-5, 6.387, 0.0016, 1.6


def test_outflow_drop_by_slices():
    """Second route: add the Ergun gradient slice by slice with the local velocity."""
    U, n = 0.5774, 4000
    total = sum(sum(s.gradient(U * (k + 0.5) / n, RHO, MU, DP)) * L / n for k in range(n))
    assert math.isclose(s.outflow_drop(U, RHO, MU, DP, L), total, rel_tol=1e-6)


def test_janssen_by_marching():
    lam_true = 1 / (4 * 0.75 * 0.5)
    sig, n = 0.0, 20000
    for _ in range(n):
        sig += (6830 - 4 * 0.75 * 0.5 * sig) * 1.7 / n
    got, lam = s.janssen(6830, 1.7, 1.0, 0.75, 0.5)
    assert math.isclose(lam, lam_true) and math.isclose(got, sig, rel_tol=1e-3)
    assert s.janssen(6830, 0.001, 1.0, 0.75, 0.5)[0] < 6.84          # shallow bed: its weight


def plate_numeric(p, a, t, n=400):
    """Second route: moment balance of the plate as a boundary-value problem for
    the slope g = dw/dr, finite differences: g'' + g'/r - g/r^2 = p r/(2 D)."""
    D = s.YOUNG * t**3 / (12 * (1 - s.NU**2))
    r = np.linspace(0, a, n + 1)
    h = r[1]
    A, y = np.zeros((n + 1, n + 1)), np.zeros(n + 1)
    A[0, 0] = 1
    for i in range(1, n):
        A[i, i - 1] = 1 / h**2 - 1 / (2 * h * r[i])
        A[i, i] = -2 / h**2 - 1 / r[i]**2
        A[i, i + 1] = 1 / h**2 + 1 / (2 * h * r[i])
        y[i] = p * r[i] / (2 * D)
    A[n, n - 2:] = [1 / (2 * h), -4 / (2 * h), 3 / (2 * h)]           # M_r = 0 at the edge
    A[n, n] += s.NU / a
    g = np.linalg.solve(A, y)
    moment = D * (1 + s.NU) * abs(g[1]) / h
    w = np.sum((g[1:] + g[:-1]) / 2) * h
    return 6 * moment / t**2, abs(w)


def test_plate_against_finite_differences():
    stress, w = plate_numeric(0.0316, 475, 16)
    assert math.isclose(s.plate_stress(0.0316, 475, 16), stress, rel_tol=2e-3)
    assert math.isclose(s.plate_deflection(0.0316, 475, 16), w, rel_tol=2e-3)


def test_thickness_inverts_stress():
    t = s.plate_thickness(0.0316, 475, 150, 0.2857)
    assert math.isclose(s.plate_stress(0.0316, 475, t, 0.2857), 150)


def test_corroded_holes_and_ring_by_hand():
    assert math.isclose(s.corroded_ligament(10, 14, 0.5), 3 / 14)
    assert math.isclose(s.ring_bending(120, 12), 5)


def test_beam_by_hand():
    # q = 0.0316*250 = 7.9 N/mm, M = 7.9*950^2/8 = 891 kN mm, W = 10*80^2/6 = 10667 mm3
    assert math.isclose(s.beam_stress(0.0316, 250, 950, 10, 80), 7.9 * 950**2 / 8 / (10 * 6400 / 6))


def test_open_area_by_counting():
    x, y = np.meshgrid(np.arange(0.005, 14, 0.01), np.arange(0.005, 14 * math.sqrt(3), 0.01))
    h = 14 * math.sqrt(3)
    hit = np.zeros_like(x, bool)
    for cx, cy in [(0, 0), (14, 0), (0, h), (14, h), (7, h / 2)]:
        hit |= (x - cx)**2 + (y - cy)**2 < 25
    assert math.isclose(hit.mean(), s.open_plate(10, 14), rel_tol=2e-3)
    assert math.isclose(s.open_screen(1.06, 0.355), 0.561, abs_tol=5e-4)      # catalogue: 56.0 %


def test_catalogue_open_areas():
    for w, d, percent in [(1.31, .5, 52.5), (.915, .355, 51.9), (.703, .355, 44.2), (2.02, .8, 51.3)]:
        assert abs(100 * s.open_screen(w, d) - percent) < 0.3


def test_throat_of_three_balls():
    # centres at the corners of a triangle of side 1; the centre of the triangle is 1/sqrt(3) away
    assert math.isclose(s.throat_of_three(1.0), 2 * (1 / math.sqrt(3) - 0.5))


def test_throat_of_four_balls():
    # a small ball in the middle of a square of side 1 touches a ball on the diagonal
    d = s.throat_of_four(1.0)
    assert math.isclose((1 + d) / 2, math.hypot(0.5, 0.5))
    assert s.throat_of_four(13) > 3 > s.throat_of_three(13)            # alumina bead: one gap yes, one no
    assert s.throat_of_four(3) > 1.2 > s.throat_of_three(3)


def beam_numeric(q, length, EI, n=2000):
    """Second route: integrate EI w'' = -q x (l - x)/2 twice, w = 0 at both ends."""
    x = np.linspace(0, length, n + 1)
    h = x[1]
    c = -q * x * (length - x) / 2 / EI
    slope = np.concatenate([[0], np.cumsum((c[1:] + c[:-1]) / 2) * h])
    w = np.concatenate([[0], np.cumsum((slope[1:] + slope[:-1]) / 2) * h])
    return (w - w[-1] * x / length).max()


def test_beam_and_strip_deflection():
    assert math.isclose(s.beam_deflection(0.0316, 250, 950, 10, 80),
                        beam_numeric(7.9, 950, s.YOUNG * 10 * 80**3 / 12), rel_tol=1e-4)
    stiff = 0.2857 * s.YOUNG * 8**3 / (12 * (1 - s.NU**2))
    assert math.isclose(s.strip_deflection(0.0316, 250, 8, 0.2857), beam_numeric(0.0316, 250, stiff), rel_tol=1e-4)


def test_square_law_is_an_upper_bound_for_the_blocked_screen():
    args = (0.1482, 6.967, MU, 0.355e-3, 0.561, 0.463)
    clean = s.blocked_screen(0, *args)
    assert clean < s.blocked_screen(0.9, *args) < 100 * clean


def test_tape_still_touches_in_the_deepest_gap():
    t0 = s.tape_free(3, 0.3)
    assert math.isclose((1 - 0.3) * t0 + 3, t0)


def test_hole_loss_near_published_table():
    # Idelchik as printed by others: 18.5 at open area 0.30 (read in a search result only)
    assert abs(s.hole_loss(0.30, 0.62) / 18.5 - 1) < 0.05
    assert s.hole_loss(1.0, 1.0) == 0


def test_extra_velocity_against_linear():
    a, b = s.gradient(1.0, 6.967, MU, DP)
    u = 0.1482
    drop = L * (a * u + b * u * u)
    slope = 1 + b * u / (a + b * u)
    got = s.extra_velocity(0.01 * drop, u, 6.967, MU, DP, L) / u - 1
    assert math.isclose(got, 0.01 / slope, rel_tol=0.01)


def test_jet_keeps_its_momentum():
    v, d = s.jet(15.34, 98.3, 442, 12)
    assert math.isclose(v**2 * d**2, 15.34**2 * 98.3**2)


def test_chain_by_simulation():
    rng = np.random.default_rng(32)
    ts = [3, .5, 2, .5, 2, .3]
    total = sum(rng.normal(0, t / 3, 200_000) for t in ts)
    assert abs(3 * total.std() / s.rss(ts) - 1) < 0.01
    assert np.abs(total).max() < s.worst(ts)


def test_ring_weld_by_hand():
    f, m, two, one = s.ring_weld(0.032, 1000, 15, 12, 5)
    assert (f, m) == (8, 120)
    assert math.isclose(two, math.hypot(0.8, 2.0)) and math.isclose(one, 1.6 + 28.8)
    assert math.isclose(2 * math.pi * 500 * f, 0.032 * math.pi * 500**2)       # whole force


def test_project_vessel_agrees_with_the_design():
    """Weight from published masses and loss from the Ergun terms, against vessel.py."""
    bed = numbers32.project_bed()
    assert math.isclose(bed["weight"] / 1000 + 20, read("design", "vessel_bed_load"), abs_tol=0.06)
    assert math.isclose(bed["drop"] / 1000, read("design", "vessel_bed_drop_down"), abs_tol=0.06)
    assert bed["drop"] / 1000 < 20


def test_free_space_of_the_upper_head():
    """Second route: add thin slices of the ellipsoid; then the published litres and kilograms."""
    D, level, n = 600.0, 70.0, 20000
    dz = (D / 4 - level) / n
    z = level + (np.arange(n) + 0.5) * dz
    slices = np.sum(np.pi * (D / 2)**2 * (1 - (z / (D / 4))**2)) * dz
    assert math.isclose(s.head_free(D, level), slices, rel_tol=1e-6)
    assert math.isclose(s.head_free(D, 0), math.pi * D**3 / 24) and abs(s.head_free(D, D / 4)) < 1e-6
    top = read("design", "vessel_inner_diameter") * 250 - read("design", "vessel_strainer_length_top")
    free = s.head_free(1000 * read("design", "vessel_inner_diameter"), top) / 1e6
    assert math.isclose(free, read("design", "vessel_top_free_volume"), abs_tol=0.06)
    assert math.isclose(read("design", "vessel_ball_mass") - 1.4 * free,
                        read("design", "vessel_ball_mass_poured"), abs_tol=0.11)


def test_dead_gas_factor_of_the_upper_head():
    """The relation written out in the lesson, against the published factors."""
    for free, key in ((0.0, "recovery_factor_dead_gas_bed"), (0.00992, "recovery_factor_dead_gas_filled")):
        assert math.isclose(numbers32.dead_factor(free)["factor"], read("design", key), abs_tol=6e-4)
