"""Chapter 19: every result by a second route.  pytest companion/ch19"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from ch19 import bead, choice, sorbents  # noqa: E402


def test_fit_returns_measured_points():
    na = sorbents.sodium()
    for gas, T, p, q in sorbents.points():
        i = 0 if gas == "N2" else 1
        x = p * 1e5 / sorbents.ATM
        got = na.q(x, 0, T)[0] if i == 0 else na.q(0, x, T)[1]
        assert abs(got - q) < 0.04


def test_lithium_gives_chapter_9():
    q = sorbents.lithium().q(5, 0)[0]
    assert abs(q - 1.91) < 0.01
    dT, (dN, dO) = sorbents.lithium().swing()
    assert abs(dT - 13.6) < 0.1 and abs(dN - 0.66) < 0.01


def test_effective_capacity_is_an_oxygen_balance():
    dN, dO = 0.66, 0.024
    air = dN / sorbents.Y_N
    left = air * sorbents.Y_O - dO
    assert math.isclose(left, sorbents.index(dN, dO) * sorbents.Y_O
                        / sorbents.Y_N)


def test_janssen_by_thin_slices():
    n, z, D, load = 20000, 2.0, 0.8, 9000.0
    s = 0.0
    for _ in range(n):
        s += (load - 4 * 0.35 * 0.4 / D * s) * z / n
    assert abs(s / bead.janssen(z, D, load) - 1) < 1e-3
    assert abs(bead.janssen(1e-4, D, load) / (load * 1e-4) - 1) < 1e-3


def test_spheres_cut_by_a_plane():
    """Centres at random: count those within d/2 of planes."""
    rng = np.random.default_rng(1)
    d, eps = 0.05, 0.39
    n = int(6 * (1 - eps) / (math.pi * d**3))
    z = rng.random(n)
    counts = [(np.abs(z - h) < d / 2).sum() for h in np.linspace(.1, .9, 60)]
    per_bead = 1 / np.mean(counts)
    assert abs(per_bead / bead.bead_force(1.0, d, eps) - 1) < 0.02


def test_impact_by_motion():
    d, v0 = 1.6e-3, 3.0
    m = bead.RHO_P * math.pi * d**3 / 6
    K = 4 / 3 * bead.E_BEAD * math.sqrt(d / 2)
    x, v, dt, peak = 0.0, v0, 1e-10, 0.0
    while v > 0:
        F = K * max(x, 0)**1.5
        v -= F / m * dt
        x += v * dt
        peak = max(peak, F)
    assert abs(peak / bead.impact(v0, d) - 1) < 1e-3


def test_impact_scales_with_area():
    assert math.isclose(bead.impact(3, 2e-3) / bead.impact(3, 1e-3), 4)


def test_fall_by_motion():
    d = 1.6e-3
    m = bead.RHO_P * math.pi * d**3 / 6
    ut = bead.terminal(d)
    # at the final speed the drag equals the weight
    Re = bead.RHO_AIR * ut * d / bead.MU_AIR
    D = bead.drag(Re) * math.pi * d**2 / 4 * bead.RHO_AIR * ut**2 / 2
    assert abs(D / (m * bead.G) - 1) < 1e-6
    v = h = 0.0
    while h < 1:
        v += bead.G * (1 - (v / ut)**2) * 1e-5
        h += v * 1e-5
    assert abs(v / bead.speed(1, d) - 1) < 1e-3


def test_weibull_by_random_numbers():
    rng = np.random.default_rng(2)
    for m in (3, 6):
        x = rng.weibull(m, 400000)
        x *= 4.448 / x.mean()
        assert abs(x.std() / x.mean() - bead.scatter(m)) < 0.003
        assert abs((x < 3.33).mean() - bead.broken(3.33, 4.448, m)) < 0.004


def test_weak_beads_under_static_load():
    x = np.linspace(0, 60, 200001)
    y = 1 - np.exp(-(x * 0.0337 * math.gamma(4 / 3) / 4.448)**3)
    got = np.trapezoid(y * np.exp(-x), x)
    assert abs(got / (6 * (0.0337 * math.gamma(4 / 3) / 4.448)**3) - 1) < 1e-3


def test_fines_keep_volume_and_surface():
    eps, x, d, df = 0.39, 0.02, 1.6e-3, 5e-5
    e2, d2 = bead.with_fines(x, df, d, eps)
    solid = 1 - e2
    assert math.isclose(solid, (1 - eps) * (1 + x))
    assert math.isclose(6 / d2 * solid,
                        6 / d * (1 - eps) + 6 / df * x * (1 - eps))


def test_break_even_year_by_year():
    mr, de, n = 1.33, 0.268, 5
    k = choice.break_even(mr, de, n_li=n)
    li = na = 0.0
    for year in range(0, choice.YEARS):
        f = 1.08**-year
        if year % n == 0:
            li += k * choice.PRICE_NA * choice.MASS_LI * f
        if year == 0:
            na += mr * choice.PRICE_NA * choice.MASS_LI
        na += choice.VOLUME * de * choice.PRICE_KWH * f / 1.08
        na += (choice.VOLUME * de * choice.PRICE_KWH * f / 1.08
               * ((1 + choice.GROWTH)**year - 1))
    assert math.isclose(li, na, rel_tol=1e-9)


def test_charges_when_the_life_divides_the_years():
    """The factor is the sum of the payments; for 3 years, which do not
    divide 10, it is the value of equal fillings over 30 years."""
    for n in (2, 5, 10):
        s = sum(1.08**-t for t in range(0, 10, n))
        assert math.isclose(choice.charges(n), s)
    thirty = sum(1.08**-t for t in range(0, 30, 3))
    tens = sum(1.08**-t for t in range(0, 30, 10))
    assert math.isclose(choice.charges(3), thirty / tens)


def test_upward_gradient_does_not_depend_on_the_step():
    """Ergun with the local velocity; the pressures of two cells agree with
    it only when the time step is small."""
    import json
    with open(os.path.join(os.path.dirname(choice.__file__), "expected",
                           "loads.json")) as fh:
        a, b, _, d = json.load(fh)
    assert abs(a["drag"][0] / d["drag"][0] - 1) < 0.02
    assert abs(a["drag"][0] / a["lift"][0] - 1) < 0.01
    assert d["lift"][0] > 1.3 * d["drag"][0]
    assert a["drag"][0] < b["drag"][0] < a["own"]


def test_lift_speed_against_viscous_limit():
    """For a very small bead only the first term of Ergun is left."""
    d = 1e-4
    assert abs(choice.lift_speed(d) / choice.viscous_speed(d) - 1) < 0.02
    # the positive root of the quadratic in the text
    e, d, rho = bead.EPS, 1.6e-3, 6e5 * 0.02896 / (bead.R * 298.15)
    A = 150 * bead.MU_AIR * (1 - e)**2 / (e**3 * d * d)
    B = 1.75 * rho * (1 - e) / (e**3 * d)
    w = (1 - e) * bead.RHO_P * bead.G
    u = (math.sqrt(A * A + 4 * B * w) - A) / (2 * B)
    assert math.isclose(choice.lift_speed(d), u, rel_tol=1e-6)


def test_drums_by_counting():
    from itertools import combinations
    seen = [0 in c for c in combinations(range(7), 2)]
    assert math.isclose(sum(seen) / len(seen), 2 / 7)


def test_runs_are_settled():
    for name, v in choice.runs().items():
        assert v["drift"] < 0.04, name
        if not name.startswith("fixed"):
            assert abs(v["purity"] - 0.93) < 1e-3, name
