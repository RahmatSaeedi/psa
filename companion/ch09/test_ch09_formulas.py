"""Second routes for the formulas added after the audit."""
import math

from ch09 import equilibrium as e
from ch09 import formulas as f


def test_standard_pressure_by_steps():
    """Integrate dp/dh = -p M g/(R T) in 1 m steps instead of the closed form."""
    p = 1.0
    for h in range(1790):
        p -= p * 0.0289644 * 9.80665 / (e.R * (288.15 - 0.0065 * (h + .5)))
    assert math.isclose(p, f.standard_pressure(1790), rel_tol=1e-4)


def test_one_site_curve_passes_both_points():
    b, qm = f.one_site_through(.3, 1.2445, 1, 1.8335)
    for p, q in ((.3, 1.2445), (1, 1.8335)):
        assert math.isclose(qm * b * p / (1 + b * p), q, rel_tol=1e-9)


def test_flux_by_adding_velocities():
    """Sum v f(v) over velocity slices; the closed form is not used."""
    m, T, p = 28.0134e-3 / f.NA, e.T0, 101325.0
    w = [(k + .5) for k in range(4000)]
    total = 2 * sum(math.exp(-m * v * v / (2 * f.KB * T)) for v in w)
    j = p / (f.KB * T) * sum(v * math.exp(-m * v * v / (2 * f.KB * T)) for v in w) / total
    assert math.isclose(j, f.flux(p), rel_tol=1e-4)


def test_removal_gas_by_gas():
    feed = 0.93 / e.YO
    nitrogen_left = 1 - 0.93 - feed * f.YAR
    assert math.isclose(feed * e.YN - nitrogen_left, f.removal(), rel_tol=1e-12)


def test_straight_line_estimate_near_solution():
    d1 = f.swing_map(0)[2]
    k = 1 - f.swing_map(d1)[2] / d1
    exact = e.thermal_swing((5, 5 * e.YO / e.YN), (.8, .2))[2]
    assert abs(d1 / (1 + k) - exact) < 0.1
