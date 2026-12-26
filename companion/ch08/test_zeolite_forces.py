"""Hand calculations and second routes for chapter 8."""
import math
import random

from ch08 import frames as f
from ch08 import zeolite_forces as z


def test_ring_by_hand():
    # 8 oxygen atoms 0.2629 nm apart: 0.2629/0.38268 = 0.6870; minus 0.270
    assert math.isclose(z.ring_window(8), 0.417, abs_tol=5e-4)
    # a square: diagonal of the square minus two radii
    assert math.isclose(z.ring_window(4), z.oxygen_spacing() * math.sqrt(2) - 0.27)


def test_frames_from_coordinates():
    """Second route: build the atoms of the crystal, no formula for the cell edge."""
    a = 4 + f.EDGE
    assert math.isclose(a / f.EDGE, z.LTA_EDGES)
    aa, centres = f.fau_centres()
    assert math.isclose(aa / f.EDGE, z.FAU_EDGES)
    pts = f.atoms(f.lta_centres(2))
    inner = min(pts, key=lambda p: f.dist(p, (a, a, a)))
    assert sum(abs(f.dist(inner, q) - f.EDGE) < 1e-6 for q in pts) == 4        # each T atom has 4 neighbours
    pts = f.atoms(centres)
    inner = min(pts, key=lambda p: f.dist(p, (0, 0, 0)))
    assert sum(abs(f.dist(inner, q) - f.EDGE) < 1e-6 for q in pts) == 4


def test_windows_have_8_and_12_atoms():
    for window, n in ((f.lta_window, 8), (f.fau_window, 12)):
        cages, mid, _ = window()
        d = sorted(f.dist(p, mid) for p in f.atoms(cages))
        assert d[n] - d[n - 1] > 0.15 and d[n - 1] - d[0] < 1.2


def test_cell_mass_and_density_by_hand():
    # 96 x (6.94 + 26.98 + 28.085) + 384 x 15.999 = 5952.5 + 6143.6
    assert math.isclose(z.cell_mass("Li", 96), 12096.1, abs_tol=0.2)
    # NaCl: 4 x 58.44 g/mol in a cube of 0.564 nm is 2.16 g/cm3
    assert math.isclose(z.crystal_density(4 * 58.44, 0.564), 2.163, abs_tol=0.01)


def test_quadrupole_against_point_charges():
    """Turn three real charges through every angle and compare with the leading term."""
    q, d, r = 0.4 * z.E0, 0.055e-9, 2e-9
    theta = -2 * q * d * d
    for deg in range(0, 91, 15):
        c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
        exact = sum(z.KC * z.E0 * k / math.hypot(r - h * c, h * s) for k, h in ((-q, d), (2 * q, 0), (-q, -d)))
        lead = z.KC * z.E0 * theta * (3 * c * c - 1) / 2 / r**3
        assert abs(exact - lead) < 0.005 * abs(z.KC * z.E0 * theta / r**3)


def test_energy_by_hand():
    # Na+ and N2, r = 0.284 nm: 8.988e9 x 1.602e-19 x 4.65e-40 / 2.291e-29 = 2.923e-20 J = 17.6 kJ/mol
    q, i = z.cation_energy("N2", "Na")
    assert math.isclose(q, -17.6, abs_tol=0.05) and math.isclose(i, -18.9, abs_tol=0.05)
    # a charge far behind changes nothing; one at the same place cancels everything
    assert math.isclose(sum(z.cation_energy("N2", "Na", 1e6)), q + i, rel_tol=1e-4)
    assert abs(sum(z.cation_energy("N2", "Na", 1e-9))) < 1e-5


def test_induction_by_integrating_work():
    """Second route: sum the work done while the field grows from zero."""
    b, field, w = 2.0, 3.0, 0.0
    n = 10000
    for k in range(n):
        w -= b * (k + 0.5) / n * field * field / n
    assert math.isclose(w, -0.5 * b * field**2, rel_tol=1e-6)


def test_orientation_against_random_directions():
    rng = random.Random(8)
    a = 4.0
    m = sum(math.exp(-1.5 * a * (1 - rng.uniform(-1, 1)**2)) for _ in range(200000)) / 200000
    assert math.isclose(m, z.orientation(a)[0], rel_tol=0.02)
    assert math.isclose(z.orientation(1e-9)[0], 1, rel_tol=1e-6)


def test_sites_count_themselves():
    # 8 cages, 8 hexagons each: 4 shared through prisms, 4 open
    assert 8 * 4 == 32 and z.outer_lithium(96, 1.0) == 32 and z.outer_lithium(86, 0.70) == 0


def test_polarizability_along_the_axis():
    # mean = (along + 2 across)/3 and along - across = anisotropy
    for gas, value in (("N2", 2.231), ("O2", 2.301)):
        ratio = z.along_axis(gas, "Li")[1] / z.cation_energy(gas, "Li")[1]
        along = z.POL[gas] * ratio
        across = along - z.ANISO[gas]
        assert math.isclose((along + 2 * across) / 3, z.POL[gas]) and math.isclose(1000 * along, value, abs_tol=2e-3)


def test_energy_cost_of_the_wrong_direction():
    """Second route for 1.5 U_A (1 - cos^2): difference of the angular factor itself."""
    for deg in (10, 40, 90):
        c2 = math.cos(math.radians(deg))**2
        assert math.isclose(1 - (3 * c2 - 1) / 2, 1.5 * (1 - c2))
