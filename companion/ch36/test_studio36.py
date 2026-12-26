"""Second routes for the studio of Part 5 (studio36.py)."""
import itertools
import math

from ch36 import studio36 as S


def test_wall_from_mass_builds_the_same_mass():
    t = S.wall_from_mass(S.M_SHELL)
    ring = math.pi / 4 * ((S.D + 2 * t) ** 2 - S.D ** 2) * S.LS * 1e-9 * S.RHO
    assert math.isclose(ring, S.M_SHELL, rel_tol=1e-9)


def test_mass_and_echo_agree_but_not_with_the_drawing():
    echo = S.UT_SHOWN - S.PAINT * 5890 / 2730
    assert abs(echo - S.wall_from_mass(S.M_SHELL)) < 2 * math.sqrt(2) * S.U_T
    assert echo + 2 * S.U_T < S.T_MIN


def test_life_by_counting_damage_and_the_required_wall():
    stress = 2.5 * S.hoop_range(8.95)
    assert math.isclose(S.years(stress), 2e6 * (66.6667 / stress) ** 3 / 315360, rel_tol=1e-4)
    t = S.wall_for(2.5, 10 * S.YEAR) + S.CA
    assert math.isclose(S.years(2.5 * S.hoop_range(t)), 10, rel_tol=1e-6)


def test_crack_growth_step_by_step():
    stress, a, n = 2.5 * S.hoop_range(8.95), 5e-4, 0.0
    while a < 7.95e-3:
        da = a * 1e-3
        n += da / (1e-11 * (1.12 * stress * math.sqrt(math.pi * (a + da / 2))) ** 3)
        a += da
    assert math.isclose(n, S.paris(stress), rel_tol=5e-3)


def test_sampling_by_counting_every_choice():
    # the three bad films are 0, 1, 2: count the choices of three films without them
    all_ = list(itertools.combinations(range(S.FILMS), S.SHOT))
    clean = sum(min(c) >= S.BAD for c in all_)
    assert math.isclose(clean / len(all_), S.F.miss_all(S.FILMS, S.BAD, S.SHOT))


def test_break_even_chance():
    test, gain = 1050, S.total("new") - S.total("repair")
    p = test / gain
    assert math.isclose(test + p * S.total("repair") + (1 - p) * S.total("new"), S.total("new"))


def test_one_sided_weld_by_the_force_per_length():
    force = 0.55 * (802 + 7.95) / 2                       # N per mm of weld, balance of half a cylinder
    stress = force / 6
    assert math.isclose(S.throat_range(8.95), stress)
    assert math.isclose(S.years(stress, cat=36), 2e6 * (36 / 1.35 / stress) ** 3 / 315360, rel_tol=1e-9)


def test_least_heat_gives_the_wanted_time():
    for wall, heat in ((10.0, 0.688), (8.95, 0.616)):
        assert math.isclose(max(S.W.t85(heat, wall, S.T0, .9, .9)), 5.5, rel_tol=2e-3)
    # just below the transition thickness the full solution is shorter than the larger value
    assert .9 * S.W.t85_plate(.52, 8.95, S.T0) < max(S.W.t85(.52, 8.95, S.T0, .9, .9))


def test_rare_loads_do_not_change_the_life_of_the_seam():
    k = S.seam(8.95) * S.hoop_range(8.95) / 5.5           # MPa per bar
    rare = S.V.damage([(S.YEAR, 5.5), (52, 9.0), (1, 12.87)], k)
    assert rare * S.years(5.5 * k) < 1.01


def test_area_of_the_side_opening():
    for wall in (8.95, S.INSERT):
        a = S.V.reinforcement(S.PS, S.D / 2, S.S, wall, 168.3, 10.97, 118.0, S.CA)
        assert a["shell"] + a["nozzle"] > a["need"]
