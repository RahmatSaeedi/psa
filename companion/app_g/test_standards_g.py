import math
import random

import pytest

from app_g import standards_g as G


def test_rate_by_hand():
    # three editions: ended at 2 and 5 years, one still current at 4 years
    data = [(2, 1), (5, 1), (4, 0)]
    assert G.rate(data, 0, 3) == (1, 8.0, 1 / 8)
    assert G.rate(data, 3, 6) == (1, 3.0, 1 / 3)


def test_kaplan_meier_by_hand():
    data = [(2, 1), (5, 1), (4, 0)]
    assert math.isclose(G.kaplan_meier(data, 3), 2 / 3)
    assert G.kaplan_meier(data, 5) == 0


def test_bands_against_kaplan_meier_on_the_real_data():
    data = G.lives()
    for age in (3, 6, 9, 12, 16):
        assert abs(G.survival(data, age) - G.kaplan_meier(data, age)) < .02


def test_rate_estimator_finds_a_known_rate():
    """Random editions with a rate that jumps at age 6, watched for a random time."""
    rng = random.Random(7)
    data = []
    for _ in range(20000):
        t = rng.expovariate(.01)
        if t > 6:
            t = 6 + rng.expovariate(.08)
        watched = rng.uniform(0, 26)
        data.append((min(t, watched), int(t < watched)))
    assert math.isclose(G.rate(data, 0, 6)[2], .01, rel_tol=.1)
    assert math.isclose(G.rate(data, 6, 26)[2], .08, rel_tol=.05)


def test_one_rate_is_wrong_for_the_young_and_the_old():
    data = G.lives()
    one = sum(e for _, e in data) / sum(t for t, _ in data)
    r = G.rates(data)
    assert r[0][4] < one / 5 and r[2][4] > 1.5 * one


def test_list_risk_by_hand():
    """One row that crosses from the second band into the third half way through the year."""
    data = G.lives()
    h = [x[4] for x in G.rates(data)]
    assert math.isclose(G.list_risk(data, [5.5], 1), 1 - math.exp(-.5 * h[1] - .5 * h[2]))
    assert math.isclose(G.list_risk(data, [49, 17], 1), 1 - math.exp(-2 * h[5]))


def test_ceiling_by_counting_moles():
    o, ar = G.constant("air_oxygen"), G.constant("air_argon")
    assert math.isclose(G.ceiling(), 1 / (1 + ar / o))
    assert .956 < G.ceiling() < .958


def test_blend():
    x = G.blend(93, 99.5, 95)
    assert math.isclose((1 - x) * 93 + x * 99.5, 95)


@pytest.mark.parametrize("ps, v, group, expected", [
    (10, 5, 2, 0), (10, 20, 2, 1), (10, 100, 2, 2), (10, 300, 2, 3), (10, 301, 2, 4), (4, 5000, 2, 3), (4.1, 5000, 2, 4),
    (5, 5, 1, 0), (10, 5, 1, 1), (10, 20, 1, 2), (10, 100, 1, 3), (10, 101, 1, 4)])
def test_category_corners(ps, v, group, expected):
    assert G.category(ps, v, group) == expected


def test_stored_energy_by_heating_the_gas():
    """Second route: heat the gas at constant volume until the pressure is reached, n cv dT."""
    r, p0, v, t = 8.314462618, 101325, .1, 293.15
    n = p0 * v / (r * t)
    dt = t * (p0 + 8e5) / p0 - t
    assert math.isclose(G.stored(8, 100), n * 2.5 * r * dt, rel_tol=1e-9)


def test_expansion_work_by_summing_small_steps():
    g, p0 = 1.4, 101325
    p, v, w = p0 + 8e5, .1, 0.0
    v_end = v * (p / p0) ** (1 / g)
    k, n = p * v ** g, 100000
    dv = (v_end - v) / n
    for i in range(n):
        w += (k / (v + (i + .5) * dv) ** g - p0) * dv
    assert math.isclose(G.expansion_work(8, 100), w, rel_tol=1e-6)


def test_register_agrees_with_open_data():
    G.join_register()


def test_every_row_has_a_state():
    for r in G.table("register.csv"):
        assert r["source"] or "وارسی نشده" in r["state_fa"], r["designation"]
        assert (r["source"] == "isoopen") != bool(r["state_fa"]), r["designation"]
        assert r["opened"] == "yes" or "وارسی نشده" in r["state_fa"], r["designation"]


def test_published_supplements_are_printed():
    """ISO 7396-1:2016 and six more rows have amendments or corrigenda; none may be missing from the tables."""
    iso = G.join_register()
    found = {r["designation"] for r in G.table("register.csv") if r["source"] == "isoopen"
             and G.supplements(r["designation"], iso)}
    assert found == {"ISO 7396-1:2016", "ISO 10524-1:2018", "ISO 5359:2014", "ISO 4126-1:2013", "ISO 15614-1:2017",
                     "ISO 1217:2009", "ISO 9606-1:2012"}
    assert "Cor 1:2012" in G.supplements("ISO 9606-1:2012", iso) and "Cor 2:2013" in G.supplements("ISO 9606-1:2012", iso)


def test_amendments_only_add_changes():
    for (_, _, n, y, _), (_, _, m, z, _) in zip(G.rates(G.lives()), G.rates_with_amendments()):
        assert m > n and y == z


@pytest.mark.parametrize("ps", [.5, 4, 8, 150])
def test_useful_share_closed_form(ps):
    assert math.isclose(G.useful_share(ps), G.expansion_work(ps, 100) / G.stored(ps, 100), rel_tol=1e-9)
