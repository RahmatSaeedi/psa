"""Chapter 44: every formula against a hand calculation or a second road."""
import math

import numpy as np
import pytest

from ch44 import checks44 as CK, model44 as M, surrogate44 as SG

U = (np.arange(200_000) + 0.5) / 200_000


def test_uniform_and_triangular_moments():
    x = M.triangular(-15, 16, 42)(U)
    a, b, c = -15, 16, 42
    assert x.mean() == pytest.approx((a + b + c) / 3, abs=1e-3)
    assert x.var() == pytest.approx((a * a + b * b + c * c - a * b - a * c - b * c) / 18, rel=1e-4)
    assert M.uniform(0.65, 1.0)(U).std() == pytest.approx(0.35 / math.sqrt(12), rel=1e-6)


def test_loguniform_moments():
    lo, hi = 4.0, 240.0
    x, L = M.loguniform(lo, hi)(U), math.log(hi / lo)
    assert x.mean() == pytest.approx((hi - lo) / L, rel=1e-6)
    assert np.mean(x ** 2) == pytest.approx((hi ** 2 - lo ** 2) / (2 * L), rel=1e-6)


def test_lognormal_has_the_asked_uncertainty():
    x = M.lognormal(M.DEMAND, M.S_DEMAND)(U)
    assert x.std() / x.mean() == pytest.approx(M.U_DEMAND / M.DEMAND, rel=2e-3)


def test_surrogate_on_runs_it_never_saw():
    for name in SG.OUT:
        e = SG.errors(name, "test")
        assert len(e) >= 10 and SG.rms(e) < 0.02
        assert SG.rms(SG.linear_only(name)) > SG.rms(e)


def test_surrogate_solves_least_squares():
    rows = [r for r in SG.table() if SG.good(r, "fit")]
    X = SG.terms(SG.scaled({n: [r[n] for r in rows] for n in SG.NAMES}))
    y = np.array([r["product"] for r in rows])
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    assert np.allclose(c, SG.coefficients("product"), atol=1e-8)


def test_sobol_on_a_sum_and_on_a_product():
    inv = {"p": M.uniform(-1, 1), "q": M.uniform(-1, 1)}
    S, T, v = M.sobol(lambda x: 3 * x["p"] + x["q"], inv)
    assert (S["p"], T["p"], v) == pytest.approx((0.9, 0.9, 10 / 3), abs=0.02)
    S, T, v = M.sobol(lambda x: x["p"] * x["q"], inv)
    assert (S["p"], T["p"], v) == pytest.approx((0, 1, 1 / 9), abs=0.02)


def test_sobol_ishigami():
    a, b, pi = 7.0, 0.1, math.pi
    inv = {k: M.uniform(-pi, pi) for k in ("p", "q", "r")}
    S, T, v = M.sobol(lambda x: np.sin(x["p"]) + a * np.sin(x["q"]) ** 2
                      + b * x["r"] ** 4 * np.sin(x["p"]), inv, 2 ** 18)
    v1 = (1 + b * pi ** 4 / 5) ** 2 / 2
    v13 = b * b * pi ** 8 * (1 / 18 - 1 / 50)
    total = v1 + a * a / 8 + v13
    assert v == pytest.approx(total, rel=0.02)
    assert (S["p"], S["q"], S["r"]) == pytest.approx((v1 / total, a * a / 8 / total, 0), abs=0.02)
    assert (T["p"], T["q"], T["r"]) == pytest.approx(
        ((v1 + v13) / total, a * a / 8 / total, v13 / total), abs=0.02)


def test_propagation_agrees_when_the_inputs_are_narrow():
    """The two routes must meet when every spread is a tenth."""
    mu, rng = M.moments(), np.random.default_rng(3)
    names = M.GROUP["energy"]
    y0, parts, uc = M.propagate("energy", names)
    x = {k: v[0] + 0.1 * v[1] * rng.standard_normal(200_000) for k, v in mu.items()}
    assert M.output("energy", x).std() == pytest.approx(0.1 * uc, rel=0.02)


def test_energy_by_hand():
    x = M.nominal()
    p = M.PLACE["herat"]["p_amb"]
    psi = float(M.bed_state(x, p)[1])
    r = (p + x["p_gauge"] + 50) / p
    w = 3.5 * 8.314463 * 288.15 * (r ** (1 / 3.5) - 1)
    e = 0.93 / (M.YO * psi) * w / 0.65 * 44.615 / 3.6e6 + 0.05
    assert float(M.energy(x, p)) == pytest.approx(e, rel=1e-4)


def test_down_time_by_hand():
    x = {"t_grid": 4.0, "p_d": 0.05, "lam": 4.0, "t_wait": 24.0, "t_fix": 6.0}
    grid = 13 * 12 * 4 / 8760 * 0.05
    broken = 120 / (8760 + 120)
    assert float(M.down(x)) == pytest.approx(8760 * (1 - (1 - grid) * (1 - broken)), rel=1e-9)


def test_down_time_against_a_simulated_plant():
    """Run and repair, one after the other, for many years."""
    rng = np.random.default_rng(1)
    lam, repair = 4.0, 30.0
    up = rng.exponential(M.YEAR / lam, 40_000).sum()
    dead = rng.exponential(repair, 40_000).sum()
    tau = lam * repair / M.YEAR
    assert dead / (up + dead) == pytest.approx(tau / (1 + tau), rel=0.03)


def test_slices_agree_with_the_index():
    S, _, _ = M.indices("margin", n=2 ** 16)
    assert M.first_by_bins("margin", "m") == pytest.approx(S["m"], abs=0.02)


def test_update_by_a_simulated_measurement():
    rng = np.random.default_rng(2)
    u0, um = 0.2, 0.1
    truth = u0 * rng.standard_normal(2_000_000)
    seen = truth + um * rng.standard_normal(truth.size)
    near = truth[abs(seen - 0.15) < 0.005]
    assert near.std() == pytest.approx(M.update(u0, um), rel=0.02)
    assert near.mean() == pytest.approx(0.15 * u0 ** 2 / (u0 ** 2 + um ** 2), abs=0.003)


def test_kink_lowers_the_mean():
    x = M.sample(200_000)
    b, c = M.ceilings(x, M.PLACE["herat"]["p_amb"])
    assert np.minimum(b, c).mean() <= min(b.mean(), c.mean())


def test_independent_checks():
    r = CK.balance_check()
    assert r["argon"] == pytest.approx(r["argon_simulator"], rel=0.005)
    assert 0.5 < r["net_loading"] < 0.89
    assert CK.stations(4) == 6


def test_each_place_has_its_own_compressor():
    """Kabul: 243.7 Nm3/h of dry air at 35 C, 81.59 kPa and 1.08 kPa of water vapour."""
    phi = 101.325 / (81.59 - 1.08) * 308.15 / 273.15
    assert M.suction_of("kabul") == pytest.approx(M.base_feed() * phi, rel=1e-3)
    x = {**M.nominal("kabul"), "t_out": 35.0}
    _, comp = M.ceilings(x, **M.at_place("kabul"))
    psi = M.bed_state(x, M.PLACE["kabul"]["p_amb"])[1]
    assert float(comp) == pytest.approx(M.base_feed() * M.YO * float(psi) / 0.93, rel=1e-3)


def test_lognormal_moments():
    s = 0.1922
    x = M.lognormal(33.5, s)(U)
    assert x.mean() == pytest.approx(33.5 * math.exp(s * s / 2), rel=1e-3)
    assert x.std() / x.mean() == pytest.approx(math.sqrt(math.exp(s * s) - 1), rel=2e-3)


def test_idling_only_adds_energy():
    x, p = M.sample(20_000), M.PLACE["herat"]["p_amb"]
    assert np.all(M.energy_with_idling(x, p, 0.265) >= M.energy(x, p) - 1e-12)
    assert np.allclose(M.energy_with_idling(x, p, 0.0), M.energy(x, p))


def test_project_values_quoted_in_the_text():
    """Lesson j, equation of the open risk, and lesson a: changes in the design must show here."""
    assert M.DEMAND == 33.5 and M.SHEET == 33.6
    assert M.read("design", "train_capacity") == 35 and M.read("design", "recovery_design") == 0.45
    assert M.read("design", "generator_size") == 125
    assert M.read("design", "vessel_inner_diameter") == 0.6
    text = " ".join(CK.project())
    assert "= 31.4 Nm3/h" in text and "= 0.737" in text and ": 0.676" in text
