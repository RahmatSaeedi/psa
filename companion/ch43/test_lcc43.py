import math

import numpy as np

from ch43 import lcc43 as L
from ch43 import run43 as X


def test_annuity_by_hand_and_against_published_factors():
    # 1/1.1 + 1/1.21 = 1.7355
    assert math.isclose(L.annuity(.10, 2), 1.7355, abs_tol=1e-4)
    # NIST Handbook 135 (2022), section on residual value: 17.413 and 11.938 at 3 %
    assert math.isclose(L.annuity(.03, 25), 17.413, abs_tol=5e-4)
    assert math.isclose(L.annuity(.03, 15), 11.938, abs_tol=5e-4)
    assert L.annuity(0, 7) == 7 and math.isclose(L.annuity(.08, 15, .08), 15)


def test_annuity_against_a_bank_account():
    """The money put aside today, with interest, pays every bill and ends at zero."""
    for r, n, g in ((.08, 15, 0), (.05, 10, .03), (.03, 12, -.02)):
        left, bill = L.annuity(r, n, g), 1.0
        for _ in range(n):
            bill *= 1 + g
            left = left * (1 + r) - bill
        assert abs(left) < 1e-10


def test_nominal_and_real_routes_agree():
    r, j, n = .08, .05, 15
    i = (1 + r) * (1 + j) - 1
    nominal = sum((1 + j) ** t / (1 + i) ** t for t in range(1, n + 1))
    assert math.isclose(nominal, L.annuity(r, n), rel_tol=1e-12)


def test_parts_by_hand():
    new, credit = L.parts(30000, 5, .08, 15)          # years 5 and 10, nothing left at 15
    assert math.isclose(new, 30000 / 1.4693 + 30000 / 2.1589, rel_tol=1e-4) and credit == 0
    new, credit = L.parts(36000, 8, .08, 15)          # year 8, one year of eight left
    assert math.isclose(new, 36000 / 1.8509, rel_tol=1e-4)
    assert math.isclose(credit, 4500 / 3.1722, rel_tol=1e-4)


def test_difference_against_yearly_cash_flows():
    for g in (0.0, 0.03):
        b = dict(L.BASE, growth=g)
        assert math.isclose(L.present(L.cash_difference(base=b), b["rate"]), L.difference(base=b), rel_tol=1e-9)


def test_unavailability_by_simulation():
    s = X.stops(np.random.default_rng(1), 20000, np.full(20000, 1.0), np.full(20000, 45.0), years=40)
    assert math.isclose(s[:, 5:].mean() / 365, L.unavailability(1, 45), rel_tol=.02)


def test_equal_repair_time_by_hand():
    t = L.bisect(lambda T: L.change("one.repair", T), 5, 90)
    b, gas = L.BASE, 175200
    c1, c2 = L.lcc(L.ONE, b), L.lcc(L.TWO, b)
    other = sum(c2.values()) - (sum(c1.values()) - c1["downtime"])
    u = other / L.annuity(.08, 15) / (gas * (1.35 - 1.3 * .19))
    assert math.isclose(t, 365 * u / (1 - u), rel_tol=1e-6)


def test_published_hours_of_operation():
    """Two shares fitted (30 % purchase, -15 % at 24 h); 8 h is then predicted: about +50 %."""
    assert math.isclose(L.relative_cost(24), .85, abs_tol=1e-9)
    assert abs(L.relative_cost(8) - 1.5) < .06


def test_one_real_day_and_the_slope_of_the_yearly_cost():
    """A day of stop costs 24 V (C_cyl - e C_e) whatever the failure rate; the slope
    of the yearly cost is that amount times lambda / (1 + x)^2."""
    day = 480 * (1.35 - 1.3 * .19)
    assert math.isclose(day, 529, abs_tol=1)
    for f in (.5, 1, 2):
        cost = lambda T: 365 * day * L.unavailability(f, T)          # noqa: E731
        slope = (cost(45.001) - cost(44.999)) / .002
        assert math.isclose(slope, day * f / (1 + f * 45 / 365) ** 2, rel_tol=1e-6)


def test_home_money_needs_the_home_rate():
    rd, js, jf, d = .08, .05, .02, .10
    chi = (1 + d) * (1 + jf) / (1 + js) - 1
    home = (1 + rd) * (1 + chi) - 1
    i = (1 + rd) * (1 + jf) * (1 + d) - 1                    # nominal, home money, by parity
    assert math.isclose(home, (1 + i) / (1 + js) - 1, rel_tol=1e-12)
    assert math.isclose((1 + chi) ** 5 / (1 + home) ** 5, 1.08 ** -5, rel_tol=1e-12)


def test_project_from_first_year_payments():
    """Growing annuity on the first year; the electricity differs, because the
    specific energy falls as the load grows (companion/design/equipment.py)."""
    d = lambda k: X.bookdata.read("design", k)               # noqa: E731
    r, n, g = d("cost_discount_rate"), d("cost_study_years"), d("demand_growth_rate")
    ag = L.annuity(r, n, g) / (1 + g)
    assert math.isclose(ag * d("cost_oxygen_first_year"), d("cost_oxygen_discounted"), rel_tol=1e-4)
    hand = X.project()
    for k, tol in (("cylinder", 2e-3), ("liquid", 2e-3), ("plant", 2e-2)):
        assert math.isclose(hand[k], d(f"cost_{k}_lcc"), rel_tol=tol)
        assert math.isclose(d(f"cost_{k}_lcc") / d("cost_oxygen_discounted"), d(f"cost_{k}_unit"), abs_tol=1e-3)


def test_text_still_shows_the_project_values():
    """If this fails, companion/design has changed: run run43.py, then correct the
    section sec-ch43-project (text, table, list) and build the figure ch43-project again."""
    printed = {"cost_plant_lcc": (1106.6e3, 60), "cost_cylinder_lcc": (1789.4e3, 60), "cost_liquid_lcc": (1342.6e3, 60),
               "cost_payback_cylinder": (3.2, .01), "cost_payback_liquid": (5.8, .01),
               "cost_even_plant_price_liquid": (8400, 50), "cost_even_electricity_liquid": (.30, .005),
               "cost_even_flow_liquid": (13.9, .05), "cost_even_liquid_price": (.645, .001),
               "cost_liquid_unit": (1.19, .005), "cost_liquid_unit_delivered": (1.09, .005),
               "cost_saving_liquid": (235.9e3, 60), "cost_saving_liquid_delivered": (122.9e3, 60),
               "energy_specific_full": (1.40, .005), "manifold_cylinder_gas": (6.712, .001),
               "manifold_cylinder_count": (108, 0), "plant_capacity": (70, 0),
               "energy_specific_first_year": (1.842, .001)}
    for k, (v, tol) in printed.items():
        assert abs(X.bookdata.read("design", k) - v) <= tol, k


def test_project_switching_prices_and_payback_by_hand():
    """The three linear switching prices, and the payback estimate of the text."""
    d = lambda k: X.bookdata.read("design", k)               # noqa: E731
    k, grid, liquid = X.switching(d("cost_saving_liquid"))
    assert math.isclose(k, d("cost_even_plant_price_liquid"), rel_tol=1e-3)
    assert math.isclose(grid, d("cost_even_electricity_liquid"), abs_tol=1e-3)
    assert math.isclose(liquid, d("cost_even_liquid_price"), abs_tol=1e-3)
    for source, printed, exact in (("cylinder", 3.3, 3.2), ("liquid", 6.1, 5.8)):
        saving = d(f"cost_{source}_first_year") - d("cost_plant_first_year")
        n = -math.log(1 - d("cost_discount_rate") * d("cost_plant_present_price") / saving) / math.log(1.08)
        assert abs(n - printed) < .05 and abs(d(f"cost_payback_{source}") - exact) < .05


def test_liquid_without_the_added_road():
    """The road leaves the levelised cost as C_road/y_S; the switching prices against a full
    recalculation of companion/design/cost.py with a distance of zero."""
    d = lambda k: X.bookdata.read("design", k)               # noqa: E731
    ys, road = X.bookdata.constant("purity_supplied_oxygen"), d("cost_liquid_road")
    assert math.isclose(d("cost_liquid_unit") - road / ys, d("cost_liquid_unit_delivered"), abs_tol=1e-3)
    less = d("cost_oxygen_discounted") / ys * road
    assert math.isclose(d("cost_saving_liquid") - less, d("cost_saving_liquid_delivered"), rel_tol=1e-3)
    b = dict(X.cost.base(), distance=0.0)
    printed = X.switching(d("cost_saving_liquid_delivered"))
    for x, text, tol in zip(printed, (7250, .24, .745), (5, .005, .001)):
        assert abs(x - text) < tol
    for name, x in zip(("k", "p_grid", "p_liquid"), printed):
        assert abs(X.cost.difference("liquid", b, **{name: float(x)})) < 200          # of 123 000
    assert abs(X.cost.even_flow("liquid", b) - 16.0) < .05
