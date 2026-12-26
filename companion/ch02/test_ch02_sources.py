import math
import random

from ch02 import sources as S


def test_cylinder_by_hand():
    # 50 L x (6.5735 - 0.4131) mol/L = 308.02 mol; x 22.414 L = 6904 L
    assert math.isclose(S.usable_volume(50, 6.5735, 0.4131), 6.904, abs_tol=2e-3)
    assert math.isclose(S.cylinders_per_day(10, 6.904), 34.76, abs_tol=.01)


def test_expansion_and_heat_leak():
    assert math.isclose(S.expansion(), 799.4, abs_tol=.2)       # PATH prints 798 at "standard" state
    q = S.heat_leak(0.0025, 11.924)
    assert math.isclose(q, 83.9, abs_tol=.1)
    # the gas made in a day carries exactly the evaporated mass away
    assert math.isclose(24 * S.boil_off(q) * S.RHO_N, 0.0025 * 11.924 * 1141.2, rel_tol=1e-9)


def test_road_cost_from_single_trips():
    """Second route: a year of trips, counted one by one."""
    load, d, k, need = 1954.0, 100, 1.89, 87600.0
    trips, left = 0.0, need
    while left > 0:
        trips += min(1.0, left / load)
        left -= load
    assert math.isclose(S.road_cost(d, k, load), trips * 2 * d * k / need, rel_tol=1e-9)


def test_crf_against_the_debt_year_by_year():
    for r, n in ((0.08, 10), (0.03, 20), (0.15, 7)):
        left = 1.0
        for _ in range(n):
            left = left * (1 + r) - S.crf(r, n)
        assert abs(left) < 1e-12
    assert S.crf(0, 10) == 0.1
    assert math.isclose(S.crf(1e-7, 10), 0.1, rel_tol=1e-5)


def test_reserve_time_against_a_simulation():
    stock, t = 480 - 10 * 36, 0.0
    while stock < 480:
        stock += (15 - 10) * 0.01
        t += 0.01
    assert math.isclose(t, S.refill_time(10, 36, 5), abs_tol=0.02)


def test_random_stops_against_the_exponential():
    """Second route: each hour the repair ends with the same small probability."""
    rng, n = random.Random(2), 40_000
    p = 1 - math.exp(-1 / 24)
    long = sum(all(rng.random() > p for _ in range(48)) for _ in range(n)) / n
    assert abs(long - math.exp(-2)) < 0.006


def test_break_even_is_where_the_costs_meet():
    c = S.annual(S.base(), 20, 60, 1.2)
    d = S.crossing(c["cylinder"], c["psa"])
    assert math.isclose(S.unit_cost(c["cylinder"], d), S.unit_cost(c["psa"], d))
    # beyond it on-site is cheaper, below it dearer
    assert S.unit_cost(c["psa"], 1.1 * d) < S.unit_cost(c["cylinder"], 1.1 * d)
    assert S.unit_cost(c["psa"], 0.9 * d) > S.unit_cost(c["cylinder"], 0.9 * d)


def test_switching_value_makes_them_equal():
    b = S.base()
    x = S.switching(b, 20, 60, 1.2, "p_cyl", "cylinder", "psa", 0.1, 50)
    c = S.annual(dict(b, p_cyl=x), 20, 60, 1.2)
    assert math.isclose(S.unit_cost(c["cylinder"], 20), S.unit_cost(c["psa"], 20), rel_tol=1e-9)


def test_electricity_bill_of_the_published_study():
    assert abs(37 * 720 * 9.59 - 255477) < 2


def test_switching_cylinder_price_by_hand():
    """Eq. of lesson i, solved by hand, against the bisection."""
    b = S.base()
    d, cap, e = 17.7, 70.0, 1.2
    c = S.annual(b, d, cap, e)
    hand = b["y_sup"] * b["usable"] * ((c["psa"][0] - c["cylinder"][0]) / (8760 * d * (1 - b["stop"]))
                                       + e * S.electricity_price(b) / b["y_psa"])
    found = S.switching(b, d, cap, e, "p_cyl", "psa", "cylinder", 0.1, 60)
    assert abs(hand - found) < 1e-6


def test_costs_are_equal_at_the_break_even_demand():
    b = S.base()
    c = S.annual(b, 17.7, 70.0, 1.2)
    x = S.crossing(c["cylinder"], c["psa"])
    assert abs(S.unit_cost(c["cylinder"], x) - S.unit_cost(c["psa"], x)) < 1e-9
    assert S.unit_cost(c["psa"], 2 * x) < S.unit_cost(c["cylinder"], 2 * x)


def test_liquid_is_cheapest_between_the_two_crossings():
    b = S.base()
    c = S.annual(b, 17.7258, 70.0, 1.2)
    low, high = S.crossing(c["cylinder"], c["lox"]), S.crossing(c["lox"], c["psa"])
    assert low < S.crossing(c["cylinder"], c["psa"]) < high
    for d, best in ((0.9 * low, "cylinder"), ((low + high) / 2, "lox"), (1.1 * high, "psa")):
        assert min(c, key=lambda n: S.unit_cost(c[n], d)) == best


def test_switching_plant_price_from_the_slope():
    """x* = x0 - Delta/S of the derivations, against the bisection."""
    b, d, cap = S.base(), 17.7258, 70.0
    c = S.annual(b, d, cap, 1.2)
    slope = cap * (S.crf(b["r"], b["life"]) + b["m"]) / (8760 * d)
    for other in ("cylinder", "lox"):
        hand = b["k"] - (S.unit_cost(c["psa"], d) - S.unit_cost(c[other], d)) / slope
        assert math.isclose(hand, S.switching(b, d, cap, 1.2, "k", "psa", other, 0, 90000), rel_tol=1e-6)


def test_first_year_energy_by_hand():
    """Printed hand estimate of lesson i against the calculated project value."""
    from bookdata import read
    loaded, rest = 0.845 * 19.06 / 35, 5.9 + 1.2 * 19.06 / 35
    by_hand = (47.3 * (loaded + (1 - loaded) * read("design", "compressor_idle_share")) + rest) / 19.06
    assert math.isclose(by_hand, read("design", "energy_specific_first_year"), abs_tol=.01)


def test_mean_demand_of_growth_against_the_design():
    """Closed form of the derivations, year by year, and from the oxygen total of the design."""
    from bookdata import read
    first, r, q, n = read("design", "demand_base_average") * 0.93, 0.08, read("design", "demand_growth_rate"), 10
    closed = first * S.crf(r, n) * (1 - ((1 + q) / (1 + r)) ** n) / (r - q)
    weights = [(1 + r) ** -t for t in range(1, n + 1)]
    listed = sum(first * (1 + q) ** t * w for t, w in enumerate(weights)) / sum(weights)
    assert math.isclose(closed, listed, rel_tol=1e-12)
    design = read("design", "cost_oxygen_discounted") / read("design", "cost_annuity_factor") / 8760
    assert math.isclose(closed, design, rel_tol=1e-3)


def test_bridge_ends_near_chapter_43():
    """With the inputs of the design and the mean demand, the simple estimate must meet the levelised cost."""
    from bookdata import read
    b = dict(S.base(), stop=read("design", "outage_hours_generation") / 8760,
             outage=read("design", "grid_outage_fraction"), usable=read("design", "manifold_cylinder_gas"))
    d = read("design", "cost_oxygen_discounted") / read("design", "cost_annuity_factor") / 8760
    c = S.annual(b, read("design", "demand_base_average") * 0.93, read("design", "plant_capacity"),
                 read("design", "energy_specific_first_year"))
    for mine, key in (("psa", "cost_plant_unit"), ("lox", "cost_liquid_unit"), ("cylinder", "cost_cylinder_unit")):
        assert abs(S.unit_cost(c[mine], d) - read("design", key)) < 0.006
