"""Tests of cost.py; expected values by hand or by a second route."""
import pytest

from bookdata import problems
from ch02 import sources as src
from design import cost, equipment, hospital, process, publish

B = cost.base()
A10 = (1 - 1.08**-10) / 0.08                   # 6.7101
# a small plant with round numbers, no growth and no discounting
EASY = dict(B, years=2, rate=0.0, growth=0.0, flow=10.0, k=1000.0,
            capacity=20.0, upkeep=0.05, stop=0.0, zeolite_life=2,
            p_grid=0.10, p_diesel=0.30, diesel_share=0.5,
            p_cylinder=7.0, cylinder_gas=7.0, y_supplied=0.93,
            rent=1000.0, operators=500.0, reserve=10, p_steel=100.0,
            p_liquid=0.5, distance=0.0)


def rec(key, _memo={}):
    if not _memo:
        _memo.update(cost.records())
    return _memo[key]["value"]


def test_every_record_is_complete_and_named():
    records = cost.records()
    assert not [k for k, r in records.items() if problems(r)]
    assert all(k.startswith("cost_") for k in records)
    assert cost.PRICES_CH2 <= set(records)
    prices = {k for k, *_ in cost.choices()}
    assert all(records[k]["tag"] == "assumed" for k in prices)


def test_keys_are_new_in_the_project():
    parts = {"cost": cost.records(), "process": process.records(),
             "equipment": equipment.records(),
             "hospital": hospital.records()}
    assert len(publish.merge(parts)) == sum(map(len, parts.values()))


def test_unit_prices_by_hand():
    # 0.95 x 12 x 1.068/71 + 0.05 x (5.8 x 3.785412/75) x 1.068
    assert cost.electricity(B) == pytest.approx(
        .95 * .180507 + .05 * .312645, rel=1e-4)
    assert cost.cylinder_gas(B) == pytest.approx(10 / 6.712, rel=1e-3)
    # 2 x 370 km x 1.89 USD/km over 20000 kg / 1.42764 kg/Nm3
    assert cost.road(B) == pytest.approx(1398.6 / (20000 / 1.42764),
                                         rel=1e-3)


def test_easy_case_by_hand():
    # 87600 Nm3 a year; two years without discounting
    e = cost.specific_energy(10.0)
    plant = 1000 + 20000 + 2 * (500 + 1000 + 87600 * e * 0.20)
    assert cost.total("plant", EASY) == pytest.approx(plant)
    assert cost.total("cylinder", EASY) == pytest.approx(
        1000 + 2 * (500 + 87600))
    assert cost.total("liquid", EASY) == pytest.approx(
        1000 + 2 * (500 + 1000 + 43800))
    assert cost.oxygen(EASY) == pytest.approx(2 * 87600 * 0.93)


def test_stops_are_filled_with_the_same_oxygen():
    # a plant that never runs buys what the cylinder hospital buys
    b = dict(B, stop=1.0)
    year = cost.yearly("plant", b, 3)
    assert year["electricity"] == 0
    assert year["stops"] == pytest.approx(
        cost.yearly("cylinder", b, 3)["gas"])
    # and contained oxygen is equal: G y_P = supplied x y_S
    gas = year["stops"] / cost.cylinder_gas(b)
    assert gas * b["y_supplied"] == pytest.approx(
        8760 * cost.flow(b, 3) * b["y_product"])


def test_present_value_by_hand():
    p = cost.present("plant", B)
    assert p["price"] == 6000 * 70
    assert p["maintenance"] == pytest.approx(0.06 * 420000 * A10)
    # growing series: a_g = (1 - x^10)/(1.08 - 1.02), x = 1.02/1.08
    a_g = (1 - (1.02 / 1.08)**10) / 0.06
    gas = 8760 * B["flow"] * 0.93 / 0.995 * 10 / hospital.cylinder()
    assert cost.present("cylinder", B)["gas"] == pytest.approx(gas * a_g)
    # 4 beds, one new filling at the end of year 5, used up in year 10
    assert p["zeolite"] == pytest.approx(
        4 * process.bed()["mass"] * 15 / 1.08**5)


def test_plant_energy_agrees_with_the_equipment():
    kwh = (cost.yearly("plant", B, 1)["electricity"]
           / cost.electricity(B) / (1 - B["stop"]))
    first = {k: v for k, v, *_ in equipment.rows()}["energy_year_first"]
    assert kwh / 1000 == pytest.approx(first, rel=2e-3)


def test_unit_cost_pays_the_whole_cost():
    # oxygen sold at the unit cost every year is worth LCC today
    for s in cost.SOURCES:
        u = cost.unit(s, B)
        paid = sum(u * 8760 * cost.flow(B, t) * 0.93 / 1.08**t
                   for t in range(1, 11))
        assert paid == pytest.approx(cost.total(s, B))


def test_delivered_price_without_the_added_road():
    # the road is 0.09983 per Nm3 at 99.5 %, so 0.1003 per Nm3 contained
    fall = rec("cost_liquid_unit") - rec("cost_liquid_unit_delivered")
    assert fall == pytest.approx(0.09983 / 0.995, abs=1e-3)
    assert rec("cost_saving_liquid_delivered") > 0   # the order stays


def test_break_even_values_by_formula():
    for other in ("cylinder", "liquid"):
        d = cost.difference(other, B)
        # D is a straight line in k: slope -V (1 + m a)
        k = 6000 + d / (70 * (1 + 0.06 * A10))
        assert cost.switching(other, "k", 0, 1e5) == pytest.approx(k)
        # at the break-even flow the two costs are equal
        x = cost.even_flow(other) / B["flow"]
        assert cost.total(other, dict(B, scale=x)) == pytest.approx(
            cost.total("plant", dict(B, scale=x)), rel=1e-6)
    assert cost.switching("cylinder", "zeolite_price", 5, 30) is None


def test_cylinders_equal_liquid():
    x = dict(B, flow=cost.liquid_flow(B), growth=0.0)
    assert cost.total("cylinder", x) == pytest.approx(
        cost.total("liquid", x))


def test_savings_payback_and_return():
    for other in ("cylinder", "liquid"):
        flows = cost.savings(other, B)
        npv = sum(d / 1.08**t for t, d in enumerate(flows))
        assert npv == pytest.approx(cost.difference(other, B))
        r = cost.return_rate(flows)
        assert cost.difference(other, B, rate=r) == pytest.approx(0, abs=1)
    assert cost.payback([-100, 40, 40, 40], 0.0) == pytest.approx(2.5)
    assert cost.payback([-100, 40, 40], 0.0) is None
    assert cost.return_rate([-100, 110]) == pytest.approx(0.10)


def test_savings_refuses_unused_zeolite():
    with pytest.raises(ValueError):
        cost.savings("cylinder", dict(B, zeolite_life=4))


def test_same_order_as_the_estimate_of_chapter_2():
    # chapter 2 works before the design: 1.2 kWh/Nm3, 3 % stops, no growth
    b = src.base()
    pairs = src.annual(b, B["flow"] * 0.93, 70.0, 1.2)
    for mine, theirs in (("plant", "psa"), ("cylinder", "cylinder"),
                         ("liquid", "lox")):
        early = src.unit_cost(pairs[theirs], B["flow"] * 0.93)
        assert cost.unit(mine, B) == pytest.approx(early, rel=0.10)


def test_sensitivity_holds_the_base_case_between_its_ends():
    for name, low, high, *d in cost.sensitivity():
        assert low < B[name] < high
        for ends, other in ((d[:2], "cylinder"), (d[2:], "liquid")):
            base = cost.difference(other, B)
            assert min(ends) - 1 <= base <= max(ends) + 1


def test_numbers_of_the_text():
    assert rec("cost_plant_lcc") < rec("cost_liquid_lcc")
    assert rec("cost_liquid_lcc") < rec("cost_cylinder_lcc")
    assert rec("cost_saving_cylinder") == pytest.approx(
        rec("cost_cylinder_lcc") - rec("cost_plant_lcc"), abs=1)
