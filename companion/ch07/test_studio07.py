"""Studio of Part 1: hand values and second routes."""
import math

from ch07 import studio07 as S


def test_oxygen_balance_closes():
    """Oxygen of the feed = oxygen of the product + the 55 % that leaves with the waste."""
    f = S.feed()
    assert math.isclose(S.Y_AIR * f * (1 - S.PSI) + S.Y_P * S.CAPACITY, S.Y_AIR * f)
    assert abs(f / S.read("design", "feed_flow") - 1) < 0.001


def test_compressor_against_the_volume_form():
    """gamma/(gamma-1) P1 V1 [...]/eta contains neither the moles nor the temperature."""
    c = S.compressor()
    kw = 3.5 * S.P_HERAT * c["suction"] / 3600 * c["head"] / S.D["eta"] / 1000
    assert abs(c["kw"] / kw - 1) < 0.001


def test_cooling_air_takes_the_heat():
    v, rho = S.cooling_air(55.3)
    assert math.isclose(v * rho * S.CP_KG * S.D["rise"], 55300)


def test_friction_solves_colebrook():
    f = S.friction(3e4, 4e-5)
    assert abs(1 / math.sqrt(f) + 2 * math.log10(4e-5 / 3.7 + 2.51 / 3e4 / math.sqrt(f))) < 1e-9


def test_pipe_choice_and_expanding_gas():
    drops = [S.tube(d)["dp"] for d in S.D["tubes"]]
    assert drops == sorted(drops, reverse=True)
    assert drops[1] > S.D["line_limit"] > drops[2]
    assert abs(S.tube_expanding(39.0) / drops[2] - 1) < 0.01


def test_frost_point_is_the_inverse():
    t = S.frost_point(30.6)
    assert math.isclose(611.21 * math.exp(22.587 * t / (t + 273.86)), 30.6)
    assert t < S.D["record"]


def test_room_formula_against_small_steps():
    v, n = S.D["rooms"]["basement"]
    y, net = S.march(v, v * n, 1e-4, 1.0)
    assert abs(y - S.room(1.0, v, v * n)) < 1e-5
    assert math.isclose(S.Y_AIR + net, y)
    assert math.isclose(S.room(S.time_to_limit(v, v * n), v, v * n), S.D["limit"])


def test_leak_limits_are_inverse():
    assert math.isclose(S.largest_leak(S.air_needed(4.0)), 4.0)
    assert math.isclose(S.steady(S.air_needed()), S.D["limit"])


def test_annual_payment_repays_the_debt():
    debt = 1000.0
    for _ in range(S.D["years"]):
        debt = debt * 1.08 - 1000 * S.crf()
    assert abs(debt) < 1e-6


def test_warm_return_air_factor():
    """Second route: the duct in two halves, the second one with its own density and velocity."""
    flow, rho = S.cooling_air(55.3)
    k, factor = S.warm_factor()
    cold, warm = S.duct(0.9, flow, rho), S.duct(0.9, flow * k, rho / k)
    power = flow * k * (cold["dp"] + warm["dp"]) / 2
    assert abs(power / (flow * cold["dp"]) / factor - 1) < 0.002


def test_sixty_minute_answer_depends_on_the_method():
    v, n = S.D["rooms"]["basement"]
    assert S.march(v, v * n, 1 / 6, 1.0)[0] > S.D["limit"] > S.room(1.0, v, v * n)
