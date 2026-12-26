"""Hand calculations and second routes for chapter 3. A test never writes a printed file."""
import math

from ch03 import compression as c
from ch03 import fire, flame


def test_gas_data_against_known_heats():
    # formation enthalpies at 25 C (kJ/mol) and cp of O2 in the NIST table (29.4 at 300 K)
    for gas, value in (("CO2", -393.5), ("H2O", -241.8), ("O", 249.2), ("O2", 0), ("N2", 0)):
        assert abs(flame.h(gas, 298.15) / 1000 - value) < 0.1
    assert abs(flame.cp("O2", 300) - 29.4) < 0.1


def test_flame_against_published_cea():
    # Marzouk 2025, NASA CEARUN: methane 2224.25 K in air, 3050.12 K in oxygen
    assert abs(flame.flame_equilibrium(0.21, 802300, hc=4) - 2224.25) < 3
    assert abs(flame.flame_equilibrium(1.0, 802300, hc=4) - 3050.12) < 5


def test_elements_and_equilibrium():
    p, _ = flame.equilibrium(2800, 1.0, 0.4)
    C = p["CO2"] + p["CO"]
    assert math.isclose(sum(p.values()), 1, rel_tol=1e-8)
    assert math.isclose((2 * p["H2O"] + 2 * p["H2"] + p["OH"] + p["H"]) / C, 2, rel_tol=1e-8)
    # a reaction that was not used to build the solver: CO + H2O = CO2 + H2
    k = math.exp(flame.g("CO", 2800) + flame.g("H2O", 2800) - flame.g("CO2", 2800) - flame.g("H2", 2800))
    assert math.isclose(p["CO2"] * p["H2"] / p["CO"] / p["H2O"], k, rel_tol=1e-6)


def test_bond_heat_two_ways():
    b, f, d = fire.bond_heat()
    assert (round(b), round(f), round(d)) == (1922, 2536, 614)       # 345 + 830 + 747; 1608 + 928
    assert math.isclose(fire.pairs(1, 2, 1)[2], d / 1.5, rel_tol=1e-12)
    assert abs(d * 1000 / fire.HEAT - 1) < 0.02                      # against the measured heat


def test_compression_by_hand_and_by_steps():
    assert math.isclose(c.ideal(32, 300), 300 * 32 ** (2 / 7))
    # second route: work done on the gas, dU = -p dV, in many small steps, cv = cp - R
    T, V, r = 293.15, 1.0, 149.04
    n = 40000
    for _ in range(n):
        dV = -V * 1.0e-4
        T -= T / V * dV * flame.R / (flame.cp("O2", T) - flame.R)
        V += dV
        if T / V / 293.15 >= r:
            break
    assert abs(T - c.variable(r, 293.15)) < 1.5


def test_filling_by_small_doses():
    """Mixed temperature: add small doses of gas of 293.15 K and keep the energy account."""
    cv, cp, T0, n, U = 2.5, 3.5, 293.15, 1.0, 2.5 * 293.15
    p1 = n * T0
    while U / cv < 20 * p1:                 # p is proportional to n T = U / cv
        n += 0.001
        U += 0.001 * cp * T0
    assert abs(U / cv / n - c.filled(20, T0)) < 0.3


def test_slug_limits():
    p1 = c.ATM
    fast = c.pressurise(p1, 151.01, 1e-4, 293.15, .003)
    assert abs(fast - c.variable(151.01 / p1, 293.15)) < 5
    assert c.pressurise(p1, 151.01, 1000, 293.15, .003) < 296
    a, b = (c.pressurise(p1, 151.01, 1, 293.15, .003, steps=s) for s in (20000, 80000))
    assert abs(a - b) < 1


def test_room_against_euler():
    y, V, q, leak = fire.YO, 50.0, 25.0, 5.0
    n = 100000
    for _ in range(n):
        y += 2.0 / n * (q * fire.YO + leak * .93 - (q + leak) * y) / V
    assert abs(y - fire.room(2.0, V, q, leak, .93)) < 1e-5
    lim = fire.leak_limit(300, .93, .235)
    assert math.isclose(fire.room_steady(300, lim, .93), .235)


def test_ignition_by_following_the_temperature():
    """Second route: integrate dT/dt = production - loss for walls just below and above critical."""
    T1 = 673.15
    k = fire.strength(T1)
    for shift, runs_away in ((-2, False), (2, True)):
        wall = T = T1 + shift
        for _ in range(400000):
            T += .01 * (math.exp(k - fire.E_ACT / flame.R / T) - (T - wall))
            if T > 1200:
                break
        assert (T > 1200) == runs_away


def test_burn_ratio_by_hand():
    # Al: 7425 cal/g x 4.184 = 31.07 kJ/g; melt 28.69 / 26.98 = 1.063
    a, b, r = fire.burn_ratio("Al")
    assert abs(a - 31.07) < .01 and abs(b - 1.063) < .002 and abs(r - 29.2) < .1
