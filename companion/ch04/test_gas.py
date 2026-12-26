import math
import random

from ch04 import argon
from ch04 import gas as g


def close(a, b, rel=1e-3):
    return math.isclose(a, b, rel_tol=rel)


def test_mole_and_mass_fractions_by_hand():
    # 0.78084 x 28.0134 + 0.209476 x 31.9988 + 0.00934 x 39.948 = 28.950 g per 0.999656 mol
    assert close(g.mean_molar_mass(g.Y), 28.9500e-3 / 0.999656, 1e-5)
    w = g.mass_fractions(g.Y, g.C["molar_mass_dry_air"])
    assert close(w["O2"], 6.70298 / 28.9644, 1e-4) and round(w["O2"], 3) == 0.231
    assert 0.999 < sum(w.values()) < 1                      # the trace gases are missing
    assert math.isclose(sum(g.mass_fractions({"O2": .93, "N2": .03, "Ar": .04}).values()), 1)


def test_molar_volume_and_flow():
    assert close(g.R * g.ZERO / g.ATM, 0.022414, 1e-5)
    assert close(g.normal_flow(1), 80.69, 1e-4)
    # there and back: 60 m3/h at 20 C and 1 atm -> x 273.15 / 293.15
    assert close(g.normal_flow(g.molar_flow(60, g.ATM, 293.15)), 60 * 273.15 / 293.15, 1e-9)


def test_pressure_from_simulated_impacts():
    """Second route to PV = nRT: random molecules bounce between two walls 1 m apart. The momentum
    given to one wall is summed impact by impact; the formula N m v2 / 3V is not used."""
    rnd = random.Random(4)
    m, T, n = g.M["N2"] / g.C["avogadro_constant"], 300.0, 40000
    kB = g.R / g.C["avogadro_constant"]
    impulse, time = 0.0, 0.05
    for _ in range(n):
        vx = abs(rnd.gauss(0, math.sqrt(kB * T / m)))
        x = rnd.random()                                    # start anywhere, move towards the wall
        path = vx * time - (1 - x)
        hits = 0 if path < 0 else 1 + int(path / 2)
        impulse += hits * 2 * m * vx
    assert close(impulse / time, n * kB * T, 0.015)         # P V with V = 1 m3, wall 1 m2


def test_altitude_against_slices():
    """Sum the weight of 1 m slices instead of using the integrated formula."""
    P = g.ATM
    for h in range(1790):
        T = 288.15 - 0.0065 * (h + .5)
        P -= P * g.C["molar_mass_dry_air"] / (g.R * T) * 9.80665
    assert close(P, g.pressure_at(1790), 1e-4)
    assert close(g.pressure_at(1790) / g.ATM, 0.8052, 1e-4)


def test_van_der_waals_critical_point_and_limit():
    v, T, d = 3 * g.VDW_B, g.TC, 1e-7
    assert close(g.vdw_pressure(v, T), g.PC, 1e-9)
    slope = (g.vdw_pressure(v + d, T) - g.vdw_pressure(v - d, T)) / (2 * d)
    assert abs(slope * v / g.PC) < 1e-4
    first = 1 + (g.VDW_B - g.VDW_A / (g.R * 293.15)) * 1e5 / (g.R * 293.15)
    assert close(g.vdw_z(1e5, 293.15), first, 1e-5)


def test_nist_table():
    z = dict(g.nist("o2"))
    assert close(z[150], 150e5 / (6573.5 * 8.314462618 * 293.15), 1e-9)
    assert 0.98 < z[2] <= 1


def test_uncertainty_by_random_numbers():
    """The rule of squares against 100 000 random draws of the whole formula."""
    rnd = random.Random(1)
    x = [g.oxygen_flow(rnd.gauss(12, .24), rnd.gauss(601325, 1e4), rnd.gauss(308.15, 2), rnd.gauss(.93, .005))
         for _ in range(100000)]
    mean = sum(x) / len(x)
    s = math.sqrt(sum((v - mean) ** 2 for v in x) / (len(x) - 1))
    n, u, *_ = g.offers()["A"]
    assert close(s, u, .02) and close(mean, n, 1e-3)


def test_offers_and_argon_agree():
    o = g.offers()
    assert o["A"][0] > o["B"][0] > o["C"][0] > o["A, if 5 bar is absolute"][0]
    assert o["B"][2] > o["C"][2] > o["A"][2]                # the printed numbers rank the other way
    assert close(o["C"][0], argon.purity(g.Y["O2"], g.Y["Ar"], g.Y["N2"], 1) * 54 / 80.69, 1e-4)


def test_normal_flow_of_moist_gas_by_counting():
    """Count all moles in 100 m3, take away the moles of water, then use 22.414 L/mol."""
    moles = g.ATM * 100 / (g.R * 308.15) - 2814.5 * 100 / (g.R * 308.15)
    assert close(g.normal_flow_dry(100, g.ATM, 308.15, 2814.5), moles * 0.022414, 1e-4)
    assert close(g.normal_flow_dry(100, g.ATM, 308.15, 0), g.normal_flow(g.molar_flow(100, g.ATM, 308.15)), 1e-9)


def test_wet_basis_sums_to_one():
    y = {k: v / sum(g.Y.values()) for k, v in g.Y.items()}
    assert math.isclose(sum(g.wet(v, .03) for v in y.values()) + .03, 1)
