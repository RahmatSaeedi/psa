"""Chapter 19: sodium zeolite 13X as measured, and the equilibrium comparison
with the lithium zeolite of chapter 9.

    python companion/ch19/sorbents.py          # seconds

Data: Jaschik et al. 2020, Data in Brief 30, 105638, Tables 2 and 3 (13X Grace,
2 mm beads, 293, 313, 333 K, up to 5 bar). The fit is ours: one q_max for both
gases, b = b0 exp(Q / RT), the form that the simulator companion/psa needs.
"""
from __future__ import annotations

import csv
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq, least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import ROOT, constant, write_output  # noqa: E402

R = constant("gas_constant")
ATM = 101325.0
Y_N, Y_O = constant("air_nitrogen"), constant("air_oxygen")
T0 = 296.15                                       # K, as in chapter 9
PH_N, PH_O = 5.0, 5.0 * Y_O / Y_N                 # atm, cycle of chapter 9
PL_N, PL_O = 0.8, 0.2


def points():
    with open(os.path.join(HERE, "data", "jaschik2020.csv")) as fh:
        return [(r["gas"], float(r["T"]), float(r["p"]), float(r["q"]))
                for r in csv.DictReader(fh)]


def fit():
    """q_max (mol/kg), b0 (1/bar) and Q (J/mol) of N2 and O2."""
    data = points()
    gas = np.array([0 if g == "N2" else 1 for g, *_ in data])
    T, p, q = (np.array([d[i] for d in data]) for i in (1, 2, 3))

    def model(x):
        b = np.exp(x[1 + gas]) * np.exp(
            1e4 * x[3 + gas] / R * (1 / T - 1 / 313.0))
        return x[0] * b * p / (1 + b * p)
    s = least_squares(lambda x: (model(x) - q) / (0.02 + q),
                      [3.5, -2.5, -3.5, 1.8, 1.4])
    x = s.x
    heat = 1e4 * x[3:5]
    b0 = np.exp(x[1:3]) * np.exp(-heat / (R * 313.0))
    return x[0], b0, heat, model(x) - q, q


class Zeolite:
    """One q_max, b in 1/atm at temperature T; p in atm, q in mol/kg."""

    def __init__(self, name, qmax, b0_atm, heat, cp):
        self.name, self.qmax, self.b0, self.heat, self.cp = (
            name, qmax, b0_atm, heat, cp)

    def b(self, i, T=T0):
        return self.b0[i] * math.exp(self.heat[i] / (R * T))

    def q(self, pN, pO, T=T0):
        x, y = self.b(0, T) * pN, self.b(1, T) * pO
        return self.qmax * x / (1 + x + y), self.qmax * y / (1 + x + y)

    # [start: swing]
    def swing(self):
        """Working capacities between the two gases of chapter 9; the bed is
        warm after adsorption and cold after regeneration (heat balance)."""
        def left(dT):
            qH = self.q(PH_N, PH_O, T0 + dT / 2)
            qL = self.q(PL_N, PL_O, T0 - dT / 2)
            dN, dO = qH[0] - qL[0], qH[1] - qL[1]
            heat = self.heat[0] * dN + self.heat[1] * dO
            return self.cp * dT - heat, (dN, dO)
        dT = brentq(lambda x: left(x)[0], 0.0, 60.0)
        return dT, left(dT)[1]
    # [end: swing]


def with_selectivity(z, alpha):
    if alpha:                                     # value wanted at T0
        z.b0[1] *= z.b(0) / z.b(1) / alpha
    return z


def lithium(alpha=None):
    b0 = [constant("lilsx_n2_b0") * ATM / 1000,
          constant("lilsx_o2_b0") * ATM / 1000]
    heat = [constant("lilsx_n2_heat"), constant("lilsx_o2_heat")]
    z = Zeolite("LiLSX", constant("lilsx_saturation"), b0, heat,
                1000 * constant("lilsx_heat_capacity"))
    return with_selectivity(z, alpha)


def sodium(alpha=None):
    qmax, b0, heat, _, _ = fit()
    z = Zeolite("NaX", qmax, list(b0 * ATM / 1e5), list(heat),
                1000 * constant("nax_heat_capacity"))
    return with_selectivity(z, alpha)


def loss(dN, dO):
    """Share of the feed oxygen lost from the surface (chapter 9)."""
    return dO * Y_N / (dN * Y_O)


def index(dN, dO):
    """Useful capacity: the mass of zeolite for one product flow goes as
    1 / index."""
    return dN * (1 - loss(dN, dO))


def main():
    qmax, b0, heat, miss, q = fit()
    rows = [f"fit to {len(q)} points: q_max {qmax:.3f} mol/kg",
            f"b0  N2 {b0[0]:.4e}  O2 {b0[1]:.4e} 1/bar;"
            f"  Q  N2 {heat[0]:.0f}  O2 {heat[1]:.0f} J/mol",
            f"largest miss {np.abs(miss).max():.3f} mol/kg; mean"
            f" {100 * np.mean(np.abs(miss) / q):.1f} % of the value"]
    both = (lithium(), sodium())
    for z in both:
        rows.append(f"{z.name}: q_max {z.qmax:.3f}, b_N {z.b(0):.4f},"
                    f" b_O {z.b(1):.4f} 1/atm at 23 C, selectivity"
                    f" {z.b(0) / z.b(1):.2f}")
    out = []
    for z in both + (lithium(5.1), sodium(2.13)):
        a, r = z.q(PH_N, PH_O), z.q(PL_N, PL_O)
        d = a[0] - r[0], a[1] - r[1]
        dT, w = z.swing()
        rows += [f"{z.name}, selectivity {z.b(0) / z.b(1):.2f}",
                 f"  23 C: N2 {a[0]:.4f} -> {r[0]:.4f}, O2 {a[1]:.4f} ->"
                 f" {r[1]:.4f}; dq_N {d[0]:.4f} dq_O {d[1]:.4f}",
                 f"  loss {loss(*d):.3f}, useful {index(*d):.4f} mol/kg",
                 f"  with the heat: dT {dT:.1f} K, dq_N {w[0]:.4f} dq_O"
                 f" {w[1]:.4f}, loss {loss(*w):.3f}, useful {index(*w):.4f}"]
        out.append((loss(*w), index(*w)))
    rows += [f"mass NaX / LiLSX {out[0][1] / out[1][1]:.2f}; at the"
             f" selectivities of mixtures {out[2][1] / out[3][1]:.2f}",
             f"feed air NaX / LiLSX {(1 - out[0][0]) / (1 - out[1][0]):.2f};"
             f" mixtures {(1 - out[2][0]) / (1 - out[3][0]):.2f}"]
    write_output(__file__, "a_equilibrium", rows)
    folder = os.path.join(ROOT, "diagrams", "data")
    li, na = both
    with open(os.path.join(folder, "ch19-isotherms.csv"), "w",
              newline="\n") as fh:
        fh.write("p,liN,liO,naN,naO\n")
        for k in range(0, 121):
            p = k / 20
            fh.write(f"{p},{li.q(p, 0)[0]:.4f},{li.q(0, p)[1]:.4f},"
                     f"{na.q(p, 0)[0]:.4f},{na.q(0, p)[1]:.4f}\n")
    with open(os.path.join(folder, "ch19-points.csv"), "w",
              newline="\n") as fh:
        fh.write("p,q,q20,pa\n")
        for g, T, p, q in points():               # carried from 20 to 23 C
            i = 0 if g == "N2" else 1
            if T == 293:
                x = p * 1e5 / ATM
                pair = (x, 0) if i == 0 else (0, x)
                f = na.q(*pair)[i] / na.q(*pair, 293.0)[i]
                fh.write(f"{x:.3f},{q * f:.4f},{q},{p}\n")


if __name__ == "__main__":
    main()
