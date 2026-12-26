"""Chapter 16: put one fault at a time into a COPY of column.py and see which test notices.

    python companion/ch16/faults16.py

The file companion/psa/column.py is read, changed in memory and run as another module. Each test
compares with a value calculated here from the inputs, never with a value of the simulator.
"""
from __future__ import annotations

import dataclasses
import os
import sys
import types
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
import psa.breakthrough                                             # noqa: E402,F401
import psa.column as original                                        # noqa: E402
from column16 import BED, FLOW, NO_HEAT, P, REAL, T0, save           # noqa: E402
from exact16 import TRACE, KAPPA, FEED, LENGTH, PRESSURE, exact      # noqa: E402
from psa.parameters import AIR, CP, R, T_REF                         # noqa: E402

bt = sys.modules["psa.breakthrough"]          # the name in the package is the function

FAULTS = [
    ("none", []),
    ("1 % of the gas lost at faces", [("gain[:, 1:] += F", "gain[:, 1:] += 0.99 * F")]),
    ("gas in the pores forgotten", [("self.eps = bed.eps_b + (1 - bed.eps_b) * sorbent.eps_p", "self.eps = bed.eps_b")]),
    ("pellet density as bed density", [("self.rho_b = (1 - bed.eps_b) * sorbent.pellet_density",
                                        "self.rho_b = sorbent.pellet_density")]),
    ("rate k twice too large", [("k = np.asarray(s.fixed_k)[:, None]", "k = 2 * np.asarray(s.fixed_k)[:, None]")]),
    ("sign of the heat reversed", [("self.heat = np.asarray(sorbent.heat)", "self.heat = -np.asarray(sorbent.heat)"),
                                   ("self.HR = self.heat[:, None] / R", "self.HR = -self.heat[:, None] / R")]),
    ("friction ten times too small", [("mob = ph.ergun_mobility(", "mob = 10 * ph.ergun_mobility(")]),
]
TESTS = ("moles", "energy", "empty", "shock", "exact", "warming", "friction")


def mutant(changes):
    with open(original.__file__, encoding="utf-8") as fh:
        text = fh.read()
    for old, new in changes:
        if text.count(old) != 1:
            raise ValueError(f"{text.count(old)} times in column.py: {old}")
        text = text.replace(old, new)
    m = types.ModuleType("psa._mutant")
    m.__package__ = "psa"
    sys.modules["psa._mutant"] = m
    exec(compile(text, "mutant", "exec"), m.__dict__)
    return m


def battery(changes):
    """Relative error of the seven tests for one version of column.py."""
    m = mutant(changes)
    keep = bt.Column, bt.Port
    bt.Column, bt.Port = m.Column, m.Port
    try:
        out = {}
        eps = BED.eps_b + (1 - BED.eps_b) * REAL.eps_p               # from the inputs
        rho = (1 - BED.eps_b) * REAL.pellet_density
        go = bt.breakthrough
        smooth = dataclasses.replace(BED, peclet=1e9)
        # 1, 2: what went in = what went out + what stayed
        full = go(REAL, BED, FLOW, P=P, T=T0, t_end=20, cells=24)
        out["moles"] = np.abs(full.moles_in - full.moles_out - full.column.moles() + full.moles_start).max() / full.moles_in.sum()
        c = m.Column(REAL, Bed5, 5)
        c.fill(1e5, AIR, T_REF)
        e0, m0, q0 = c.energy(), c.moles(), c.q.mean(1).copy()
        port, t, dt = m.Port(0, P=5e5, y=AIR, T=T_REF, C=1e-4, way=1), 0.0, 1e-3
        while t < 40:
            done, dt = c.step(min(dt, 0.05), [port])
            t += done
        rise = c.T.mean() - T_REF
        heat = rho * (np.array(REAL.heat) @ (c.q.mean(1) - q0)) * Bed5.length
        out["energy"] = abs(c.energy() - e0 - port.energy) / heat
        # 3: without adsorption the gas is only displaced
        x = go(dataclasses.replace(REAL, qmax=1e-12, cp=NO_HEAT), smooth, 20.0, AIR, (0, 1, 0), 3e5, T=T0, t_end=12, cells=60,
               dt_max=0.02)
        t_half = np.interp(AIR[0] / 2, x.y_out[0], x.t)
        out["empty"] = abs(t_half * 20.0 * R * T0 / 3e5 / eps - 1)
        # 4: nitrogen held at the end / nitrogen fed per second
        s = dataclasses.replace(REAL, cp=NO_HEAT)
        x = go(s, smooth, FLOW, P=P, T=T0, t_end=60, cells=24)
        b = [REAL.b0[i] * np.exp(REAL.heat[i] / (R * T0)) for i in (0, 1)]
        pn, po = AIR[0] * P, (1 - AIR[0]) * P
        q = REAL.qmax * b[0] * pn / (1 + b[0] * pn + b[1] * po)
        t_st = (eps * pn / (R * T0) + rho * q) / (FLOW * AIR[0])
        out["shock"] = abs((x.moles_in[0] - x.moles_out[0]) / (FLOW * AIR[0]) / t_st - 1)
        # 5: the exact front of a trace, mean error of the curve
        s = dataclasses.replace(REAL, cp=NO_HEAT, fixed_k=(KAPPA,) * 3)
        x = go(s, dataclasses.replace(smooth, length=LENGTH), FEED, (TRACE, 1 - TRACE, 0), (0, 1, 0), PRESSURE, T=T_REF,
               t_end=430, cells=24)
        b = [REAL.b0[i] * np.exp(REAL.heat[i] / (R * T_REF)) for i in (0, 1)]
        a, u = REAL.qmax * b[0] * R * T_REF / (1 + b[1] * PRESSURE), FEED * R * T_REF / PRESSURE
        ts = np.linspace(100, 420, 65)
        want = [exact(KAPPA * rho * a / u, KAPPA * (t - eps / u)) for t in ts]
        out["exact"] = np.abs(np.interp(ts, x.t, x.y_out[0]) / TRACE - want).mean()
        # 6: warming of a closed bed = heat of adsorption / capacity
        out["warming"] = abs(rise * rho * (REAL.cp + CP @ c.q.mean(1)) * Bed5.length / heat - 1)
        # 7: Ergun by hand over the middle half
        x = go(dataclasses.replace(REAL, qmax=1e-12, cp=NO_HEAT), BED, 40.0, AIR, AIR, 3e5, T=T0, t_end=10, cells=40)
        e, d = BED.eps_b, REAL.d_p
        u, dens = 40.0 * R * T0 / x.column.P[20], 0.0289647 * x.column.P[20] / (R * T0)
        want = 150 * 1.84e-5 * (T0 / 298.15) ** 0.7 * (1 - e) ** 2 * u / (e ** 3 * d ** 2) + 1.75 * dens * (1 - e) * u * u / (e ** 3 * d)
        out["friction"] = abs((x.column.P[10] - x.column.P[30]) / (20 * x.column.dz) / want - 1)
        return {k: float(v) for k, v in out.items()}
    finally:
        bt.Column, bt.Port = keep


Bed5 = dataclasses.replace(BED, length=0.5)
ALLOWED = dict(moles=1e-9, energy=1e-9, empty=0.02, shock=0.01, exact=0.015, warming=0.15, friction=0.02)


def job(i):
    return battery(FAULTS[i][1])


def main():
    with ProcessPoolExecutor(6) as pool:
        rows = list(pool.map(job, range(len(FAULTS))))
    L = ["relative error of each test; * = above the limit in the last row", f"{'':31s}" + "".join(f"{t:>9}" for t in TESTS[:4]),
         f"{'':31s}" + "".join(f"{t:>9}" for t in TESTS[4:])]
    for (name, _), r in zip(FAULTS, rows):
        cell = [f"{r[t]:8.1e}" + ("*" if r[t] > ALLOWED[t] else " ") for t in TESTS]
        L += [f"{name:31s}" + "".join(cell[:4]), f"{'':31s}" + "".join(cell[4:])]
    L += [f"{'limit':31s}" + "".join(f"{ALLOWED[t]:8.1e} " for t in TESTS[:4]), f"{'':31s}" + "".join(f"{ALLOWED[t]:8.1e} " for t in TESTS[4:])]
    save("faults", L)
    return rows


if __name__ == "__main__":
    main()
