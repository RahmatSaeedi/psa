"""Chapter 17, lessons e, f and i: the base case and what changes it.

    python companion/ch17/base_sweeps.py          (several minutes)

Fast grid. (1) One input at a time, 10 % down and 10 % up: the product
flow at 93 % O2 and the recovery. (2) Purity against product flow.
(3) The time step. Results are kept in base_sweeps.json.
"""
import dataclasses
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from psa.cycle import simulate                                 # noqa: E402
from psa.parameters import Cycle                               # noqa: E402

STORE = os.path.join(HERE, "base_sweeps.json")
FLOWS = (1.2, 1.5, 1.7, 1.85, 1.95, 2.06, 2.15, 2.25, 2.4, 2.7)
STEPS = (0.1, 0.05, 0.025)
INPUTS = ("qmax", "bN", "bO", "rate", "Pe", "d_p", "cp", "eps_b",
          "P_feed", "P_waste", "t_ad", "C_purge", "C_waste", "C_eq")


def scaled(name, x):
    """The base case at 93 % with one input multiplied by x."""
    cy = Cycle(purity=0.93)
    s, b = cy.sorbent, cy.bed
    rep = dataclasses.replace
    if name == "qmax":
        return rep(cy, sorbent=rep(s, qmax=s.qmax * x))
    if name == "bN":
        return rep(cy, sorbent=rep(s, b0=(s.b0[0] * x, *s.b0[1:])))
    if name == "bO":
        return rep(cy, sorbent=rep(s, b0=(s.b0[0], s.b0[1] * x,
                                          s.b0[2] * x)))
    if name == "rate":
        return rep(cy, sorbent=rep(s, tortuosity=s.tortuosity / x))
    if name == "d_p":
        return rep(cy, sorbent=rep(s, d_p=s.d_p * x))
    if name == "cp":
        return rep(cy, sorbent=rep(s, cp=s.cp * x))
    if name == "Pe":
        return rep(cy, bed=rep(b, peclet=b.peclet * x))
    if name == "eps_b":
        return rep(cy, bed=rep(b, eps_b=b.eps_b * x))
    return rep(cy, **{name: getattr(cy, name) * x})


def short(r):
    return dict(purity=r.purity, Ar=r.Ar, recovery=r.recovery,
                product=r.product, feed=r.feed, T_max=r.T_max,
                T_min=r.T_min, steady=bool(r.steady), halves=r.halves)


def one(job):
    kind, name, x = job
    if kind == "input":
        r = simulate(scaled(name, x), halves=400)
    elif kind == "flow":
        r = simulate(Cycle(product_flow=x), halves=400)
    else:
        r = simulate(Cycle(purity=0.93), halves=200, dt_max=x)
    return short(r)


def main():
    jobs = [("input", n, x) for n in INPUTS for x in (0.9, 1.1)]
    jobs += [("flow", "", f) for f in FLOWS]
    jobs += [("step", "", d) for d in STEPS]
    with ProcessPoolExecutor(8) as pool:
        out = list(pool.map(one, jobs))
    keep = {f"{k}|{n}|{x}": v for (k, n, x), v in zip(jobs, out)}
    with open(STORE, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(keep, fh, indent=1)
        fh.write("\n")
    for k, v in keep.items():
        print(k, {a: round(b, 4) for a, b in v.items()})


if __name__ == "__main__":
    main()
