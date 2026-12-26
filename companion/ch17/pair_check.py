"""Chapter 17, lesson i: do the sensitivities add up?

    python companion/ch17/pair_check.py      (some minutes, fast grid)

Three inputs are changed at the same time and the product flow is
compared with the one that the single sensitivities predict.
"""
import dataclasses
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from psa.cycle import simulate                                 # noqa: E402
from psa.parameters import Cycle                               # noqa: E402


def changed(m):
    """Capacity, O2 affinity and low pressure multiplied together."""
    cy = Cycle(purity=0.93)
    s = cy.sorbent
    s = dataclasses.replace(
        s, qmax=s.qmax * m["qmax"],
        b0=(s.b0[0], s.b0[1] * m["bO"], s.b0[2] * m["bO"]))
    return dataclasses.replace(cy, sorbent=s,
                               P_waste=cy.P_waste * m["P_waste"])


SETS = ({"qmax": 0.9, "bO": 1.1, "P_waste": 1.1},
        {"qmax": 1.1, "bO": 0.9, "P_waste": 0.9})


def one(m):
    r = simulate(changed(m), halves=400)
    return dict(change=m, product=float(r.product),
                purity=float(r.purity), steady=bool(r.steady))


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        out = list(pool.map(one, SETS))
    with open(os.path.join(HERE, "pair_check.json"), "w",
              encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
