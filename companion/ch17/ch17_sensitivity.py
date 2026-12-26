"""Chapter 17, lessons i and j: relative sensitivities, the uncertainty of
the product flow, and a bed with uneven flow.

    python companion/ch17/ch17_sensitivity.py   (seconds)

Reads base_sweeps.json and pair_check.json.
"""
import csv
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import write_output                              # noqa: E402

DATA = os.path.join(HERE, "..", "..", "diagrams", "data")
with open(os.path.join(HERE, "base_sweeps.json"), encoding="utf-8") as fh:
    SWEEP = json.load(fh)
FLOW = 33.57                       # Nm3/h, 40 cells, bed of 0.5 m
INPUTS = ("P_waste", "P_feed", "eps_b", "t_ad", "bO", "qmax", "d_p", "cp",
          "C_waste", "bN", "rate", "C_purge", "Pe", "C_eq")
# relative standard uncertainties, percent: assumptions of the book
U = {"bO": 15, "qmax": 10, "rate": 30, "P_waste": 5, "eps_b": 5, "d_p": 10,
     "P_feed": 3, "bN": 10, "cp": 5, "Pe": 50}


def relative(name, what="product"):
    """d ln(result) / d ln(input) from the runs at 0.9 and 1.1."""
    a, b = (SWEEP[f"input|{name}|{x}"][what] for x in (0.9, 1.1))
    return math.log(b / a) / math.log(1.1 / 0.9)


def combine(e, u):
    """Relative standard uncertainty of the result, independent inputs."""
    return math.sqrt(sum((e[k] * u[k])**2 for k in u))


def purity_curve():
    keys = [k for k in SWEEP if k.startswith("flow")]
    pts = sorted((SWEEP[k]["product"], 100 * SWEEP[k]["purity"])
                 for k in keys)
    return np.array(pts).T


def uneven(n, delta):
    """Purity of two halves of a bed that give n(1+delta), n(1-delta)."""
    q, y = purity_curve()
    f = np.interp([n * (1 + delta), n * (1 - delta)], q, y)
    return 0.5 * ((1 + delta) * f[0] + (1 - delta) * f[1]), f


def main():
    e = {k: relative(k) for k in INPUTS}
    out = ["relative sensitivities at 93 % O2, runs at -10 % and +10 %",
           "input     product flow   recovery"]
    for k in INPUTS:
        out.append(f"{k:9s}  {e[k]:+.2f}         "
                   f"{relative(k, 'recovery'):+.2f}")
    total = combine(e, U)
    out += ["", "input     u_i %   e_i u_i %   share %"]
    for k in sorted(U, key=lambda k: -abs(e[k] * U[k])):
        c = e[k] * U[k]
        out.append(f"{k:9s} {U[k]:4d}    {c:+6.1f}     "
                   f"{100 * c * c / total**2:5.1f}")
    out.append(f"combined {total:.1f} %: {FLOW:.1f} +- "
               f"{FLOW * total / 100:.1f} Nm3/h (one standard uncertainty)")
    pairs = json.load(open(os.path.join(HERE, "pair_check.json")))
    base = SWEEP["flow||2.06"]["product"]
    for p in pairs:
        pred = math.prod(v**e[k] for k, v in p["change"].items())
        out.append(f"three at once {p['change']}")
        out.append(f"  product {p['product'] / base - 1:+.3f}, from the"
                   f" sensitivities {pred - 1:+.3f}")
    write_output(__file__, "i_sensitivity", out)
    with open(os.path.join(DATA, "ch17-tornado.csv"), "w",
              newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(("k", "e"))
        for i, k in enumerate(reversed(INPUTS)):
            w.writerow((i, f"{e[k]:.3f}"))

    q, y = purity_curve()
    out = ["product  purity % (fast grid)"]
    out += [f"{a:.2f}     {b:.2f}" for a, b in zip(q, y)]
    for d in (0.05, 0.10, 0.20):
        mix, f = uneven(2.06, d)
        out.append(f"halves {1 + d:.2f} and {1 - d:.2f} of 2.06: purities"
                   f" {f[0]:.1f} and {f[1]:.1f}, together {mix:.2f} %")
    write_output(__file__, "j_uneven", out)


if __name__ == "__main__":
    main()
