"""Chapter 44: the simulator runs from which the surrogate is fitted.

    python companion/ch44/runs44.py [processes]     (about half an hour; rarely needed)

Each run changes six inputs of the base case of companion/psa at once and asks for
the product flow at which the product has 93 % O2. The runs are kept in
data/runs.csv; every other program of the chapter reads that file only.
"""
from __future__ import annotations

import csv
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(name, "1")

import numpy as np                                        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
RUNS = os.path.join(HERE, "data", "runs.csv")

# name, low, high, logarithmic scale
FACTORS = [
    ("a", 0.75, 1.05, False),       # share of the saturation loading that is left
    ("f_o", 1.0, 2.4, True),        # b of O2 and Ar / its pure-gas value
    ("f_k", 0.4, 2.5, True),        # rate of the pellet diffusion / base value
    ("t_feed", 283.15, 328.15, False),      # K
    ("p_amb", 78.0, 102.0, False),          # kPa, absolute
    ("p_gauge", 450.0, 550.0, False),       # kPa above ambient
]
BASE = {"a": 1.0, "f_o": 1.0, "f_k": 1.0, "t_feed": 298.15, "p_amb": 101.325,
        "p_gauge": 600.0 - 101.325}
FIT, TEST = 72, 12


def scale(unit):
    """Point of the unit cube -> dictionary of physical inputs."""
    out = {}
    for u, (name, lo, hi, log) in zip(unit, FACTORS):
        out[name] = lo * (hi / lo) ** u if log else lo + u * (hi - lo)
    return out


def plan():
    from scipy.stats import qmc
    a = qmc.LatinHypercube(len(FACTORS), seed=44, optimization="random-cd").random(FIT)
    b = qmc.LatinHypercube(len(FACTORS), seed=4401, optimization="random-cd").random(TEST)
    jobs = [("base", BASE)]
    jobs += [("fit", scale(u)) for u in a] + [("test", scale(u)) for u in b]
    return jobs


def run(x, cells=20, halves=160, fine=False):
    """One steady cycle at 93 % O2. Returns recovery, product flow, purity, steady."""
    from psa import Cycle, Sorbent, simulate, simulate_fine
    s = Sorbent()
    s = Sorbent(qmax=s.qmax * x["a"], b0=(s.b0[0], s.b0[1] * x["f_o"], s.b0[2] * x["f_o"]),
                tortuosity=s.tortuosity / x["f_k"])
    p = 1000 * x["p_amb"]
    cy = Cycle(purity=0.93, sorbent=s, T_feed=x["t_feed"], P_ambient=p, P_waste=p,
               P_feed=p + 1000 * x["p_gauge"])
    r = simulate_fine(cy) if fine else simulate(cy, cells=cells, halves=halves, tol=6e-4)
    return r.recovery, r.product, r.purity, r.steady


def job(item):
    kind, x = item
    t = time.perf_counter()
    return kind, x, run(x), time.perf_counter() - t


def main(processes=8):
    names = [f[0] for f in FACTORS]
    done = 0
    with open(RUNS, "w", encoding="utf-8", newline="") as fh, ProcessPoolExecutor(processes) as pool:
        out = csv.writer(fh)
        out.writerow(["kind"] + names + ["recovery", "product", "purity", "steady"])
        for f in as_completed([pool.submit(job, j) for j in plan()]):
            kind, x, r, sec = f.result()
            out.writerow([kind] + [f"{x[n]:.6g}" for n in names]
                         + [f"{r[0]:.6f}", f"{r[1]:.6f}", f"{r[2]:.6f}", int(r[3])])
            fh.flush()
            done += 1
            print(done, kind, [round(v, 3) for v in x.values()], [round(float(v), 4) for v in r],
                  round(sec), flush=True)


def longer(item):
    i, x = item
    return i, run(x, halves=700)


def refine(processes=8):
    """The runs that had not passed the test of a steady cycle, with up to 700 half
    cycles. data/runs_long.csv keeps what is done, so a stopped call goes on later."""
    path = RUNS.replace("runs.csv", "runs_long.csv")
    with open(RUNS, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    names = [f[0] for f in FACTORS]
    done = set()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            done = {line.split(",")[0] for line in fh}
    todo = [(r["a"], {n: float(r[n]) for n in names}) for r in rows
            if r["steady"] == "0" and r["a"] not in done]
    todo.sort(key=lambda j: j[1]["f_k"])       # the slowest zeolite first
    with ProcessPoolExecutor(processes) as pool, open(path, "a", encoding="utf-8",
                                                      newline="") as fh:
        for f in as_completed([pool.submit(longer, j) for j in todo]):
            i, r = f.result()
            fh.write(f"{i},{r[0]:.6f},{r[1]:.6f},{r[2]:.6f},{int(r[3])}\n")
            fh.flush()
            print(i, [round(float(v), 4) for v in r], flush=True)


def merge():
    """data/runs_short.csv with the longer runs in the place of the unsteady ones."""
    with open(RUNS.replace("runs.csv", "runs_long.csv"), encoding="utf-8") as fh:
        new = {q[0]: q[1:] for q in csv.reader(fh)}
    with open(RUNS.replace("runs.csv", "runs_short.csv"), encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    for r in rows[1:]:
        r[-4:] = new.get(r[1], r[-4:])
    with open(RUNS, "w", encoding="utf-8", newline="") as fh:
        csv.writer(fh).writerows(rows)


if __name__ == "__main__":
    n = int(sys.argv[1]) if sys.argv[1:] and sys.argv[1].isdigit() else 8
    {"refine": lambda: refine(n), "merge": merge}.get(sys.argv[-1], lambda: main(n))()
