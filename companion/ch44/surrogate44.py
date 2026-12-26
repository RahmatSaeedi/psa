"""Chapter 44: a second-degree polynomial in place of the simulator.

    python companion/ch44/surrogate44.py

Product flow and recovery of data/runs.csv are fitted by least squares with the 28
terms 1, z_i, z_i^2, z_i z_j of the six scaled inputs (-1 <= z <= 1). The diffusion
enters through 1/f_k, the resistance, because the outputs bend much less with it.
"""
from __future__ import annotations

import csv
import os
import sys
import textwrap
from functools import lru_cache

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read, write_output                       # noqa: E402
from ch44.runs44 import BASE, FACTORS, RUNS                    # noqa: E402

NAMES = [f[0] for f in FACTORS]
OUT = ("product", "recovery")


@lru_cache
def table():
    with open(RUNS, encoding="utf-8") as fh:
        return [{k: v if k == "kind" else float(v) for k, v in r.items()}
                for r in csv.DictReader(fh)]


def good(r, kind):
    """Runs that reached 93 % within 0.1 point; `steady` in the file is a harder test."""
    return r["kind"] == kind and abs(r["purity"] - 0.93) < 0.001


# [start: fit]
def scaled(x):
    """Six physical inputs -> z between -1 and 1; f_k as the resistance 1/f_k."""
    z = []
    for name, lo, hi, _ in FACTORS:
        v = np.asarray(x[name], float)
        if name == "f_k":
            v, lo, hi = 1 / v, 1 / hi, 1 / lo
        z.append(2 * (v - lo) / (hi - lo) - 1)
    return z


def terms(z):
    """The 28 columns: 1, z_i, z_i z_j (j = i gives the squares)."""
    n = len(z)
    z = np.broadcast_arrays(*z)
    cols = [np.ones_like(z[0])] + list(z)
    cols += [z[i] * z[j] for i in range(n) for j in range(i, n)]
    return np.stack(cols, axis=-1)


@lru_cache
def coefficients(name, kind="fit"):
    """Least squares: the c that solves (X'X) c = X'y."""
    rows = [r for r in table() if good(r, kind)]
    X = terms(scaled({n: [r[n] for r in rows] for n in NAMES}))
    y = np.array([r[name] for r in rows])
    return np.linalg.solve(X.T @ X, X.T @ y)


def predict(name, x):
    z, c = scaled(x), coefficients(name)
    n, y, k = len(z), c[0], len(z) + 1
    for i in range(n):                         # c0 + sum z_i (c_i + sum c_ij z_j)
        inner = c[1 + i]
        for j in range(i, n):
            inner = inner + c[k] * z[j]
            k += 1
        y = y + z[i] * inner
    return y
# [end: fit]


def errors(name, kind):
    """Relative errors (surrogate / simulator - 1) on the runs of one kind."""
    rows = [r for r in table() if good(r, kind)]
    x = {n: np.array([r[n] for r in rows]) for n in NAMES}
    return predict(name, x) / np.array([r[name] for r in rows]) - 1


def linear_only(name):
    """The same fit with the 7 terms 1, z_i; error on the test runs."""
    fit = [r for r in table() if good(r, "fit")]
    test = [r for r in table() if good(r, "test")]

    def X(rows):
        return terms(scaled({n: [r[n] for r in rows] for n in NAMES}))[:, :7]
    c = np.linalg.lstsq(X(fit), np.array([r[name] for r in fit]), rcond=None)[0]
    return X(test) @ c / np.array([r[name] for r in test]) - 1


def other_variable(name, how):
    """rms errors (fit, test) when f_k enters through how(f_k), not through 1/f_k."""
    def X(rows):
        z = scaled({n: [r[n] for r in rows] for n in NAMES})
        k = NAMES.index("f_k")
        lo, hi = how(FACTORS[k][1]), how(FACTORS[k][2])
        z[k] = 2 * (how(np.array([r["f_k"] for r in rows])) - lo) / (hi - lo) - 1
        return terms(z)
    fit, test = ([r for r in table() if good(r, k)] for k in ("fit", "test"))
    c = np.linalg.lstsq(X(fit), np.array([r[name] for r in fit]), rcond=None)[0]
    return [rms(X(rows) @ c / np.array([r[name] for r in rows]) - 1) for rows in (fit, test)]


def longer_runs():
    """Output after up to 700 half cycles / output after 160, runs that were unsteady."""
    data = [os.path.join(HERE, "data", f"runs_{k}.csv") for k in ("short", "long")]
    with open(data[0], encoding="utf-8") as fh:
        short = {r["a"]: r for r in csv.DictReader(fh)}
    with open(data[1], encoding="utf-8") as fh:
        long = [r for r in csv.reader(fh)]
    return np.array([[float(r[2]) / float(short[r[0]]["product"]),
                      float(r[1]) / float(short[r[0]]["recovery"]),
                      abs(float(short[r[0]]["purity"]) - 0.93)] for r in long])


def grid_factor():
    """Fine grid / fast grid for the base case, product flow and recovery."""
    b = [r for r in table() if r["kind"] == "base"][0]
    return read("psa", "product_flow") / b["product"], read("psa", "recovery") / b["recovery"]


def save(name, lines):
    """Folds lines that are too wide for the printed page."""
    out = []
    for s in lines:
        out += textwrap.wrap(s, 76, subsequent_indent="    ", drop_whitespace=True,
                             replace_whitespace=False) if len(s) > 78 else [s]
    write_output(__file__, name, out)


def rms(e):
    return float(np.sqrt(np.mean(np.square(e))))


def report():
    rows = table()
    out = [f"runs: {sum(r['kind'] == 'fit' for r in rows)} for the fit, "
           f"{sum(r['kind'] == 'test' for r in rows)} kept for the test; "
           f"not fully steady: {sum(r['steady'] == 0 for r in rows)}, purity off by more than "
           f"0.1 point: {sum(abs(r['purity'] - 0.93) >= 0.001 for r in rows)}",
           f"terms 1 + 6 + 6 + 15 = {terms(scaled(BASE)).shape[-1]}", ""]
    for n in OUT:
        ef, et, lin = errors(n, "fit"), errors(n, "test"), linear_only(n)
        v = [r[n] for r in rows]
        out += [f"{n}: runs from {min(v):.3f} to {max(v):.3f}",
                f"  rms error, fit runs {100 * rms(ef):.2f} %, test runs "
                f"{100 * rms(et):.2f} %, largest {100 * max(abs(et)):.2f} %",
                f"  straight line only (7 terms): test {100 * rms(lin):.2f} %, largest "
                f"{100 * max(abs(lin)):.2f} %",
                f"  base case: simulator {[r for r in rows if r['kind'] == 'base'][0][n]:.4f}"
                f", surrogate {float(predict(n, BASE)):.4f}"]
        c = coefficients(n)
        out.append("  c0 " + f"{c[0]:+.4f}; first degree: "
                   + ", ".join(f"{m} {v:+.4f}" for m, v in zip(NAMES[:3], c[1:4])))
        out.append("     " + ", ".join(f"{m} {v:+.4f}" for m, v in zip(NAMES[3:], c[4:7])))
        big = np.argsort(-abs(c[7:]))[:4]
        pairs = [(i, j) for i in range(6) for j in range(i, 6)]
        out.append("  largest of second degree: " + ", ".join(
            f"{NAMES[pairs[k][0]]}*{NAMES[pairs[k][1]]} {c[7 + k]:+.4f}" for k in big[:2]))
        out.append("     " + ", ".join(
            f"{NAMES[pairs[k][0]]}*{NAMES[pairs[k][1]]} {c[7 + k]:+.4f}" for k in big[2:]))
    for label, how in (("f_k", lambda v: v), ("ln f_k", np.log), ("1/f_k", lambda v: 1 / v)):
        e = other_variable("product", how)
        out.append(f"product, diffusion entered as {label}: rms error fit {100 * e[0]:.2f} %, "
                   f"test {100 * e[1]:.2f} %")
    g = grid_factor()
    out += ["", f"fine grid / fast grid, base case: product {g[0]:.4f}, recovery {g[1]:.4f}"]
    L = longer_runs()
    out.append(f"{len(L)} runs unsteady after 160 half cycles, purity within "
               f"{L[:, 2].max():.4f} of 0.93; longer runs / short runs:")
    for j, name in enumerate(("product", "recovery")):
        d = abs(L[:, j] - 1)
        out.append(f"  {name}: median change {100 * np.median(d):.1f} %, above 3 %: "
                   f"{(d > 0.03).sum()}, largest {100 * d.max():.1f} %")
    save("c_surrogate", out)


if __name__ == "__main__":
    report()
