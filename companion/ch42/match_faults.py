"""Chapter 42, lesson h: residual vector of today's readings against the signature of
each fault, all from expected/runs.json.

    python companion/ch42/match_faults.py
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output                              # noqa: E402
from ch42.diagnosis import match                               # noqa: E402
from ch42.signatures import load                               # noqa: E402

NAMES = ("purity", "load", "receiver", "bed 1-2", "P low", "swing")
UNCERTAIN = (0.3, 1.0, 0.05, 1.0, 0.01, 1.0)       # assumed for teaching
# signature of a fault = a run with ANOTHER size than today's fault
LIBRARY = {"waste valve, bed 1": "waste 3", "feed valve, bed 1": "feed 3",
           "feed valve, bed 2": "feed 3, bed 2",
           "equalisation valve": "link 2", "dead zeolite": "dead 5",
           "compressor weak": "compressor 0.9", "purge valve half shut": "purge 0.5",
           "waste path blocked": "P_L + 0.1"}
NOISE = (0.1, -0.4, 0.02, -0.5, 0.003, 0.6)        # reading errors put in by hand


def readings(run):
    """The six numbers of one run, in the units of UNCERTAIN."""
    return (run["purity"], min(run["load"], 100.0), run["receiver"],
            100 * (run["feed_1"] - run["feed_2"]) / (run["feed_1"] + run["feed_2"]),
            (run["P_low_1"] + run["P_low_2"]) / 2,
            ((run["T_hot_1"][0] - run["T_cold_1"][0])
             + (run["T_hot_2"][0] - run["T_cold_2"][0])) / 2)


def residuals(run, healthy, noise=(0,) * 6):
    return [(a - b + e) / u for a, b, e, u in
            zip(readings(run), readings(healthy), noise, UNCERTAIN)]


def table(runs, case="waste 3.5", noise=NOISE):
    r = residuals(runs[case], runs["healthy"], noise)
    rows = {}
    for name, key in LIBRARY.items():
        s = residuals(runs[key], runs["healthy"])
        rows[name] = (s, *match(r, s))
    analyser = [1.0, 0, 0, 0, 0, 0]
    rows["analyser only"] = (analyser, *match(r, analyser))
    return r, rows


def main():
    runs = load()
    r, rows = table(runs)
    lines = ["today: " + ", ".join(f"{n} {v + e:.3f}" for n, v, e in zip(
        NAMES, readings(runs["waste 3.5"]), NOISE)),
        "healthy: " + ", ".join(f"{v:.3f}" for v in readings(runs["healthy"]))]
    head = f"{'in units of u':22s}" + "".join(f"{n:>9s}" for n in NAMES)
    lines += ["", head, f"{'today':22s}" + "".join(f"{v:9.1f}" for v in r)]
    for name, (s, size, cos, bad) in rows.items():
        lines.append(f"{name:22s}" + "".join(f"{v:9.1f}" for v in s))
    lines += ["", f"length squared of today {sum(v * v for v in r):.1f};"
              " 95 % point of chi-squared, 5 degrees of freedom: 11.1",
              f"{'':22s}{'size':>8s}{'cosine':>9s}{'misfit':>9s}"]
    for name, (s, size, cos, bad) in rows.items():
        lines.append(f"{name:22s}{size:8.2f}{cos:9.3f}{bad:9.1f}")
    keys = list(rows)
    lines += ["", "pairs of signatures with |cosine| over 0.8:"]
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            c = match(rows[a][0], rows[b][0])[1]
            if abs(c) > 0.8:
                lines.append(f"  {a} / {b}: {c:.3f}")
    lines += ["", "other faults, no reading errors: length squared, best two misfits"]
    for case in ("waste 1", "waste 2", "waste 5", "dead 10"):
        r, rows = table(runs, case, (0,) * 6)
        best = sorted(rows, key=lambda k: rows[k][3])[:2]
        lines.append(f"  {case:9s}{sum(v * v for v in r):7.1f}  "
                     + "; ".join(f"{k} {rows[k][3]:.1f}" for k in best))
    out = []
    for s in lines:
        out += [s] if len(s) <= 78 else [s[:s.rfind(",", 0, 78) + 1],
                                         "   " + s[s.rfind(",", 0, 78) + 1:]]
    write_output(__file__, "match", out)


if __name__ == "__main__":
    main()
