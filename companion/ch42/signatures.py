"""Chapter 42: what every fault does to every instrument (faulty_plant.py).

    python companion/ch42/signatures.py          missing runs only, then the tables
    python companion/ch42/signatures.py --all    every run again (long: some 4 min of
                                                 one processor for each of them)

The healthy plant starts from the stored steady state of companion/psa, every other
run from the healthy one (healthy.npz, also used when the healthy run is repeated). A run stops when purity,
receiver pressure and temperatures stand still. The results are kept in
expected/runs.json; the tables, figures and tests read that file.
"""
from __future__ import annotations

import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
RUNS = os.path.join(HERE, "expected", "runs.json")
STATE = os.path.join(HERE, "healthy.npz")
KEYS = ("c", "q", "T", "tank", "flow")

LEAK = 0.01
CASES = {                                   # name: (cycle changes, fault)
    "healthy": ({}, {}),
    "flow+4": ({"product_flow": 2.08}, {}),
    "flow+6": ({"product_flow": 2.12}, {}),
    "flow+8": ({"product_flow": 2.16}, {}),
    "flow+16": ({"product_flow": 2.32}, {}),
    "waste 0.5": ({}, {"waste_leak": (0.005, 0.0)}),
    "waste 1": ({}, {"waste_leak": (LEAK, 0.0)}),
    "waste 2": ({}, {"waste_leak": (0.02, 0.0)}),
    "feed 1": ({}, {"feed_leak": (0.01, 0.0)}),
    "feed 3": ({}, {"feed_leak": (0.03, 0.0)}),
    "link 0.5": ({}, {"link_leak": 0.005}),
    "link 2": ({}, {"link_leak": 0.02}),
    "dead 5": ({}, {"dead": 0.05}),
    "dead 10": ({}, {"dead": 0.10}),
    "ergun 3": ({}, {"ergun": 3.0}),
    "purge 0.5": ({}, {"purge": 0.5}),
    "compressor 0.9": ({}, {"compressor": 0.90}),
    "silencer 0.6": ({}, {"waste_open": (0.6, 0.6)}),
    "waste 3": ({}, {"waste_leak": (0.03, 0.0)}),
    "waste 3.5": ({}, {"waste_leak": (0.035, 0.0)}),
    "waste 4": ({}, {"waste_leak": (0.04, 0.0)}),
    "waste 5": ({}, {"waste_leak": (0.05, 0.0)}),
    "waste 6": ({}, {"waste_leak": (0.06, 0.0)}),
    "t 25, waste 3.5": ({"t_ad": 25.0}, {"waste_leak": (0.035, 0.0)}),
    "t 20, waste 3.5": ({"t_ad": 20.0}, {"waste_leak": (0.035, 0.0)}),
    "waste 1 both": ({}, {"waste_leak": (0.01, 0.01)}),
    "t 25, waste 7": ({"t_ad": 25.0}, {"waste_leak": (0.07, 0.0)}),
    "t 25, waste 4": ({"t_ad": 25.0}, {"waste_leak": (0.04, 0.0)}),
    "t 25, waste 5": ({"t_ad": 25.0}, {"waste_leak": (0.05, 0.0)}),
    "t 41, waste 5": ({"t_ad": 41.0}, {"waste_leak": (0.05, 0.0)}),
    "t 25, dead 5": ({"t_ad": 25.0}, {"dead": 0.05}),
    "t 25, dead 10": ({"t_ad": 25.0}, {"dead": 0.10}),
    "P_L + 0.1": ({"P_waste": 1.11325e5}, {}),
    "P_H - 0.1": ({"P_feed": 5.9e5}, {}),
    "P_H - 0.5": ({"P_feed": 5.5e5}, {}),
    "P_H - 1": ({"P_feed": 5.0e5}, {}),
    "feed valve 0.7": ({}, {"feed_open": (0.7, 1.0)}),
    "t 20": ({"t_ad": 20.0}, {}),
    "t 25": ({"t_ad": 25.0}, {}),
    "t 29": ({"t_ad": 29.0}, {}),
    "t 41": ({"t_ad": 41.0}, {}),
    "t 25, waste 1": ({"t_ad": 25.0}, {"waste_leak": (LEAK, 0.0)}),
    "t 25, waste 2": ({"t_ad": 25.0}, {"waste_leak": (0.02, 0.0)}),
    "t 25, link 2": ({"t_ad": 25.0}, {"link_leak": 0.02}),
    # added after the reviews
    "feed 3, bed 2": ({}, {"feed_leak": (0.0, 0.03)}),
    "today, flow+1": ({"product_flow": 2.02}, {"waste_leak": (0.035, 0.0)}),
    "P_L + 0.165": ({"P_waste": 1.17825e5}, {}),
    "t 20, waste 3.5, no limit": ({"t_ad": 20.0}, {"waste_leak": (0.035, 0.0),
                                                   "compressor": 10.0}),
}


def one(job):
    from ch42.faulty_plant import Fault, example, settle
    name, change, fault, capacity = job
    import numpy as np
    start = None                      # the stored state of companion/psa
    if os.path.exists(STATE):
        kept = np.load(STATE)
        start = tuple(kept[k] for k in KEYS)
    sig, plant, steady = settle(example(**change), Fault(**fault), capacity,
                                state=start, limit=400,
                                leap=60 if fault.get("dead") else 20)
    if name == "healthy":
        np.savez_compressed(STATE, **dict(zip(KEYS, plant.state())))
    out = {k: ([round(float(x), 3) for x in v] if hasattr(v, "__len__")
               else round(float(v), 5)) for k, v in sig.items()}
    out["steady"] = bool(steady)
    return name, out


def save(runs):
    with open(RUNS, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(runs, fh, indent=0)
        fh.write("\n")


def load():
    with open(RUNS, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    from ch42.faulty_plant import SPARE
    os.makedirs(os.path.dirname(RUNS), exist_ok=True)
    runs = {} if "--all" in sys.argv or not os.path.exists(RUNS) else load()
    if "healthy" not in runs:              # without a limit: this sets the capacity
        name, out = one(("healthy", {}, {}, None))
        out["load"] = 100 / SPARE
        runs[name] = out
        save(runs)
    capacity = SPARE * runs["healthy"]["feed"]
    jobs = [(n, c, f, capacity) for n, (c, f) in CASES.items() if n not in runs]
    with ProcessPoolExecutor(6) as pool:
        for done in as_completed([pool.submit(one, j) for j in jobs]):
            name, out = done.result()
            runs[name] = out
            save(runs)
            print(name, out["purity"], out["receiver"], out["steady"], flush=True)


if __name__ == "__main__":
    main()
