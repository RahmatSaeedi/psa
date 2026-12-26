"""Chapter 29, lesson l: the cycle of the project at the air pressure of Herat and of Kabul.

    python companion/ch29/kabul_cycle.py        (two to five minutes; chapter29.py reads its result)

Same beds, valves and step times; only the pressures change. Fast grid of companion/psa.
"""
from __future__ import annotations

import json
import os
import sys
from dataclasses import replace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read, write_output  # noqa: E402
from design.process import PLAN  # noqa: E402
from psa.cycle import simulate  # noqa: E402

KEEP = os.path.join(HERE, "expected", "kabul_cycle.json")


def main():
    ph, pk = (read("design", f"site_{c}_pressure_standard") * 1e3 for c in ("herat", "kabul"))
    top = read("design", "feed_pressure") * 1e5
    cases = {"herat": (ph, top), "kabul, same gauge": (pk, top - ph + pk), "kabul, same absolute": (pk, top)}
    res = {}
    for name, (low, high) in cases.items():
        r = simulate(replace(PLAN, purity=0.93, P_waste=low, P_ambient=low, P_feed=high))
        res[name] = dict(low=low, high=high, recovery=float(r.recovery), product=float(r.product),
                         air=float(r.air_ratio), steady=bool(r.steady), drift=float(r.T_drift))
    with open(KEEP, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
        fh.write("\n")
    a = res["herat"]
    write_output(__file__, "l_cycle", ["case                 waste  feed   recovery  product  air/prod  drift K"] + [
        f"{k:20s} {v['low'] / 1e5:.3f}  {v['high'] / 1e5:.3f}  {v['recovery']:.4f}    {v['product']:.3f}   {v['air']:.3f}"
        f"     {v['drift']:.3f}" for k, v in res.items()] + [
        f"{k}: recovery x {v['recovery'] / a['recovery']:.4f}, product of the beds x {v['product'] / a['product']:.4f}"
        for k, v in list(res.items())[1:]])


if __name__ == "__main__":
    main()
