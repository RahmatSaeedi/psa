"""Chapter 45: lowest product pressure in Kabul with the small feed valve alone.

    python companion/ch45/lift45.py      (minutes the first time, then stored)

The case "the last in Herat" of companion/design/process.py, moved to the
air pressure of Kabul at the same GAUGE feed pressure. chain45.py reads the
tank pressure from it; u/u_mf of the two-stage valve comes from chapter 22.
"""
from __future__ import annotations

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read                                      # noqa: E402
from design import process                                     # noqa: E402

KEEP = os.path.join(HERE, "expected", "lift_kabul.json")


def main():
    herat, kabul = (read("design", f"site_{c}_pressure_standard") * 1e3
                    for c in ("herat", "kabul"))
    top = process.BASE.P_feed - herat + kabul
    process.CASES["Kabul, soft valve"] = {
        **process.CASES["the last in Herat"], "P_waste": kabul,
        "P_ambient": kabul, "P_feed": top}         # this run only
    r = process.simulate_case("Kabul, soft valve")
    with open(KEEP, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(r, fh, indent=1)
        fh.write("\n")
    print(r)


if __name__ == "__main__":
    main()
