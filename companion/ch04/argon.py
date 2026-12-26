"""Chapter 4, lesson d: the highest oxygen purity when nitrogen alone is removed from air.

    python companion/ch04/argon.py
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402


# [start: purity]
def purity(oxygen, argon, nitrogen, removed, argon_kept=1.0):
    """Mole fraction of oxygen after a fraction `removed` of the nitrogen is gone.
    argon_kept: share of the argon that stays with the oxygen."""
    left = oxygen + argon_kept * argon + (1 - removed) * nitrogen
    return oxygen / left
# [end: purity]


def product(oxygen, argon, target):
    """(nitrogen, argon) mole fractions in a product with this oxygen purity,
    if oxygen and argon keep the ratio they have in air."""
    ar = target * argon / oxygen
    return 1 - target - ar, ar


def main() -> None:
    n2, o2, ar = constant("air_nitrogen"), constant("air_oxygen"), constant("air_argon")
    top = purity(o2, ar, n2, 1)
    rows = [f"{100 * f:8.1f} {100 * purity(o2, ar, n2, f):10.2f}" for f in (0, .9, .95, .99, .995, 1)]
    need = [(t, 1 - (o2 / t - o2 - ar) / n2, *product(o2, ar, t)) for t in (.90, .93)]
    keep = (1 / .995 - 1) * o2 / ar
    write_output(__file__, "d_argon", [
        f"1000 mol dry air: N2 {1000 * n2:.1f}, O2 {1000 * o2:.1f}, Ar {1000 * ar:.1f} mol",
        f"O2 : Ar = {o2 / ar:.1f}; Ar/O2 = {ar / o2:.5f}",
        f"all N2 removed: {1000 * (o2 + ar):.1f} mol left; O2 {100 * top:.2f} %, Ar {100 * (1 - top):.2f} %",
        f"argon mole fraction rises {(1 - top) / ar:.2f} times",
        "N2 removed (%)  O2 (%)   (no oxygen or argon lost)", *rows,
        *[f"O2 {100 * t:.0f} %: N2 removed {100 * f:.2f} %; product N2 {100 * n:.2f} %, Ar {100 * a:.2f} %"
          for t, f, n, a in need],
        f"half of O2 and half of Ar lost: ceiling {100 * purity(o2 / 2, ar / 2, n2, 1):.2f} %",
        f"99.5 % O2 with no N2 left: {100 * keep:.1f} % of argon may stay, {100 * (1 - keep):.1f} % must go",
    ])
    # gas.py publishes the ceiling, with the other values of the chapter


if __name__ == "__main__":
    main()
