"""my_case.py with a feed valve that opens in two steps (lesson d).

    python companion/app_b/two_stage.py        (a few minutes)

Prints the summary and, for every step of the cycle, the largest upward
velocity divided by the smallest fluidising velocity.
"""
# ruff: noqa: E402
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
# [start: two]
from dataclasses import replace
from app_b.my_case import mine
from app_b.report import summary
from app_b.runs import watched

first = 3.4e-5       # size of the feed valve at the start
full_at = 4.0e5      # Pa, bed pressure at which it opens fully
soft = replace(mine, C_eq=4.5e-5, t_ad=31.0, t_eq=5.0)

if __name__ == "__main__":
    r, ratio = watched(soft, first / soft.C_feed, full_at)
    print("\n".join(summary(r)))
    for step, value in ratio.items():
        print(f"u/u_mf {step:10s} {value:.2f}",
              "" if value <= 0.7 else "  ABOVE 0.7")
# [end: two]
