"""First run: the base case of the simulator, whose result is in the book.

    python companion/app_b/first_run.py
"""
# ruff: noqa: E402
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
# [start: first]
from psa import Cycle, simulate
from app_b.report import summary

if __name__ == "__main__":
    result = simulate(Cycle(purity=0.93))
    print("\n".join(summary(result)))
# [end: first]
