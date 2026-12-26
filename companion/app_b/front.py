"""Example 1: when does the nitrogen front reach the outlet of one bed?

    python companion/app_b/front.py
"""
# ruff: noqa: E402
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
# [start: front]
import numpy as np
from psa import Bed, Sorbent, breakthrough

if __name__ == "__main__":
    for zeolite in (Sorbent(cp=1e9), Sorbent()):    # cannot warm up; real
        b = breakthrough(sorbent=zeolite, bed=Bed(length=1.0),
                         flow=15.0, P=4e5, t_end=200.0, cells=60)
        stay = (b.moles_in - b.moles_out)[0]        # N2 left, mol/m2
        print(f"t_st {stay / (0.7811 * 15):.1f} s,",
              f"5 % N2 at {np.interp(0.05, b.y_out[0], b.t):.1f} s,",
              f"outlet up to {b.T_out.max() - 273.15:.0f} C")
# [end: front]
