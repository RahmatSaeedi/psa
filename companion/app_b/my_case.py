"""Copy this file, change the numbers between the two lines, and run it.

    python companion/app_b/my_case.py

SI units: Pa, K, m, s. Pressures are absolute.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
from psa import Bed, Cycle, pressure_at_altitude, simulate  # noqa: E402
from app_b.report import summary                           # noqa: E402

# [start: mine]
# ---------------- your numbers ----------------------------------------
length, diameter = 1.5, 0.6            # m, one bed
site = pressure_at_altitude(980)       # Pa, height of the site in m
grow = length / 1.2                    # valves follow the bed length
mine = Cycle(
    purity=0.93,                       # the program looks for the flow
    bed=Bed(length=length, diameter=diameter),
    P_feed=5.5e5, P_waste=site, P_ambient=site, T_feed=298.15,
    t_pr=7.0, t_ad=33.0, t_eq=3.0,
    C_feed=grow * 5.0e-5, C_waste=grow * 1.2e-4, C_eq=grow * 6.0e-5,
    C_product=grow * 3.0e-5, C_purge=grow * 2.0e-6)
# ----------------------------------------------------------------------
# [end: mine]

if __name__ == "__main__":
    rough = simulate(mine, halves=400)                      # 20 cells
    fine = simulate(mine, cells=40, halves=400, state=rough.state)
    for name, r in (("20 cells", rough), ("40 cells", fine)):
        print("---", name)
        print("\n".join(summary(r)))
