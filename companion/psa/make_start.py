"""Makes start.npz: the steady state of the base case, on two grids.

    python companion/psa/make_start.py

This one program is slow, on purpose (about ten minutes). The gas in the
beds settles in about ten cycles, but the temperature profile needs
several hundred: the heat of the first filling leaves only with the slow
net flow through the bed. We pay for that once and keep the result; all
other programs start from it. Run it again after a change of the base
case or of the model.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))))
from psa.cycle import FAST, FINE, save_start, simulate   # noqa: E402
from psa.parameters import Cycle                         # noqa: E402

if __name__ == "__main__":
    cy = Cycle(purity=0.93)
    a = simulate(cy, FAST, halves=500, cold=True, tol=1e-4, verbose=True)
    print("coarse grid:", a.steady, a.halves, round(a.recovery, 4))
    b = simulate(cy, FINE, halves=300, state=a.state, tol=1e-4,
                 verbose=True)
    print("fine grid:", b.steady, b.halves, round(b.recovery, 4))
    save_start({FAST: a.state, FINE: b.state})
