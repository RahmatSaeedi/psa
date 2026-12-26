"""The book's open simulator of a pressure swing adsorption (PSA) cycle.

    from psa import Cycle, simulate, breakthrough
    r = simulate(Cycle(purity=0.93))
    print(r.recovery)

README.md states the equations, the parameters and the limits.
"""
from .parameters import (Bed, Cycle, Sorbent, AIR, LILSX,  # noqa: F401
                         pressure_at_altitude)
from .column import Column, Port, start                       # noqa: F401
from .breakthrough import breakthrough                        # noqa: F401
from .cycle import Result, simulate, simulate_fine           # noqa: F401
