"""Chapter 30: design flow, pressure drop, ring main, source steps, volumes and tests
of a hospital oxygen pipeline. Library; ch30_numbers.py prints the numbers.

Inside: Pa (absolute), m, s, kg. Flows go in as L/min read at 20 C and 101.325 kPa.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant  # noqa: E402
from ch06.gasflow import friction  # noqa: E402
from design import demand  # noqa: E402

R = constant("gas_constant")
Y = constant("purity_psa_93")
MU = constant("oxygen_viscosity_20c")
ROUGH = constant("new_copper_tube_roughness")
PB, TB = 101325.0, 293.15                 # state in which bedside litres are read
PATM = 90090.0                            # Herat, companion/design/outdoor.py
# oxygen 93: the rest is argon as in air (0.93 of 21.88 parts), then nitrogen
Y_AR = Y * 0.00934 / 0.20946
M = (Y * constant("oxygen_molar_mass") + Y_AR * 39.948
     + (1 - Y - Y_AR) * 28.0134) / 1000    # kg/mol
RHO_B = PB * M / (R * TB)                 # kg/m3 in the state of the litres

# outside diameter (mm) -> mean inside diameter (m), SHTM 02-01 (2012), Table G1
BORE = {15: 0.0136, 22: 0.0202, 28: 0.0262, 35: 0.0326, 42: 0.0396}
FITTINGS = 1.3                            # SHTM 2012, App. G par. 14: add 25-30 %

KAPPA = 2.326                             # exceeded 1 % of the time
# the example network (all lengths assumed), from the plant to the last ICU outlet
PATH = [("M1", 120), ("M2", 45), ("M3", 45), ("M4", 60), ("B", 25)]
LINK, DROP, DROP_FLOW = 110, 5, 60        # ring closing pipe; last 5 m; L/min
P_SET = 4.2e5                             # plant regulator, gauge (assumed)
P_MIN = 3.7e5                             # HTM 02-01 (2026) par. 4.55, gauge
LOSS = 0.2e5                              # 5 % of 4 bar, HTM par. 4.7


# [start: flow]
def level(names, kappa=KAPPA):
    """Mean and design level (L/min) of wards whose beds are independent, winter."""
    mean = var = 0.0
    for a in demand.AREAS:
        if a.name in names:
            p = demand.probability(a, winter=True)
            mean += a.beds * p * a.flow
            var += a.beds * p * (1 - p) * a.flow**2
    return mean, mean + kappa * math.sqrt(var)


ICU, HDU = 10 * 60, 10 * 10               # all beds at once, no diversity
THEATRE = 50 + 2 * 10 + 4 * 6             # 3 rooms, 4 recovery places: 6 L/min each, the typical
#   flow of HTM par. 4.49, without diversity. Its Table 3 gives 10 + 6 (n - 1) = 28
WARDS = ["medicine", "surgery"]
FAMILY = ["neonatal", "children", "maternity"]


def section_flows():
    """Design flow of every section: everything that lies downstream of it."""
    return {"M1": ICU + HDU + THEATRE + level(WARDS + FAMILY + ["emergency"])[1],
            "M2": ICU + HDU + level(WARDS + FAMILY)[1],
            "M3": ICU + HDU + level(WARDS)[1],
            "M4": ICU + HDU, "B": ICU}
# [end: flow]


# [start: drop]
def flux(q, bore):
    """Mass flux G (kg/m2/s) and Reynolds number for q L/min."""
    g = RHO_B * q / 60000 / (math.pi * bore**2 / 4)
    return g, g * bore / MU


def drop(p1, length, bore, q, fittings=FITTINGS):
    """Pressure lost (Pa) with the density of the inlet; p1 absolute."""
    g, re = flux(q, bore)
    f = friction(re, ROUGH / bore)
    rho = p1 * M / (R * TB)
    return f * fittings * length / bore * g * g / (2 * rho)


def squares(length, bore, q, fittings=FITTINGS):
    """P1^2 - P2^2 (Pa2), signed like q. The inlet pressure does not enter."""
    if q == 0:
        return 0.0
    g, re = flux(abs(q), bore)
    f = friction(re, ROUGH / bore)
    return math.copysign(f * fittings * length / bore * g * g * R * TB / M, q)
# [end: drop]


def bore_needed(p1, gradient, q):
    """Inside diameter (m) that gives `gradient` Pa per metre of length."""
    lo, hi = 0.004, 0.3
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if drop(p1, 1, mid, q) > gradient else (lo, mid)
    return hi


def along(sizes, flows, p_set=P_SET):
    """Gauge pressures (Pa) after every section of PATH and at the last outlet."""
    p2, out = (p_set + PATM)**2, []
    for (name, length), size in zip(PATH, sizes):
        p2 -= squares(length, BORE[size], flows[name])
        out.append(math.sqrt(p2) - PATM if p2 > 0 else float("nan"))
    p2 -= squares(DROP, BORE[15], DROP_FLOW)
    out.append(math.sqrt(p2) - PATM if p2 > 0 else float("nan"))
    return out


# [start: ring]
def ring(sections, loads, cut=None):
    """sections: [(length, bore)] in order round the ring from node 0 back to node 0;
    loads[i] = L/min taken at node i+1. Returns the flows, positive in that order.
    `cut` = number of a closed section, which then carries nothing."""
    def flows(q0):
        out = [q0]
        for load in loads:
            out.append(out[-1] - load)
        return out

    if cut is not None:
        return flows(sum(loads[:cut]))
    lo, hi = 0.0, float(sum(loads))
    for _ in range(100):                  # the sum of the drops grows with q0
        mid = (lo + hi) / 2
        total = sum(squares(l, d, q) for (l, d), q in zip(sections, flows(mid)))
        lo, hi = (mid, hi) if total < 0 else (lo, mid)
    return flows((lo + hi) / 2)
# [end: ring]


def ring_pressures(p_in, sections, flows, cut=None):
    """Gauge pressure of the nodes 1, 2, ... for the gauge pressure p_in at node 0."""
    n = len(sections) - 1
    p2 = [(p_in + PATM)**2] + [0.0] * n
    stop = n + 1 if cut is None else cut
    for i in range(1, min(stop, n) + 1):
        p2[i] = p2[i - 1] - squares(*sections[i - 1], flows[i - 1])
    if cut is not None:                   # beyond the cut: fed from the other end
        back = p2[0]
        for i in range(n, cut, -1):
            back += squares(*sections[i], flows[i])
            p2[i] = back
    return [math.sqrt(x) - PATM for x in p2[1:]]


# [start: steps]
def lowest_first_set(n, loss, droop, valve, gap, p_min=P_MIN):
    """Set pressure of the first of n sources that take over by pressure alone."""
    last = p_min + loss + droop + valve
    return last + (n - 1) * (droop + gap)
# [end: steps]


# [start: time]
def fall_time(volume, p_high, p_low, q):
    """Seconds in which the gas stored in `volume` m3 feeds q L/min."""
    return volume * (p_high - p_low) / (PB * q / 60000)
# [end: time]


def volume(items):
    return sum(length * math.pi * BORE[size]**2 / 4 for length, size in items)


# [start: tests]
def leak(vol, p1, t1, p2, t2, seconds):
    """Leak, L/h at 20 C and 101.325 kPa, from absolute pressures and kelvins."""
    return vol * TB / PB * (p1 / t1 - p2 / t2) / seconds * 3.6e6


def sweeps(y0, y_in, y_end):
    """Volume changes that bring a well-mixed pipe from y0 to y_end."""
    return math.log((y0 - y_in) / (y_end - y_in))
# [end: tests]
