"""The adsorber vessel of the project (four equal vessels).

    python companion/design/vessel.py

A textbook example, NOT an approved design: a real vessel is designed,
examined, tested and stamped under one code, by qualified people.

The relations for wall, openings, fatigue and supports are those of
chapter 31 (companion/ch31/vessel31.py), those for bed load and screens
of chapter 32 (companion/ch32/internals.py). Here they meet the numbers
of the project, and the missing parts are added: nozzles, skirt, anchor
bolts, screens, masses, weld list, one list of dimensions.

Units: mm, N, MPa, kg, unless a name says otherwise. Heights z are
measured upwards from the lower tangent line, where the lower head meets
the straight shell. Angles are seen from above. Pressures are gauge
unless the note says absolute.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import (constant, load_constants,  # noqa: E402
                      write_output)
from ch06.gasflow import density, viscosity  # noqa: E402
from ch31 import vessel31 as v  # noqa: E402
from ch32 import internals as s  # noqa: E402
from design import demand, equipment, process  # noqa: E402

PI = math.pi
G0 = constant("standard_gravity")
TODAY = "2026-12-25"


def _constant_record(name):
    return load_constants()["vessel31_" + name]


def c31(name):
    """A value of chapter 31 from data/constants.yml."""
    return _constant_record(name)["value"]


# ---- given by the process and by chapter 31 -------------------------------
D = 1000 * process.DIAMETER                    # inside diameter
LENGTH = 1000 * (process.GUARD + process.BASE.bed.length + process.BALLS)
PD = c31("design_pressure")                    # MPa, gauge
CA = c31("corrosion_allowance")                # inside
E = c31("joint_efficiency")
S, S_PIPE = c31("allowable_stress"), c31("pipe_allowable_stress")
YIELD, TENSILE = c31("yield"), c31("tensile")
YEARS = c31("life_years")
UPSETS = c31("upsets_per_year")
OVALITY = c31("ovality")
QUAKE = c31("quake_acceleration")              # part of g
QUAKE_HERAT = 0.62     # g, 0.2 s spectral value (usgs2007herat, app. C)
RHO = constant("internals_steel_density") * 1e-9               # kg/mm3
RHO_BALLS = constant("internals_ball_density")                 # kg/m3
DP_DESIGN = constant("internals_dp_design") / 1000             # MPa
HOLE, PITCH = constant("internals_hole"), constant("internals_pitch")
MESH, WIRE = constant("screen18_opening"), constant("screen18_wire")
BEAD_MIN = constant("internals_bead_min")
TEST_FACTOR = 1.43                             # ped2014, Annex I, 7.4

# ---- choices (assumed, chosen for teaching) ------------------------------
# [start: choices]
WALL = 8.0             # shell and heads; the least after forming
INSERT = 12.0          # plate around the side port
HEAD_PLATE = 10.0      # plate from which a head is formed
FLANGE_EDGE = 40.0     # straight edge of a head, part of the 1500 mm
T_HOT, T_COLD = 90.0, -30.0        # C, design and lowest metal temperature
N_DN, N_OD, N_WALL = 100, 114.3, 8.56        # N1 and N2, schedule 80
P_DN, P_OD, P_WALL = 150, c31("port_outer_diameter"), c31("port_wall")
Z_N1, Z_N2 = -300.0, 1800.0        # flange faces of the crown nozzles
Z_PORT, PORT_ANGLE = 300.0, 0.0    # axis of N3
PORT_FACE = 460.0                  # flange face of N3 from the vessel axis
INSERT_SIZE, INSERT_CORNER = 360.0, 60.0     # square plate, corner radius
SEAM_ANGLE = 180.0                 # longitudinal seam, opposite to N3
SKIRT, Z_SKIRT, Z_BASE = 6.0, -15.0, -750.0  # wall, upper edge, underside
# opening for the feed pipe (axis): the DN 100 elbow with its flange of
# 220 mm and the strainer of N1 go through it
SKIRT_HOLE, Z_HOLE = 300.0, -500.0
BASE_OD, BASE_ID, BASE_T = 780.0, 500.0, 16.0
BOLTS, BOLT_CIRCLE, BOLT_AREA = 8, 700.0, 157.0      # M16, stress area
STRAINER_OD, STRAINER_T, STRAINER_IN = 88.9, 3.0, 130.0      # N1
STRAINER_TOP = 1000 * process.STRAINER_TOP   # N2: shorter, end plate closed
BALL_LOW, BALL_TOP = 13.0, 6.0     # inert balls in and under/over the bed
ALUMINA_BEAD = 3.0
GAP, FACE, ANGLE = 2.0, 2.0, 60.0  # root gap, root face, V angle (degrees)
BEVEL, NOZZLE_GAP, FILLET = 45.0, 3.0, 8.0   # nozzle welds
OFFSET = 1.0                       # largest offset of two equal edges
# [end: choices]
# EN 1092-1 type 11, PN 16, table of a supplier (pmflange):
# outside, bolt circle, thickness, height, hole, bolts, mass kg
FLANGE = {100: (220, 180, 20, 52, 18, 8, 4.62),
          150: (285, 240, 22, 55, 22, 8, 7.81)}


# ---- 1. wall --------------------------------------------------------------
def wall():
    """Shell t = P R/(S E - 0.6 P), 2:1 head t = P D/(2 S E - 0.2 P), with
    the corroded size R = D/2 + c_a; then the largest pressure of the
    corroded wall that was chosen (chapter 31)."""
    r, se, tc = D / 2 + CA, S * E, WALL - CA
    return {"shell": v.t_shell(PD, r, se), "head": v.t_head(PD, 2 * r, se),
            "mawp_shell": 10 * v.mawp_shell(tc, r, se),
            "mawp_head": 10 * v.mawp_head(tc, 2 * r, se)}


def hydrotest():
    """P_T = max(1.43 P, 1.25 P) (ped2014, 7.4; equal allowable stress in
    test and service). Hoop stress on the mean diameter of the new wall:
    sigma = P (D + t)/(2 t); the water column adds rho g h at the bottom."""
    p = max(TEST_FACTOR, 1.25) * PD
    column = 1000 * G0 * (Z_N2 - Z_N1) / 1000 / 1e6           # MPa
    stress = v.hoop(p + column, D + WALL, WALL)
    return {"pressure": 10 * p, "column": 10 * column, "stress": stress,
            "of_yield": stress / YIELD, "american": 13.0 * PD}


# ---- 2. openings ----------------------------------------------------------
# [start: openings]
def openings():
    """Area replacement (chapter 31). At the crown a 2:1 head has the
    radius a^2/b = D, so its wall need is that of a sphere of this radius,
    t_r = P D/(2 S - 0.2 P). reinforcement() works with a cylinder, so it
    gets the radius that has the same t_r = P R/(S - 0.6 P)."""
    t_r = v.t_sphere(PD, D + 2 * CA, S)
    same = t_r * (S - 0.6 * PD) / PD
    crown = v.reinforcement(PD, same - CA, S, WALL, N_OD, N_WALL, S_PIPE, CA)
    port = v.reinforcement(PD, D / 2, S, INSERT, P_OD, P_WALL, S_PIPE, CA)
    for r in (crown, port):
        r["ratio"] = (r["shell"] + r["nozzle"]) / r["need"]
    return {"crown": crown, "port": port}
# [end: openings]


def bolt_force(dn):
    """Force on one flange bolt (N) at the test pressure, without the force
    that seats the gasket. The pressure is taken up to the inner edge of
    the bolt holes, d = k - d_hole: F = P_T pi d^2/(4 n), upper bound."""
    f = FLANGE[dn]
    return (hydrotest()["pressure"] / 10 * PI * (f[1] - f[4])**2 / 4 / f[5])


# ---- 3. pressure cycles and fatigue ---------------------------------------
def pressure_range():
    """Highest minus lowest bed pressure of the simulated cycle, MPa."""
    p = [r[1] for r in process.cycle_pressures()]
    return (max(p) - min(p)) / 1e6


def cycles_per_year():
    return process.HOURS * 3600 / process.PLAN.t_cycle


def pressure_range_herat():
    """Upper bound in Herat, MPa: the bed rises to the feed pressure and
    falls to the pressure outdoors, dP = P_F - P_atm. The simulated range
    is smaller, since neither end is reached."""
    return (process.BASE.P_feed - equipment.site("herat")[0]) / 1e6


def mean_range(t):
    """Hoop range of the corroded wall, dP (D + 2 c_a + t_c)/(2 t_c)."""
    tc = t - CA
    return v.hoop(pressure_range(), D + 2 * CA + tc, tc)


def offset_factor(e, t1, t2=None):
    """Bending by an offset e of the middle lines of two plates t1 <= t2:

        K = 1 + (6 e/t1) t1^1.5/(t1^1.5 + t2^1.5)

    For equal plates K = 1 + 3 e/t: the moment F e is shared by the two
    sides. For unequal plates the share follows the stiffness of the walls;
    the exponent 1.5 is a recalled value of fatigue guides (assumed)."""
    a, b = t1**1.5, (t2 or t1)**1.5
    return 1 + 6 * e / t1 * a / (a + b)


# [start: fatigue]
def fatigue(dp=None):
    """{joint: (K, range MPa, allowed life in years)}, class 90 unless said.

    `dp` (MPa) is the pressure range of the process, None = the simulated
    one at sea level. Class 90 holds for a butt weld made from both sides:
    L1 and C1. The closing seam C2 is welded from outside only; with a root
    that is fully fused its class is 71 (recalled, not verified; chapter 31,
    appendix C). An unfused root would be class 36.

    K is the stress across the weld over the mean hoop stress of the plate
    named. Every year: all cycles of the process, 52 rises to the design
    pressure and one test (Miner, chapter 31).
    """
    tc, ti = WALL - CA, INSERT - CA
    # largest axial stress near a head, bending included, over P R/t
    junction = max(v.junction(x / 2, D / 2 + CA, tc)[1] for x in range(300))
    # the offset bends the axial stress, half of the hoop stress
    girth = junction + 0.5 * (offset_factor(OFFSET, tc) - 1)
    oval = v.oval_factor(pressure_range(), D + 2 * CA + tc, tc, OVALITY)
    seam = oval + offset_factor(OFFSET, tc) - 1
    # insert: inside faces flush, so the middle lines are 2 mm apart
    k = INSERT_SIZE / 2 / (openings()["port"]["d"] / 2)
    edge = (v.hole_hoop(1, 0.5, k)
            * offset_factor((INSERT - WALL) / 2, tc, ti))
    joints = {"crown nozzles N1 N2": (2.0, WALL, 90),
              "side port N3": (2.5, INSERT, 90),
              "edge of the insert": (edge, WALL, 90),
              "longitudinal seam": (seam, WALL, 90),
              "girth seams": (girth, WALL, 90),
              "closing seam C2 (class 71)": (girth, WALL, 71),
              "skirt weld (class 71)": (junction, WALL, 71)}
    out, base, dp = {}, pressure_range(), dp or pressure_range()
    history = [(cycles_per_year(), dp), (UPSETS, PD), (1, TEST_FACTOR * PD)]
    for name, (factor, t, cat) in joints.items():
        per = factor * mean_range(t) / base
        out[name] = (factor, per * dp, 1 / v.damage(history, per, cat=cat))
    return out
# [end: fatigue]


# [start: waste]
def waste_flux():
    """Largest flow out of a bed, mol/(s m2): the bed at the pressure after
    equalising is opened to the outdoor pressure through the waste path that
    was chosen (valve, pipe, clean silencer; equipment.waste_path). It is
    larger than C_waste P of the simulator, which is the least size."""
    p = process.cycle_pressures()[0][2] / equipment.BAR
    n = equipment.valve_flow(equipment.waste_path(), p,
                             process.BASE.P_waste / equipment.BAR)
    return n / process.volumes()["area"]


def waste_velocity():
    """The same as superficial velocity at the outlet of the bed, m/s:
    U = n R T/(P A)."""
    return (waste_flux() * process.R * process.BASE.T_feed
            / process.cycle_pressures()[0][2])
# [end: waste]


# [start: hot]
def hot_bed():
    """Hottest bed on the hot day of Herat, C: a straight line in the table
    of feed temperatures of the simulator (companion/psa, dry air),

        T_max = T_a + (T_b - T_a)(T_F - F_a)/(F_b - F_a),

    at the air temperature T_F behind the dryer (equipment.receiver). The
    wall is taken as hot as the bed; T_HOT must lie above this."""
    feed = equipment.receiver()["t"] - 273.15
    rows = [r.split() for r in process.table("table_feed_temperature.txt")
            if r.startswith("feed")]
    points = sorted((float(r[1]), float(r[11])) for r in rows)
    for (fa, ta), (fb, tb) in zip(points, points[1:]):
        if fa <= feed <= fb:
            return {"feed": feed,
                    "bed": ta + (tb - ta) * (feed - fa) / (fb - fa)}
    raise ValueError(f"feed of {feed:.1f} C is outside the table")
# [end: hot]


# ---- 4. bed: volume, layers, load, screens --------------------------------
def layers():
    """(name, z from, z to, bulk density kg/m3), from below. The heads are
    taken as full of inert balls (process.py), so the bed needs no grid. The
    upper head can only be filled to the end of the strainer of N2, see
    poured(); the full mass is kept for loads and supports (safe side)."""
    g, z = 1000 * process.GUARD, 1000 * process.BASE.bed.length
    return [("balls, lower head", None, 0, RHO_BALLS),
            ("activated alumina", 0, g, constant("alumina_bulk_density")),
            ("zeolite", g, g + z, process.bed()["bulk_density"]),
            ("balls, top", g + z, LENGTH, RHO_BALLS),
            ("balls, upper head", LENGTH, None, RHO_BALLS)]


def fill():
    """Mass (kg) and volume (m3) of each layer; one 2:1 head holds
    pi D^3/24. The strainers take 1 % of a head and are left out."""
    area = PI * (D / 1000)**2 / 4
    out = []
    for name, a, b, rho in layers():
        vol = (PI * (D / 1000)**3 / 24 if a is None or b is None
               else area * (b - a) / 1000)
        out.append((name, vol, rho * vol))
    return out


def poured():
    """What really goes into the upper head (m3, kg).

    Free volume of process.top_free() above the end of the strainer of N2:
    mass poured = full mass - rho_balls x free volume."""
    free = process.top_free()
    full = sum(kg for n, _, kg in fill() if n.startswith("balls"))
    return {"free": free, "balls": full - RHO_BALLS * free}


def support_load():
    """Pressure (MPa) of the bed on the balls of the lower head at z = 0.

        q = g sum(m)/A + dp

    dp is the design value of chapter 32; it must exceed the pressure loss
    of the two moments in which the gas flows down: the start of blowdown,
    where the flow grows from 0 to U of waste_velocity(), and the start of
    equalisation, taken over the whole bed at the lowest pressure."""
    base, plan = process.BASE, process.PLAN
    rows = process.cycle_pressures()
    depth = (1000 * process.GUARD + 1000 * base.bed.length) / 1000
    blow = s.outflow_drop(waste_velocity(), density(rows[0][2], base.T_feed),
                          viscosity(base.T_feed), process.LILSX.d_p, depth)
    p = [r[1] for r in rows]
    eq = (process.pressure_drop(plan.C_eq * max(p), min(p))
          * depth / base.bed.length)
    area = PI * D**2 / 4
    weight = sum(m for _, _, m in fill()[1:]) * G0 / area
    q = weight + DP_DESIGN
    return {"weight": weight, "blowdown": blow / 1e6, "equalise": eq / 1e6,
            "load": q, "force": q * area, "of_design": q / PD}


def strainer():
    """Removable strainers in N1 and N2: a perforated tube with an end
    plate, covered with 18 mesh cloth, clamped between the flanges.

    N1 stands in the balls, 130 mm long, end plate perforated. N2 is 80 mm
    long and its end plate is closed: the balls lie right under it, and a
    jet of about 30 m/s from its holes would stir them.

    open  = (side + end) phi_plate phi_cloth, against the bore of the tube
    top   = the same for N2, side only: phi 4 d l/(d - 2 t)^2
    end   = 3(3+nu)/8 q a^2/(t^2 eta), round plate, chapter 32 (upper bound)
    crush = q d/(2 t eta), all bed load on a blocked tube
    """
    phi = s.open_plate(HOLE, PITCH) * s.open_screen(MESH, WIRE)
    eta, bore = s.ligament(HOLE, PITCH), STRAINER_OD - 2 * STRAINER_T
    area = PI * STRAINER_OD * STRAINER_IN + PI * STRAINER_OD**2 / 4
    q = support_load()["load"]
    return {"open": phi * area, "ratio": phi * area / (PI * bore**2 / 4),
            "ratio_top": phi * 4 * STRAINER_OD * STRAINER_TOP / bore**2,
            "end": s.plate_stress(q, bore / 2, STRAINER_T, eta),
            "crush": q * STRAINER_OD / (2 * STRAINER_T * eta),
            "holds_low": s.throat_of_three(BALL_LOW),
            "holds_top": s.throat_of_three(BALL_TOP)}


def nozzle_velocity():
    """Largest velocity (m/s) in the strainer tube: u = U A/a_n.
    Waste path at the start of blowdown (N1); equalisation into the empty
    bed (N2), at its pressure."""
    ratio = D**2 / (STRAINER_OD - 2 * STRAINER_T)**2
    return {"blowdown": waste_velocity() * ratio,
            "equalise": process.velocity_down() * ratio}


# ---- 5. blanks, masses, supports ------------------------------------------
def shell_blank():
    """Length of the flat plate: the middle layer keeps it, pi (D + t)."""
    return PI * (D + WALL)


def head_area(dm):
    """Area of half an ellipsoid a = 2 b with mean diameter dm:
    pi a^2 (1 + (1 - k^2)/k artanh k), k^2 = 1 - 1/4: 1.380 pi dm^2/4."""
    k = math.sqrt(0.75)
    return PI * dm**2 / 4 * (1 + 0.25 / k * math.atanh(k))


def head_blank():
    """Disc with the area of the head and its straight edge (the plate
    keeps its thickness): d = sqrt(4 A/pi + 4 d_m s_f)."""
    dm = D + HEAD_PLATE
    return math.sqrt(4 * head_area(dm) / PI + 4 * dm * FLANGE_EDGE)


def pipe(od, wall_, length):
    return RHO * PI * (od - wall_) * wall_ * length


def bill():
    """(item, number, kg for all, height z of the centre) of one vessel."""
    dm, crown = D + WALL, D / 4 + WALL
    f1, f3 = FLANGE[N_DN], FLANGE[P_DN]
    neck_low = -crown - Z_N1 - f1[3] + WALL
    neck_port = PORT_FACE - D / 2 - f3[3]
    heads = 2 * RHO * WALL * (head_area(dm) + PI * dm * FLANGE_EDGE)
    plate = LENGTH - 2 * FLANGE_EDGE
    corner = (4 - PI) * INSERT_CORNER**2
    more = RHO * ((INSERT - WALL) * (INSERT_SIZE**2 - corner)
                  - INSERT * PI * P_OD**2 / 4)
    neck = pipe(N_OD, N_WALL, neck_low) + f1[6]
    skirt_h = Z_SKIRT - Z_BASE - BASE_T
    mesh = RHO * STRAINER_T * 0.6 * PI * STRAINER_OD * 300
    return [
        ("shell plate", 1, RHO * PI * dm * WALL * plate, LENGTH / 2),
        ("heads", 2, heads, LENGTH / 2),
        ("insert plate, extra metal", 1, more, Z_PORT),
        ("N1 neck and flange", 1, neck, Z_N1 + 60),
        ("N2 neck and flange", 1, neck, Z_N2 - 60),
        ("N3 neck and flange", 1, pipe(P_OD, P_WALL, neck_port) + f3[6],
         Z_PORT),
        ("N3 blind flange", 1, RHO * PI * f3[0]**2 / 4 * f3[2], Z_PORT),
        ("strainers", 2, 2 * mesh, LENGTH / 2),
        ("skirt", 1, pipe(D + 2 * WALL, SKIRT, skirt_h),
         (Z_SKIRT + Z_BASE + BASE_T) / 2),
        ("base ring", 1, RHO * PI * (BASE_OD**2 - BASE_ID**2) / 4 * BASE_T,
         Z_BASE + BASE_T / 2)]


def masses():
    """Steel, filling, operation, water test (kg); centre of mass of the
    full vessel above the underside of the base (mm)."""
    steel = bill()
    parts = [(m, z) for _, _, m, z in steel]
    low, up = -0.375 * D / 4, LENGTH + 0.375 * D / 4    # centroid of a head
    for (_, a, b, _), (_, _, m) in zip(layers(), fill()):
        z = low if a is None else up if b is None else (a + b) / 2
        parts.append((m, z))
    total = sum(m for m, _ in parts)
    iron = sum(x[2] for x in steel)
    water = 1000 * sum(x[1] for x in fill())
    return {"steel": iron, "fill": total - iron, "total": total,
            "test": iron + water,
            "centre": sum(m * z for m, z in parts) / total - Z_BASE}


# [start: skirt]
def skirt(a_e=QUAKE):
    """Earthquake a_e (part of g) on the full vessel, no pressure.

        W = m g,  M = a_e W h_c
        sigma = W/(pi d t) +- 4 M/(pi d^2 t)       ring of the skirt
        F_b = 4 M/(n d_b) - W/n                    pull of one anchor bolt
        p_c = W/A + M/Z                            on the concrete

    The opening for the feed pipe removes an arc of half angle f; at the
    worst place it leaves I/I_0 = 1 - (f + sin f cos f)/pi. The shift of
    the axis is left out, so this is a check of the order of size.
    """
    m = masses()
    w, d = m["total"] * G0, D + 2 * WALL - SKIRT
    M = a_e * w * m["centre"]
    f = math.asin(SKIRT_HOLE / d)
    left = 1 - (f + math.sin(f) * math.cos(f)) / PI
    axial, bend = w / (PI * d * SKIRT), 4 * M / (PI * d**2 * SKIRT) / left
    area = PI * (BASE_OD**2 - BASE_ID**2) / 4
    Z = PI * (BASE_OD**4 - BASE_ID**4) / 32 / BASE_OD
    bearing = w / area + M / Z
    arm = (BASE_OD - (D + 2 * WALL)) / 2
    pull = max(0.0, 4 * M / (BOLTS * BOLT_CIRCLE) - w / BOLTS)
    return {"W": w, "M": M, "press": axial + bend, "lift": bend - axial,
            "pull": pull, "bolt": pull / BOLT_AREA, "bearing": bearing,
            "ring": 3 * bearing * arm**2 / BASE_T**2}
# [end: skirt]


# ---- 6. welds -------------------------------------------------------------
def v_groove(t):
    """Section of a single V: gap over the full wall and two triangles,
    A = g t + (t - f)^2 tan(angle/2)."""
    return GAP * t + (t - FACE)**2 * math.tan(math.radians(ANGLE / 2))


def bevel_groove(t):
    """Nozzle in a bevelled plate, full penetration, and outside fillet:
    A = g t + t^2 tan(b)/2 + z^2/2."""
    return (NOZZLE_GAP * t + t**2 * math.tan(math.radians(BEVEL)) / 2
            + FILLET**2 / 2)


def welds():
    """(mark, joint, preparation, thickness, length, section mm2). Order of
    welding: L1, P1, N3, C1 with the fitted lower head, C2 last."""
    dm, a = D + WALL, v_groove
    edge = 4 * (INSERT_SIZE - 2 * INSERT_CORNER) + 2 * PI * INSERT_CORNER
    out = D + 2 * WALL
    one = "V 60, gap 2, face 2"
    nozzle = "bevel 45, gap 3, fillet 8"
    ring = "2 fillets, leg 6"
    return [
        ("L1", "longitudinal seam", one, WALL, LENGTH - 2 * FLANGE_EDGE,
         a(WALL)),
        ("C1", "lower head to shell", one, WALL, PI * dm, a(WALL)),
        ("C2", "upper head, closing", one, WALL, PI * dm, a(WALL)),
        ("P1", "insert plate to shell", one, WALL, edge, a(WALL)),
        ("N1", "feed nozzle to head", nozzle, WALL, PI * N_OD,
         bevel_groove(WALL)),
        ("N2", "product nozzle to head", nozzle, WALL, PI * N_OD,
         bevel_groove(WALL)),
        ("N3", "side port to insert", nozzle, INSERT, PI * P_OD,
         bevel_groove(INSERT)),
        ("F1", "neck to flange, N1", one, N_WALL, PI * (N_OD - N_WALL),
         a(N_WALL)),
        ("F2", "neck to flange, N2", one, N_WALL, PI * (N_OD - N_WALL),
         a(N_WALL)),
        ("F3", "neck to flange, N3", one, P_WALL, PI * (P_OD - P_WALL),
         a(P_WALL)),
        ("S1", "skirt to lower head", "bevel 45, gap 2", SKIRT, PI * out,
         GAP * SKIRT + SKIRT**2 / 2),
        ("S2", "skirt to base ring", ring, SKIRT, PI * out, 6.0**2),
    ]


# ---- 7. the list of dimensions --------------------------------------------
def dimensions():
    """(part, dimension, value mm or as said, tolerance). The one list from
    which the drawings and the weld procedure are made. Tolerances are
    chosen for teaching; those of the code of the vessel come first."""
    f1, f3 = FLANGE[N_DN], FLANGE[P_DN]
    crown = D / 4 + WALL
    return [
        ("vessel", "inside diameter", D, "girth +-4"),
        ("vessel", "largest - smallest diameter", OVALITY, "max"),
        ("vessel", "between tangent lines", LENGTH, "+-4"),
        ("vessel", "offset of equal edges", OFFSET, "max"),
        ("vessel", "total height, base to face of N2", Z_N2 - Z_BASE, "+-8"),
        ("shell plate", "thickness", WALL, "-0"),
        ("shell plate", "length of the flat plate",
         round(shell_blank(), 1), "+-2"),
        ("shell plate", "width of the plate",
         LENGTH - 2 * FLANGE_EDGE, "+-2"),
        ("shell plate", "angle of seam L1, degrees", SEAM_ANGLE, "+-2"),
        ("heads", "least thickness after forming", WALL, "-0"),
        ("heads", "plate before forming", HEAD_PLATE, "-0"),
        ("heads", "inside depth without the edge", D / 4, "+6 -0"),
        ("heads", "straight edge", FLANGE_EDGE, "+-3"),
        ("heads", "diameter of the flat disc", round(head_blank()), "maker"),
        ("girth seams", "z of C1", FLANGE_EDGE, "+-3"),
        ("girth seams", "z of C2", LENGTH - FLANGE_EDGE, "+-3"),
        ("insert plate", "thickness", INSERT, "-0"),
        ("insert plate", "side of the square", INSERT_SIZE, "+-2"),
        ("insert plate", "corner radius", INSERT_CORNER, "+-2"),
        ("insert plate", "taper outside, length", 4 * (INSERT - WALL),
         "min"),
        ("insert plate", "inside face against shell", 0.0, "max 1"),
        ("N1 feed", "pipe outside", N_OD, "pipe"),
        ("N1 feed", "pipe wall", N_WALL, "pipe"),
        ("N1 feed", "z of the flange face", Z_N1, "+-5"),
        ("N1 feed", "crown (outside) to face", -crown - Z_N1, "+-5"),
        ("N2 product", "pipe outside", N_OD, "pipe"),
        ("N2 product", "pipe wall", N_WALL, "pipe"),
        ("N2 product", "z of the flange face", Z_N2, "+-5"),
        ("flange DN 100", "outside", f1[0], "PN 16"),
        ("flange DN 100", "bolt circle", f1[1], "PN 16"),
        ("flange DN 100", "thickness", f1[2], "PN 16"),
        ("flange DN 100", "height", f1[3], "PN 16"),
        ("flange DN 100", "hole diameter, 8 holes", f1[4], "PN 16"),
        ("N3 side port", "pipe outside", P_OD, "pipe"),
        ("N3 side port", "pipe wall", P_WALL, "pipe"),
        ("N3 side port", "z of the axis", Z_PORT, "+-3"),
        ("N3 side port", "angle, degrees", PORT_ANGLE, "+-1"),
        ("N3 side port", "vessel axis to flange face", PORT_FACE, "+-5"),
        ("flange DN 150", "outside", f3[0], "PN 16"),
        ("flange DN 150", "bolt circle", f3[1], "PN 16"),
        ("flange DN 150", "thickness", f3[2], "PN 16"),
        ("flange DN 150", "height", f3[3], "PN 16"),
        ("flange DN 150", "hole diameter, 8 holes", f3[4], "PN 16"),
        ("strainer", "tube outside", STRAINER_OD, "+-0.5"),
        ("strainer", "tube wall and end plate", STRAINER_T, "sheet"),
        ("strainer", "length beyond the inside of the crown",
         STRAINER_IN, "+-3"),
        ("strainer", "the same, N2, end plate without holes",
         STRAINER_TOP, "+-3"),
        ("strainer", "hole diameter", HOLE, "+-0.2"),
        ("strainer", "triangular pitch", PITCH, "+-0.2"),
        ("strainer", "opening of the cloth", MESH, "18 mesh"),
        ("strainer", "wire of the cloth", WIRE, "18 mesh"),
        ("skirt", "outside diameter", D + 2 * WALL, "+-3"),
        ("skirt", "wall", SKIRT, "plate"),
        ("skirt", "z of the upper edge", Z_SKIRT, "+-3"),
        ("skirt", "width of the pipe opening", SKIRT_HOLE, "+-5"),
        ("skirt", "z of the axis of this opening", Z_HOLE, "+-5"),
        ("base ring", "z of the underside", Z_BASE, "+-5"),
        ("base ring", "outside diameter", BASE_OD, "+-3"),
        ("base ring", "inside diameter", BASE_ID, "+-3"),
        ("base ring", "thickness", BASE_T, "plate"),
        ("base ring", "bolt circle, 8 x M16", BOLT_CIRCLE, "+-2"),
        ("filling", "z of the top of the alumina",
         1000 * process.GUARD, "+-5"),
        ("filling", "z of the top of the zeolite",
         LENGTH - 1000 * process.BALLS, "+5 -10"),
        ("filling", "z of the top of the upper balls, level",
         LENGTH + D / 4 - STRAINER_TOP, "+0 -10"),
        ("filling", "inert balls below, diameter", BALL_LOW, "maker"),
        ("filling", "alumina beads, diameter", ALUMINA_BEAD, "maker"),
        ("filling", "inert balls above, diameter", BALL_TOP, "maker"),
        ("welds", "V angle, degrees", ANGLE, "+-5"),
        ("welds", "root gap", GAP, "+1 -0.5"),
        ("welds", "root face", FACE, "+0 -1"),
        ("welds", "nozzle bevel, degrees", BEVEL, "+-5"),
        ("welds", "nozzle root gap", NOZZLE_GAP, "+-1"),
        ("welds", "outside fillet of a nozzle, leg", FILLET, "+2 -0"),
    ]


# ---- 8. records -----------------------------------------------------------
CHOICES = [
    ("vessel_wall", WALL, "mm", "shell and heads, set by fatigue; heads: "
     "least after forming"),
    ("vessel_insert_wall", INSERT, "mm", "plate around the side port"),
    ("vessel_insert_size", INSERT_SIZE, "mm", "side of the square insert"),
    ("vessel_head_plate", HEAD_PLATE, "mm", "plate before forming a head"),
    ("vessel_head_edge", FLANGE_EDGE, "mm", "straight edge of a head; part "
     "of the shell length"),
    ("vessel_temperature_max", T_HOT, "C", "design metal temperature; above "
     "the hottest bed on the hot day, see hot_bed()"),
    ("vessel_temperature_min", T_COLD, "C", "lowest metal temperature, "
     "below the records of Herat and Kabul; impact test 27 J there"),
    ("vessel_nozzle_outer_diameter", N_OD, "mm", "N1 feed, N2 product: "
     "DN 100, crown of the heads"),
    ("vessel_nozzle_wall", N_WALL, "mm", "schedule 80, recalled size"),
    ("vessel_port_height", Z_PORT, "mm", "axis of N3 above the lower "
     "tangent line"),
    ("vessel_nozzle_count", 3, "", "N1, N2, N3; gauge, relief and drain sit "
     "on the pipes, since each nozzle adds a weld under cycles"),
    ("vessel_skirt_wall", SKIRT, "mm", "skirt, outside diameter = shell"),
    ("vessel_base_height", -Z_BASE, "mm", "lower tangent line above the "
     "underside of the base ring"),
    ("vessel_anchor_bolts", BOLTS, "", "M16 on a circle of 700 mm"),
    ("vessel_strainer_length", STRAINER_IN, "mm", "N1, part inside the "
     "head"),
    ("vessel_strainer_length_top", STRAINER_TOP, "mm", "N2, part inside the "
     "head; end plate closed, balls up to its end"),
    ("vessel_ball_low", BALL_LOW, "mm", "inert balls of the lower head"),
    ("vessel_ball_top", BALL_TOP, "mm", "inert balls above the zeolite"),
]
FROM_31 = [
    ("vessel_design_pressure", 10, "bar", "design_pressure",
     "P_d, gauge"),
    ("vessel_corrosion_allowance", 1, "mm", "corrosion_allowance",
     "c_a, inside"),
    ("vessel_joint_efficiency", 1, "", "joint_efficiency",
     "E, spot radiography"),
    ("vessel_allowable_stress", 1, "MPa", "allowable_stress",
     "S of SA-516 grade 70; ASME table not opened"),
    ("vessel_yield", 1, "MPa", "yield", "SA-516 grade 70, least value"),
    ("vessel_tensile", 1, "MPa", "tensile", "SA-516 grade 70, least value"),
    ("vessel_pipe_allowable_stress", 1, "MPa", "pipe_allowable_stress",
     "SA-106 grade B; ASME table not opened"),
    ("vessel_port_outer_diameter", 1, "mm", "port_outer_diameter",
     "N3, DN 150, side port for emptying and inspection"),
    ("vessel_port_wall", 1, "mm", "port_wall", "N3, schedule 80"),
]


def rows():
    """(key, value, unit, digits, formula or meaning)."""
    w, h, o, f = wall(), hydrotest(), openings(), fatigue()
    q, st, u, m = support_load(), strainer(), nozzle_velocity(), masses()
    k, site = skirt(), skirt(QUAKE_HERAT)
    metal = sum(x[4] * x[5] for x in welds()) * RHO
    layer = {n: kg for n, _, kg in fill()}
    balls = sum(kg for n, kg in layer.items() if n.startswith("balls"))
    seams = f["longitudinal seam"], f["girth seams"]
    herat, real = fatigue(pressure_range_herat()), poured()
    count = cycles_per_year() * demand.YEARS
    return [
        ("vessel_wall_needed", w["shell"], "mm", 3,
         "P R/(S E - 0.6 P), corroded R, without allowance"),
        ("vessel_head_needed", w["head"], "mm", 3,
         "P D/(2 S E - 0.2 P), corroded D, without allowance"),
        ("vessel_mawp_shell", w["mawp_shell"], "bar", 1,
         "S E t/(R + 0.6 t), corroded, gauge; the plate still says 10"),
        ("vessel_mawp_head", w["mawp_head"], "bar", 1,
         "2 S E t/(D + 0.2 t), corroded, gauge"),
        ("vessel_test_pressure", h["pressure"], "bar", 1,
         "max(1.43 P, 1.25 P), gauge, water; ped2014 7.4"),
        ("vessel_test_stress", h["stress"], "MPa", 1,
         "(P_T + water column)(D + t)/(2 t), new wall"),
        ("vessel_test_of_yield", h["of_yield"], "", 3,
         "test stress / yield strength"),
        ("vessel_crown_area_ratio", o["crown"]["ratio"], "", 2,
         "metal present / metal needed at N1, N2; must be >= 1"),
        ("vessel_port_area_ratio", o["port"]["ratio"], "", 2,
         "metal present / metal needed at N3; must be >= 1"),
        ("vessel_pressure_range", 10 * pressure_range(), "bar", 3,
         "highest - lowest bed pressure in one cycle"),
        ("vessel_cycles_design", count, "", 0,
         "cycles per year x 10 years, one per cycle time"),
        ("vessel_hoop_range", mean_range(WALL), "MPa", 2,
         "dP (D + 2 c_a + t_c)/(2 t_c)"),
        ("vessel_life_crown", f["crown nozzles N1 N2"][2], "year", 1,
         "1/Miner sum, K = 2, class 90/1.35: the weld that decides"),
        ("vessel_life_crown_herat", herat["crown nozzles N1 N2"][2], "year",
         1, "the same with vessel_pressure_range_herat; write: about 22 "
         "years (a life is rounded down)"),
        ("vessel_pressure_range_herat", 10 * pressure_range_herat(), "bar",
         2, "P_F - P_atm: upper bound in Herat, 6.0 - 0.90"),
        ("vessel_life_port", f["side port N3"][2], "year", 0,
         "the same, K = 2.5, 12 mm plate"),
        ("vessel_life_insert", f["edge of the insert"][2], "year", 0,
         "the same, K = hole x offset of the middle lines"),
        ("vessel_life_seams", min(x[2] for x in seams), "year", 0,
         "the same, worst of L1 and C1, both welded from two sides"),
        ("vessel_life_closing", f["closing seam C2 (class 71)"][2], "year",
         0, "the same, closing girth seam C2: K 1.30, class 71 (assumed), "
         "root fully fused from outside"),
        ("vessel_life_skirt", f["skirt weld (class 71)"][2], "year", 0,
         "the same, class 71 (assumed)"),
        ("vessel_bed_load", 1000 * q["load"], "kPa", 1,
         "g sum(m)/A + dp of 20 kPa, at the lower tangent line"),
        ("vessel_bed_load_force", q["force"] / 1000, "kN", 2,
         "bed load x A; carried by the balls and the lower head"),
        ("vessel_bed_drop_down", 1000 * max(q["blowdown"], q["equalise"]),
         "kPa", 2, "largest loss with downward flow; below 20 kPa"),
        ("vessel_strainer_open_ratio", st["ratio"], "", 2,
         "open area of the clean strainer of N1 / bore of its tube"),
        ("vessel_strainer_open_ratio_top", st["ratio_top"], "", 2,
         "the same for N2: phi 4 d l/(d - 2 t)^2, side only; must be >= 1"),
        ("vessel_nozzle_velocity_blowdown", u["blowdown"], "m/s", 1,
         "n R T/(P a_n), chosen waste path fully open at once, N1"),
        ("vessel_nozzle_velocity_equalise", u["equalise"], "m/s", 1,
         "u_down A/a_n, first moment, N2 of the empty bed"),
        ("vessel_shell_blank", shell_blank(), "mm", 1, "pi (D + t)"),
        ("vessel_head_blank", head_blank(), "mm", 0,
         "sqrt(4 A_head/pi + 4 d_m s_f), first estimate"),
        ("vessel_ball_mass", balls, "kg", 1,
         "bulk density x (2 heads + top layer), both heads full; used for "
         "loads, upper bound"),
        ("vessel_ball_mass_poured", real["balls"], "kg", 1,
         "that - bulk density x vessel_top_free_volume: what goes in"),
        ("vessel_top_free_volume", 1000 * real["free"], "L", 1,
         "pi a^2 b (2/3 - x + x^3/3), x = (b - l)/b: head above the end of "
         "the strainer of N2, no balls"),
        ("vessel_zeolite_space", LENGTH - 1000 * process.GUARD, "mm", 0,
         "height above the alumina up to the tangent line; the zeolite "
         "needs 1200, the balls give the reserve"),
        ("vessel_mass_steel", m["steel"], "kg", 0,
         "sum of rho x area x thickness, skirt included"),
        ("vessel_mass_operating", m["total"], "kg", 0,
         "steel + filling with both heads full: upper bound"),
        ("vessel_mass_test", m["test"], "kg", 0,
         "steel + water, no filling"),
        ("vessel_centre_height", m["centre"], "mm", 0,
         "sum(m z)/sum(m) above the underside of the base, full"),
        ("vessel_overturning_moment", k["M"] / 1e6, "kN m", 2,
         "a_e W h_c, a_e = 0.4 g"),
        ("vessel_skirt_stress", k["press"], "MPa", 2,
         "W/(pi d t) + 4 M/(pi d^2 t), pipe opening included"),
        ("vessel_anchor_pull", k["pull"] / 1000, "kN", 2,
         "4 M/(n d_b) - W/n, one bolt, a_e = 0.4 g"),
        ("vessel_anchor_pull_herat", site["pull"] / 1000, "kN", 2,
         "the same with 0.62 g, spectral value of Herat"),
        ("vessel_weld_metal", metal, "kg", 2,
         "sum of groove section x length, without caps"),
        ("vessel_weld_length_pressure",
         sum(x[4] for x in welds() if x[0][0] != "S") / 1000, "m", 2,
         "all welds that hold the pressure"),
    ]


def chapter(key):
    """Owner chapter of a key of this module."""
    if key in ("vessel_zeolite_space", "vessel_ball_mass"):
        return 34
    if "weld" in key:
        return 33
    words = ("strainer", "bed_", "ball", "blank", "insert_size", "height",
             "head_plate", "head_edge", "nozzle_velocity", "nozzle_count")
    if key != "vessel_centre_height" and any(x in key for x in words):
        return 32
    return 31


def records():
    """Records for bookdata.publish; the note begins with the formula."""
    out = {}
    for key, scale, unit, name, note in FROM_31:
        r = _constant_record(name)
        out[key] = {"value": round(scale * r["value"], 6), "unit": unit,
                    "note": note, "tag": r["tag"], "source": r["source"],
                    "retrieved": r["retrieved"]}
    for key, value, unit, note in CHOICES:
        out[key] = {"value": value, "unit": unit, "note": note,
                    "tag": "assumed", "retrieved": TODAY,
                    "source": "chosen for teaching "
                    "(companion/design/vessel.py)"}
    out["vessel_material"] = {
        "value": "SA-516 grade 70", "unit": "", "tag": "assumed",
        "note": "plate of shell and heads, normalised; pipe SA-106 grade B, "
        "flanges SA-105", "retrieved": TODAY,
        "source": "chosen for teaching; strengths from ssab516"}
    for key, value, unit, digits, note in rows():
        value = float(value)
        out[key] = {"value": round(value, digits) if digits else round(value),
                    "unit": unit, "note": note, "tag": "computed",
                    "source": "companion/design/vessel.py; illustrative, "
                    "with assumed inputs", "retrieved": TODAY}
    return out


def num(x):
    return f"{x:.3f}".rstrip("0").rstrip(".")


def report():
    lines = ["Adsorber vessel, one of four; * = not calculated here"]
    for key, r in records().items():
        mark = " " if r["tag"] == "computed" else "*"
        value = (r["value"] if isinstance(r["value"], str)
                 else f"{r['value']:.10g}")
        lines.append(f"{key:36}{value:>16}{mark} {r['unit']}")
    lines += ["", "Weld                       K   range MPa  allowed years"]
    for name, (k, rng, years) in fatigue().items():
        lines.append(f"{name:24}{k:6.2f}{rng:9.1f}{years:12.0f}")
    lines += ["", "Opening        d   needed  shell  nozzle mm2   ratio"]
    for name, r in openings().items():
        lines.append(f"{name:10}{r['d']:7.1f}{r['need']:8.0f}"
                     f"{r['shell']:7.0f}{r['nozzle']:8.0f}{r['ratio']:11.2f}")
    k, site, st = skirt(), skirt(QUAKE_HERAT), strainer()
    lines += ["", "Support with a_e = 0.4 g, and with 0.62 g"]
    for key, name, unit, by in (
            ("press", "skirt, pressed side", "MPa", 1),
            ("lift", "skirt, pulled side", "MPa", 1),
            ("bolt", "anchor bolt", "MPa", 1),
            ("bearing", "on the concrete", "MPa", 1),
            ("ring", "bending of the base ring", "MPa", 1),
            ("M", "overturning moment", "kN m", 1e6)):
        lines.append(f"{name:28}{k[key] / by:9.2f}{site[key] / by:9.2f} "
                     f"{unit}")
    hot = hot_bed()
    lines += ["", f"hot day, Herat: air to the beds {hot['feed']:.1f} C, "
              f"hottest bed {hot['bed']:.0f} C,",
              f"design temperature {T_HOT:.0f} C"]
    lines += ["", f"strainer of N1: end plate {st['end']:.1f} MPa, tube "
              f"{st['crush']:.2f} MPa",
              f"three {BALL_LOW:.0f} mm balls let {st['holds_low']:.2f} mm "
              f"pass (alumina {ALUMINA_BEAD:.0f} mm),",
              f"three {BALL_TOP:.0f} mm balls {st['holds_top']:.2f} mm "
              f"(zeolite {BEAD_MIN} mm and more)",
              "flange bolt at the test pressure: " + ", ".join(
                  f"DN {dn} {bolt_force(dn) / 1000:.1f} kN" for dn in FLANGE)]
    lines += ["", "Part                         number     kg"]
    lines += [f"{n:28}{i:5d}{kg:10.1f}" for n, i, kg, _ in bill()]
    lines += ["", "Filling                  litres       kg"]
    lines += [f"{n:22}{1000 * x:9.1f}{kg:9.1f}" for n, x, kg in fill()]
    return lines


def weld_report():
    lines = ["Main welds of one vessel (mm); every pressure weld has full "
             "penetration", "",
             "mark joint                   preparation                  t"
             " length   mm2"]
    for mark, joint, prep, t, length, area in welds():
        lines.append(f"{mark:4} {joint:24}{prep:26}{num(t):>4}{length:7.0f}"
                     f"{area:6.1f}")
    return lines + [
        "", "order: L1, P1, N3, F3, C1, S1; N2 in the loose upper head; C2",
        "last, root from outside with argon behind it; S2 before the skirt",
        "is fitted"]


def write_dimensions():
    lines = ["One adsorber vessel: complete list of dimensions, mm",
             "z upwards from the lower tangent line; textbook example, not "
             "for construction", ""]
    last = None
    for part, name, value, tol in dimensions():
        lines.append(f"{part if part != last else '':16}{name:40}"
                     f"{num(value):>9}  {tol}")
        last = part
    write_output(__file__, "vessel_dimensions", lines)
    path = os.path.join(HERE, "expected", "vessel_dimensions.csv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["part", "dimension", "value", "tolerance"])
        w.writerows([p, n, round(x, 3), t] for p, n, x, t in dimensions())


if __name__ == "__main__":
    write_output(__file__, "vessel", report())
    write_output(__file__, "vessel_welds", weld_report())
    write_dimensions()
