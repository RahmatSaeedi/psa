"""Machines, valves, tanks and electricity of the plant.

    python companion/design/equipment.py

A textbook example, not an approved design. All values are for ONE train
unless the note says otherwise. Order of the calculation:

 1. compressor  suction volume, pressures, power, heat          (Ch 24)
 2. air line    receiver, condensate, dryer, filters            (Ch 24)
 3. valves      Kv, pipe sizes, operations per year             (Ch 25)
 4. oxygen      buffer, delivery booster, delivery tank,
                filling of cylinders                            (Ch 26)
                restart after a grid cut, calls of the reserve  (Ch 23)
 5. power       load list, start, cable, generator, room air    (Ch 29)
 6. Kabul       the same machines there; what must change       (Ch 29, 45)

The relations are those of the owner chapters and are imported from
there. Pressures are absolute unless a name says gauge. Nm3: dry, 0 C,
101.325 kPa. Subscripts: 1 suction, 2 discharge, w water.
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys
from functools import lru_cache

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402
from ch05 import thermo5  # noqa: E402
from ch06 import gasflow  # noqa: E402
from ch23 import backup23  # noqa: E402
from ch24 import air24  # noqa: E402
from ch26 import filling26, realgas26, receiver26  # noqa: E402
from ch29 import power_site as el  # noqa: E402
from design import demand, hospital, outdoor, process  # noqa: E402
from psa.parameters import AIR, LILSX, MOL_PER_NM3, R  # noqa: E402
from psa.physics import equilibrium  # noqa: E402

TODAY = "2026-12-25"
BAR, T0 = 1e5, 273.15
HOURS = 8760
T_BED = process.BASE.T_feed    # K

# ---- choices (assumed, chosen for teaching) ------------------------------
# [start: choices]
PLATE = 510.0                  # m3/h at the suction, compressor chosen
MOTOR = 55.0                   # kW on the nameplate, compressor
RATED_GAUGE = 7.5              # bar, the machine can reach this
INTAKE_DROP = 1500.0           # Pa, intake filter
AIR_LOST = 0.03                # part of the air lost before the beds
TOLERANCE = 0.05               # maker's tolerance on the flow
SWING = 0.30                   # bar, pressure swing of the air receiver
COOLER = 10.0                  # K, aftercooler outlet above outdoor air
FAN = 2.2                      # kW, cooling fan inside the package
# bar lost between compressor and receiver, clean and at the end of life
LINE = {"cooler and separator": (0.05, 0.05),
        "coarse filter": (0.08, 0.25), "dryer": (0.05, 0.05),
        "fine filter": (0.08, 0.35), "carbon and dust filter": (0.10, 0.20),
        "pipe": (0.05, 0.05)}
RECEIVER = 6.0                 # m3, air receiver after the filters
DRYER_PLATE = 1200.0           # m3/h (20 C, 1 bar) on the nameplate
ROOM_HOT = 44.0                # C, compressor room on the hot day (Ch 29)
LINE_PRODUCT = 0.021           # m, product line, DN 20
BAND = 0.5                     # bar, load and unload of the compressor
XT = 0.70                      # pressure ratio factor of a valve
BUFFER = 1.0                   # m3, oxygen buffer of one train
TANKS, TANK_EACH = 2, 3.5      # delivery tank of the plant: equal vessels, m3
TANK = TANKS * TANK_EACH       # m3, both open, common to both trains
TANK_BORE, H_WALL = 1.2, 5.0   # m; W/(m2 K), gas to wall in the tank
TANK_LOW, TANK_HIGH = 7.0, 8.0    # bar, plant starts and stops
ETA_STAGE, ETA_BOOSTER = 0.8, 0.6    # gas path; shaft work to gas work
MOTOR_DELIVERY, MOTOR_FILLING = 2.2, 5.5       # kW, nameplates
STAGES_FILLING = 4
T_GAS = 40.0                   # C, oxygen after a cooler
LENGTH_CABLE, X_CABLE, COPPER = 60.0, 0.08, 35   # m, ohm/km, mm2
DIP = 0.25                     # allowed dip of the voltage
SETS = (60, 80, 100, 125, 150, 180, 200, 250, 300)    # kVA, sizes sold
DUCT_SHARE, DUCT_RISE, ROOM_RISE = 0.90, 20.0, 6.0    # -, K, K
# [end: choices]
# Values read by chapters 24 and 29 in makers' sheets
GA45 = (284 * 1.699011, 125 * 0.0689476, 58.0)    # m3/h, bar gauge, kW
IDLE = 79.9 / 301.0            # power unloaded / loaded, GA 250-5.2
VSD_IDLE, VSD_SLOPE = 0.0704, 0.9212    # line of Ch 24 through GA45VSD
F_IN = ((30, 1.11), (35, 1.0), (40, .81), (45, .67), (50, .55), (55, .45))
F_ROOM = ((25, 1.0), (30, .95), (35, .88), (40, .79), (45, .68))
F_BAR = ((4, .77), (5, .86), (6, .93), (7, 1.0), (8, 1.05), (10, 1.14))
DRYER_WATT = 1100.0 / 630.0    # W per m3/h of the plate, QX630S
ETA_MOTOR, COS_MOTOR, START_RATIO, AMPERE = 0.957, 0.83, 7.8, 100.0
FUEL, ETA_GENERATOR, DIESEL = 198.7, 0.92, 850.0    # g/kWh, -, g/L
REACTANCE = 0.20               # per unit of the set; four points of the dip
#                                curve of a 150 kVA set (Ch 29, kohlerb165)
REST_COS = 0.3                 # power factor of a standing motor (Ch 29)
# The first design, kept only to show what revision 2 changed
FIRST_TANK, FIRST_GENERATOR = 3.0, 100    # m3, kVA
V_OXYGEN = 30.0                # m/s, oxygen that hits a wall, 3 to 15 bar
#                                absolute (aiga021, opened by Ch 25)
CYCLES_SERVICE = 1.5e6         # first service, bearings and seals (valmet2022)


def between(table, x):
    """Straight line between the points of a maker's table."""
    for (a, u), (b, v) in zip(table, table[1:]):
        if a <= x <= b:
            return u + (v - u) * (x - a) / (b - a)
    raise ValueError(f"{x} is outside the table")


def site(city, case="hot"):
    """P (Pa), t (C) and water pressure (Pa) outdoors."""
    c = outdoor.conditions(city)
    return (c["pressure_standard"] * 1000, c["temperature_" + case],
            c["water_pressure_" + case] * 1000)


# [start: compressor]
def set_pressure():
    """Discharge pressure (Pa) in the worst case: filters at the end of
    life, P2 = P_receiver + swing/2 + sum of the losses."""
    lost = sum(old for _, old in LINE.values())
    return process.BASE.P_feed + (SWING / 2 + lost) * BAR


def suction(city, feed=None, case="hot", tolerance=TOLERANCE):
    """Volume (m3/h) that the compressor must take in for `feed` Nm3/h of
    dry air to the beds: V = F (P0/(P1 - p_w)) (T1/T0) / ((1 - l)(1 - d)),
    l = air lost, d = tolerance of the plate, P1 behind the filter."""
    feed = process.feed_flow(process.RECOVERY) if feed is None else feed
    return air24.plate(feed, *site(city, case), INTAKE_DROP, AIR_LOST,
                       tolerance)


def ideal_power(volume, p1, p2):
    """Isentropic power (kW), one stage:
    W = P1 V (gamma/(gamma-1)) ((P2/P1)^((gamma-1)/gamma) - 1)."""
    return el.stage_power(volume, p1, p2, 1.0)


@lru_cache(maxsize=None)
def package_efficiency():
    """eta = isentropic power / electric power of the whole package, from
    one data sheet (suction 1 bar)."""
    volume, gauge, power = GA45
    return ideal_power(volume, BAR, (1 + gauge) * BAR) / power


def package_power(volume, city, p2):
    """Electric power (kW) of the package, fan and motor included."""
    p1 = site(city)[0] - INTAKE_DROP
    return ideal_power(volume, p1, p2) / package_efficiency()


def shaft(package):
    """Motor output (kW) for the screw: (package - fan) x motor efficiency."""
    return (package - FAN) * ETA_MOTOR
# [end: compressor]


# [start: water]
def water_split(case):
    """Condensate (kg/h) in the aftercooler and in the dryer, Herat.

    omega = p_w/(P - p_w) mol per mol dry air. After the cooler omega is
    at most its value for saturated air; the dryer takes the rest."""
    p1, t1, p_w = site("herat", case)
    total = process.water(p_w / 1000, p1 / 1000)
    line = set_pressure() - LINE["cooler and separator"][1] * BAR
    t2 = t1 + COOLER
    left = min(total["intake"], process.feed_flow(process.RECOVERY)
               * MOL_PER_NM3 * process.M_WATER
               * air24.omega(air24.psat(t2), line))
    return {"cooler": total["intake"] - left, "dryer": left - total["beds"],
            "temperature": t2}


def dryer(city, room=None):
    """Nameplate flow (m3/h at 20 C, 1 bar) that the dryer needs.

    `room` (C) is the air that cools the aftercooler and the condenser of
    the dryer; None = outdoor air, by a duct. That is the condition under
    which the chosen plate is enough. "full" is the need when the whole
    delivery of the compressor passes, V_plate/V of the design flow larger.

    V_plate = V / (f_in f_room f_bar): a hotter inlet brings more vapour,
    a hotter room takes less heat, a lower pressure leaves more vapour."""
    feed = process.feed_flow(process.RECOVERY) / (1 - AIR_LOST)
    flow = feed * 1.01325 * 293.15 / T0
    p1, t1, p_w = site(city)
    t_room = t1 if room is None else room
    lost = LINE["cooler and separator"][1] + LINE["coarse filter"][1]
    gauge = set_pressure() / BAR - lost - 1.0
    factor = (between(F_IN, t_room + COOLER) * between(F_ROOM, t_room)
              * between(F_BAR, gauge))
    all_air = el.normal_flow(PLATE, p1 - INTAKE_DROP, p_w, t1) * (
        1.01325 * 293.15 / T0)
    return {"flow": flow, "factor": factor, "plate": flow / factor,
            "full": all_air / factor}
# [end: water]


# [start: valves]
def sonic(kv):
    """Choked flow / inlet pressure, mol/(s bar), air at 25 C (Ch 6)."""
    return gasflow.valve_mass_flow(kv, BAR, 0.0, XT, T_BED) / gasflow.M


def valve_flow(kv, p1, p2):
    """mol/s through a valve; pressures in bar."""
    if p1 <= p2:
        return 0.0
    return gasflow.valve_mass_flow(kv, p1 * BAR, p2 * BAR, XT,
                                   T_BED) / gasflow.M


def kv_of(size):
    """Kv (m3/h) of a valve of the simulator: `size` (mol/(s Pa m2)) x bed
    area x P1 is its choked flow, so Kv = size A 1e5 / sonic(1)."""
    return size * process.volumes()["area"] * BAR / sonic(1.0)


def held(pressure):
    """Moles in one bed at `pressure` (bar), air at 25 C: gas between and
    in the pellets + m sum q_i."""
    bed = process.BASE.bed
    eps = bed.eps_b + (1 - bed.eps_b) * LILSX.eps_p
    gas = (eps * process.volumes()["zeolite"] * pressure * BAR
           / (R * T_BED))
    q = equilibrium(LILSX, (AIR * pressure * BAR)[:, None], T_BED)
    return gas + process.bed()["mass"] * float(q.sum())


def capacity(pressure):
    """d(held)/dP, mol/bar."""
    return (held(pressure + 0.01) - held(pressure - 0.01)) / 0.02


def in_series(*kv):
    """1/Kv^2 of parts in a row add."""
    return 1 / math.sqrt(sum(1 / k**2 for k in kv))


def kv_pipe(diameter, length, elbows):
    """Kv of a pipe: 3600 A sqrt(2 (1e5/1000) / (f L/D + 30 f n + 1.5))."""
    f = gasflow.friction(2e5, gasflow.constant("steel_pipe_roughness")
                         / diameter)
    total = f * (length / diameter + 30 * elbows) + 1.5
    return 3600 * gasflow.area(diameter) * math.sqrt(2 * BAR / 1000 / total)


def blowdown_time(kv, high, low, steps=200):
    """Seconds from `high` to `low` bar: t = sum (dn/dP) dP / flow."""
    back, dp = process.BASE.P_waste / BAR, (high - low) / steps
    total = 0.0
    for i in range(steps):
        p = low + (i + 0.5) * dp
        total += capacity(p) * dp / valve_flow(kv, p, back)
    return total


KV_SILENCER, KV_WASTE = 80.0, 60.0
WASTE_LINE = (0.065, 4.0, 4)   # m bore, m, elbows


def waste_path():
    return in_series(KV_WASTE, kv_pipe(*WASTE_LINE), KV_SILENCER)
# [end: valves]


def bed_air_hot():
    """Air to the beds on the hot day of Herat, C: outdoor + approach of the
    aftercooler - 8.75 K, by which the dryer's outlet is colder (Ch 24)."""
    return site("herat")[1] + COOLER - 8.75


# [start: receiver]
@lru_cache(maxsize=None)
def feed_profile(dt=0.05):
    """Flow (mol/s) into the beds in one half cycle.

    A bed fills through the two-stage valve, dP/dt = n / (dn/dP), from the
    pressure after equalising; nothing flows during the equalisation. The
    curve is scaled to the mean feed flow, as in Ch 24."""
    small, full = kv_of(process.FEED_START), kv_of(process.BASE.C_feed)
    top = process.BASE.P_feed / BAR
    p = process.cycle_pressures()[0][1] / BAR
    plan, flows = process.PLAN, []
    leaving = process.CAPACITY * MOL_PER_NM3 / 3600
    for i in range(round((plan.t_pr + plan.t_ad) / dt)):
        kv = small if p < process.FEED_FULL_AT / BAR else full
        n = valve_flow(kv, top, p)
        out = leaving if i * dt >= plan.t_pr else 0.0
        p += (n - out) * dt / capacity(p)
        flows.append(n)
    flows += [0.0] * round(plan.t_eq / dt)
    mean = process.feed_flow(process.RECOVERY) * MOL_PER_NM3 / 3600
    scale = mean / (sum(flows) / len(flows))
    return [i * dt for i in range(len(flows) + 1)], [
        n * scale for n in flows]


def receiver():
    """Volume (m3) of the air receiver.

    pulse: V = R T dn_max / dP, dn_max = range of the running surplus
    load:  shortest load cycle of the compressor t = 4 V dP / (R T n_c)
    T is the hottest air behind the dryer, bed_air_hot()."""
    t_air = bed_air_hot() + T0
    times, flows = feed_profile()
    need, mean, _ = air24.pulse_receiver(times, flows, t_air, SWING * BAR)
    n_c = mean * PLATE / (suction("herat") * (1 - TOLERANCE))
    return {"need": need, "swing": SWING * need / RECEIVER, "t": t_air,
            "peak": max(flows) / mean,
            "cycle": 4 * RECEIVER * BAND * BAR / (R * t_air * n_c)}
# [end: receiver]


# [start: pipes]
def pipe(name):
    """Largest velocity, v = n R T / (P A) (m/s), and pressure drop (bar)
    from Darcy-Weisbach at that flow. bore (m), length (m), elbows, mol/s,
    pressure (bar), temperature (K)."""
    bore, length, elbows, n, p, t = PIPES[name]()
    r = gasflow.line(n, p * BAR, bore, length, 30 * elbows, 1.5,
                     gasflow.constant("steel_pipe_roughness"), t)
    return {"bore": bore, "v": r["v"], "drop": r["dp"] / BAR}


def _air():
    mean = process.feed_flow(process.RECOVERY) * MOL_PER_NM3 / 3600
    return (0.053, 15.0, 6, mean / (1 - AIR_LOST), set_pressure() / BAR,
            site("herat")[1] + COOLER + T0)


def _product():
    half = process.PLAN.t_cycle / 2
    n = (process.CAPACITY * MOL_PER_NM3 / 3600 * half
         / (half - process.PLAN.t_eq))
    return LINE_PRODUCT, 4.0, 4, n, process.BASE.P_feed / BAR, T_BED


@lru_cache(maxsize=None)
def product_peak():
    """Largest flow in the product line and the pressure there.

    The product valve passes gas only while the bed is above the buffer.
    The simulated history (companion/ch25/product25.py) gives the time t_o
    and the ratio peak/mean of that flow; the amount is that of the
    project: n_peak = (peak/mean) n_P t_half / t_o."""
    path = os.path.join(os.path.dirname(os.path.dirname(HERE)), "diagrams",
                        "data", "ch25-productflow.csv")
    with open(path, encoding="utf-8") as fh:
        rows = [[float(x) for x in r.values()] for r in csv.DictReader(fh)]
    mean, half = rows[0][4], process.PLAN.t_cycle / 2
    on = [r for r in rows if r[2] > 0.02 * mean]
    top, seconds = max(on, key=lambda r: r[2]), on[-1][0] - on[0][0]
    ratio = top[2] / (mean * half / seconds)
    n = process.CAPACITY * MOL_PER_NM3 / 3600 * half / seconds
    return {"seconds": seconds, "ratio": ratio, "n": ratio * n, "p": top[3]}


def product_bore_needed():
    """Least bore (m) for the velocity limit of oxygen at the peak:
    D = sqrt(4 n R T/(pi P v_max))."""
    k = product_peak()
    return math.sqrt(4 * k["n"] * R * T_BED / (math.pi * k["p"] * BAR
                                               * V_OXYGEN))


PIPES = {
    "air": _air,
    "feed": lambda: (0.053, 6.0, 4, max(feed_profile()[1]),
                     process.BASE.P_feed / BAR, T_BED),
    "equalise": lambda: (0.041, 3.0, 3, process.EQUALISE
                         * process.BASE.P_feed * process.volumes()["area"],
                         process.BASE.P_feed / BAR, T_BED),
    "product": _product,
    "product_peak": lambda: (LINE_PRODUCT, 4.0, 4, product_peak()["n"],
                             product_peak()["p"], T_BED),
}


def vent_velocity(bore=0.154):
    """Velocity (m/s) in the vent pipe behind the silencer when a bed at the
    pressure after equalising is opened, at the outdoor pressure."""
    p = process.cycle_pressures()[0][2] / BAR
    n = valve_flow(waste_path(), p, process.BASE.P_waste / BAR)
    return n * R * T_BED / process.BASE.P_waste / gasflow.area(bore)
# [end: pipes]


# [start: operations]
def operations():
    """Openings per year of a train that never stops, and actuator air.

    Each bed has two parallel feed valves (two stages), a waste and a
    product valve: 8 valves that open once in a cycle. The purge and the
    equalising valve open twice: 8 x 1 + 2 x 2 = 12 openings a cycle.
    Actuators (Ch 25): 75 mm x 20 mm, the waste valves 90 mm x 26 mm, all
    filled to 7 bar: 10 small and 2 large strokes a cycle."""
    year = HOURS * 3600 / process.PLAN.t_cycle
    swept = math.pi / 4 * (10 * 0.075**2 * 0.020 + 2 * 0.090**2 * 0.026)
    strokes = swept * 7 * BAR / (R * 293.15)
    return {"once": year, "twice": 2 * year, "all": 12 * year,
            "air": strokes / process.PLAN.t_cycle * 3600 / MOL_PER_NM3}
# [end: operations]


# [start: oxygen]
def usable(volume, high, low, celsius):
    """Nm3 between two pressures (bar): V (P1 - P2)/P0 x T0/T."""
    return (receiver26.usable(volume, high * BAR, low * BAR, celsius + T0)
            / MOL_PER_NM3)


@lru_cache(maxsize=None)
def delivery():
    """Booster of one train from the buffer to the delivery tank.

    Work of one stage, R T (g/(g-1)) (r^((g-1)/g) - 1), at the lowest
    suction pressure (Herat) and the stop pressure of the tank."""
    low = process.records()["product_pressure_min_herat"]["value"]
    r, t = TANK_HIGH / low, site("herat")[1] + T0
    n = process.CAPACITY * MOL_PER_NM3 / 3600
    work = filling26.staged(t, r, 1, 1.0)
    return {"ratio": r, "power": n * work / ETA_BOOSTER / 1000,
            "hot": filling26.stage_out(t, r, ETA_STAGE) - T0,
            "energy": work * MOL_PER_NM3 / ETA_BOOSTER / 3.6e6}


@lru_cache(maxsize=None)
def tank():
    """What the delivery tank can do, from the start pressure (worst
    moment) to the pressure that the pipeline regulator needs."""
    need, t = hospital.tank(), site("herat")[1]
    gas = usable(TANK, TANK_LOW, need, t)
    f = process.reserve()
    n = process.CAPACITY * MOL_PER_NM3 / 3600
    starts = receiver26.starts_max(n, TANK, (TANK_HIGH - TANK_LOW) * BAR,
                                   t + T0)
    return {"need": need, "gas": gas, "event": TANK_LOW - f["event_gas"]
            / usable(TANK, 1.0, 0.0, t), "peak": 60 * gas / f["peak"],
            "average": 60 * gas / f["average"], "starts": 3600 * starts,
            "volume": TANK * f["event_gas"] / gas}


def tank_wall(volume, count):
    """(length of the shell in m, inside surface in m2) of `count` equal
    tanks of bore D with two 2:1 heads: V = pi D^2 L/4 + pi D^3/12.
    Surface of one head 1.084 D^2."""
    d = TANK_BORE
    length = (volume / count - math.pi * d**3 / 12) / (math.pi / 4 * d**2)
    return length, count * (math.pi * d * length + 2 * 1.084 * d**2)


def reserve_calls(gas):
    """Times a year that the reserve cylinders must open (Ch 23):

        calls = stops of the whole plant + grid cuts x share,

    share = hours of the design day whose flow x restart time is more than
    `gas` (Nm3), the usable gas of the tank."""
    cuts = process.GRID_OUT * HOURS / backup23.OUTAGE
    flows = backup23.day()[0]
    share = sum(q * backup23.RESTART > gas for q in flows) / len(flows)
    return sum(f for _, f, _ in backup23.stops()) + cuts * share


@lru_cache(maxsize=None)
def restart(volume, count):
    """The tank after a grid cut: no train runs for the restart time, at
    the design peak, from the start pressure, on the hot day.

    need     V_g = Q_peak t_re                                    (Ch 23)
    volume   V = V_g P0 T/((P_start - P_need) T0), gas kept warm
    cooling  minutes covered if the gas cools and takes heat only from the
             wall, h A (T - T_gas): the hard case that sizes the tank
    refill   minutes to win back 15 min of mean flow with the spare flow"""
    low, t, f = hospital.tank(), site("herat")[1], process.reserve()
    n = f["peak"] * MOL_PER_NM3 / 3600
    need = f["peak"] * backup23.RESTART
    gas = usable(volume, TANK_LOW, low, t)
    seconds, _ = receiver26.discharge(
        volume, TANK_LOW * BAR, low * BAR, t + T0,
        H_WALL * tank_wall(volume, count)[1], n)
    return {"need": need, "gas": gas,
            "volume": need / usable(1.0, TANK_LOW, low, t),
            "peak": 60 * gas / f["peak"], "cooling": seconds / 60,
            "adiabatic": receiver26.adiabatic_time(
                volume, TANK_LOW * BAR, low * BAR, t + T0, n) / 60,
            "refill": 60 * f["average"] * backup23.RESTART
            / (process.CAPACITY - f["average"]),
            "calls": reserve_calls(gas)}


@lru_cache(maxsize=None)
def filling():
    """Booster that fills cylinders from the delivery tank to 150 bar.

    Energy: mean over the filling from 10 to 150 bar of the staged work;
    ratio of one stage r_t^(1/N); time = gas / spare flow of the train."""
    flow, low = constant("ch26_booster_flow"), TANK_LOW * BAR
    top = realgas26.pressure(realgas26.density(150e5, 293.15), 293.15)
    t = T_GAS + T0
    n, steps = flow * MOL_PER_NM3 / 3600, 200
    mean = sum(filling26.staged(t, max(1.0, p / low), STAGES_FILLING, 1.0)
               for p in (10e5 + (i + .5) * (top - 10e5) / steps
                         for i in range(steps))) / steps
    end = filling26.staged(t, top / low, STAGES_FILLING, 1.0)
    limit = filling26.ratio_limit(t, constant("ch26_ringed_limit") + T0,
                                  ETA_STAGE)
    return {"flow": flow, "stages": math.ceil(math.log(top / low)
                                              / math.log(limit)),
            "ratio": (top / low) ** (1 / STAGES_FILLING),
            "hot": filling26.stage_out(t, (top / low)
                                       ** (1 / STAGES_FILLING),
                                       ETA_STAGE) - T0,
            "energy": mean * MOL_PER_NM3 / ETA_BOOSTER / 3.6e6,
            "power": n * end / ETA_BOOSTER / 1000}
# [end: oxygen]


# [start: loads]
def filling_input():
    """Electric input (kW) of the filling booster, motor 87 %."""
    return filling()["power"] / 0.87


def loads(city="herat"):
    """[(name, electric input kW, cos phi, running normally, on the
    generator)], one train, hottest day, compressor at its rated point."""
    p1 = site(city)[0]
    screw = package_power(PLATE, city, p1 + RATED_GAUGE * BAR)
    return [
        ("compressor package", screw, COS_MOTOR, 1, 1),
        ("refrigerated dryer", DRYER_PLATE * DRYER_WATT / 1000, 0.75, 1, 1),
        ("delivery booster", delivery()["power"] / 0.85, 0.80, 1, 1),
        ("filling booster", filling_input(), 0.82, 1, 0),
        ("room fan", 1.5 / 0.84, 0.78, 1, 1),
        ("control and valves", 0.5, 0.95, 1, 1),
        ("lights and sockets", 1.5, 0.95, 1, 1)]


def total(city="herat", generator=False):
    """P (kW), Q (kvar), S (kVA): P and Q add, S = sqrt(P^2 + Q^2)."""
    return el.load_sum([(p, c, row[1] if generator else row[0])
                        for _, p, c, *row in loads(city)])


def start():
    """Starting current (A) and apparent power (kVA) of the main motor:
    direct k I_n; star-delta one third of both."""
    direct = START_RATIO * AMPERE
    return {"direct": direct, "star": direct / 3,
            "kva_direct": el.S3 * 0.4 * direct,
            "kva_star": el.S3 * 0.4 * direct / 3}


def generator(city, trains=1):
    """Three limits (kVA); the largest decides (Ch 29):
    alternator S/f_a, engine P/(0.8 f_e), start x S_st (1 - d)/d."""
    p, _, s = total(city, True)
    height, t = outdoor.HEIGHT[city], site(city)[1]
    needs = {"alternator": trains * s / el.alternator_factor(height, t),
             "engine": trains * p / 0.8 / el.engine_factor(height, t),
             "start": el.set_for_dip(start()["kva_star"], REACTANCE, DIP)}
    size = min(k for k in SETS if k >= max(needs.values()))
    return {**needs, "size": size, "factor": el.engine_factor(height, t),
            "dip": el.dip(start()["kva_star"], size, REACTANCE)}


def load_step(city, size):
    """Shares of the engine power 0.8 S f_e of a set of `size` kVA.

    running  all loads of one train
    start    standing motor in star, S_st cos_0 (1 - d)^2
    load     the compressor goes from idling to load, (1 - x0) P_screw
    The largest step that an engine accepts is printed by its maker."""
    power = 0.8 * size * el.engine_factor(outdoor.HEIGHT[city],
                                          site(city)[1])
    d = el.dip(start()["kva_star"], size, REACTANCE)
    return {"running": total(city, True)[0] / power,
            "start": start()["kva_star"] * REST_COS * (1 - d)**2 / power,
            "load": (1 - IDLE) * loads(city)[0][1] / power}


def cable():
    """Loss of voltage sqrt(3) I L (r cos + x sin), running and starting."""
    r = el.r_hot(el.R20[COPPER], 70)
    run = el.drop(AMPERE, LENGTH_CABLE, r, X_CABLE, COS_MOTOR)
    first = el.drop(start()["star"], LENGTH_CABLE, r, X_CABLE, 0.3)
    return {"run": run / 400, "start": first / 400}


def ventilation(city="herat"):
    """Air (m3/s) that carries the heat of one train out of the room:
    V = Q / (rho cp dT). Nearly all electric power becomes heat. A duct
    takes 90 % at 20 K, the room air takes the rest at 6 K."""
    p, t = site(city)[:2]
    heat = total(city)[0]
    return {"heat": heat,
            "duct": el.air_flow(DUCT_SHARE * heat, DUCT_RISE, p, t),
            "room": el.air_flow((1 - DUCT_SHARE) * heat, ROOM_RISE, p, t)}


def gas_hazard():
    """Fresh air (Nm3/h) that keeps a room safe in two faults.

    waste gas into the room: (y_a V + y_W W)/(V + W) >= 0.195
    product into the room:   (y_a V + y_P P)/(V + P) <= 0.235"""
    w = process.balance()["waste"]
    y_a, y_w = float(AIR[1]), w[1] / w.sum()
    low, high = (constant("oxygen_deficient_limit"),
                 constant("oxygen_enriched_limit"))
    return {"waste": w.sum() * (low - y_w) / (y_a - low),
            "product": process.CAPACITY * (process.PURITY - high)
            / (high - y_a)}
# [end: loads]


# [start: energy]
def energy(load, city="herat"):
    """Mean electric power (kW) and kWh/Nm3 at the share `load` of the
    capacity, at the mean temperature of the year.

    The compressor is larger than the beds need, so it idles even at full
    product. It is loaded for the share x = load V / V_plate of the time,
    V = suction volume (m3/h) for full product at the mean temperature:
        P_mean = P_plate (x0 + (1 - x0) x),    x0 = idle share.
    The delivery booster runs with the product; the other loads run all
    the time."""
    p1 = site(city)[0]
    t1 = outdoor.conditions(city)["temperature_mean"]
    feed = process.feed_flow(process.RECOVERY)
    # filters halfway through their life: mean of new and old losses
    p2 = set_pressure() - sum(b - a for a, b in LINE.values()) / 2 * BAR
    volume = air24.plate(feed, p1, t1, 0.0, INTAKE_DROP, AIR_LOST, 0.0)
    screw, x = package_power(PLATE, city, p2), load * volume / PLATE
    mean_screw = air24.load_unload(x, IDLE) * screw
    others = sum(p for name, p, *_ in loads(city) if name in (
        "refrigerated dryer", "room fan", "control and valves",
        "lights and sockets"))
    booster = delivery()["power"] / 0.85 * load
    mean = mean_screw + others + booster
    return {"screw": mean_screw, "power": mean, "loaded": x,
            "specific": mean / (load * process.CAPACITY),
            "vsd": (VSD_IDLE + VSD_SLOPE * x) * 1.04 * screw
            / (VSD_IDLE + VSD_SLOPE) - mean_screw}
# [end: energy]


# [start: kabul]
def simulated():
    """Project cycle at the two air pressures, same gauge pressure (Ch 29,
    companion/ch29/kabul_cycle.py, fast grid of companion/psa)."""
    path = os.path.join(os.path.dirname(HERE), "ch29", "expected",
                        "kabul_cycle.json")
    with open(path, encoding="utf-8") as fh:
        rows = json.load(fh)
    return rows["herat"], rows["kabul, same gauge"]


def kabul():
    """The machines of Herat moved to Kabul.

    The screw takes the same volume; the dry air in it follows
    (P1 - p_w)/T1. Product = plate / plate needed x capacity, with the
    recovery of the simulator at that pressure. The beds give more than
    that, because the pressure ratio is larger."""
    a, b = simulated()
    psi = b["recovery"] / a["recovery"]
    feed = process.feed_flow(process.RECOVERY * psi)
    plate = suction("kabul", feed)
    p1, t1, _ = site("kabul")
    volume = air24.plate(feed, p1, outdoor.conditions("kabul")
                         ["temperature_mean"], 0.0, INTAKE_DROP, AIR_LOST,
                         TOLERANCE)
    motor = (el.table(el.ABB_H, outdoor.HEIGHT["kabul"])
             * el.table(el.ABB_T, t1) / 1e4)
    p2 = p1 + set_pressure() - site("herat")[0]        # same gauge
    old = package_power(PLATE, "herat", set_pressure())
    return {"psi": psi, "plate": plate, "motor": MOTOR * motor,
            "product": process.CAPACITY * min(PLATE / plate,
                                              b["product"] / a["product"]),
            "product_mean": process.CAPACITY * min(
                PLATE / volume, b["product"] / a["product"]),
            "beds": process.CAPACITY * b["product"] / a["product"],
            "air": suction("herat") / suction("kabul"),
            "power": package_power(PLATE, "kabul", p2) / old,
            "power_new": package_power(plate, "kabul",
                                       p1 + RATED_GAUGE * BAR)}
# [end: kabul]


def rows():
    """(key, value, unit, digits, formula or meaning)."""
    p_h = site("herat")[0]
    need, p2 = suction("herat"), set_pressure()
    rated = package_power(PLATE, "herat", p_h + RATED_GAUGE * BAR)
    duty_volume = suction("herat", tolerance=0.0)
    duty = package_power(duty_volume, "herat", p2)
    ratio = p2 / (p_h - INTAKE_DROP)
    hot = thermo5.hot(site("herat")[1] + T0, ratio) - T0
    save = 1 - 2 * (ratio**(thermo5.K / 2) - 1) / (ratio**thermo5.K - 1)
    wet, dry, d = water_split("wet"), water_split("hot"), dryer("herat")
    r, ops, back = receiver(), operations(), process.cycle_pressures()[0][2]
    oil = d["flow"] * HOURS / 1e6             # kg/year for 1 mg/m3
    boost, store, fill = delivery(), tank(), filling()
    s, c, g, g2 = start(), cable(), generator("herat"), generator("herat", 2)
    p_all, p_gen = total(), total(generator=True)
    air, risk, k = ventilation(), gas_hazard(), kabul()
    k_air, k_gen, k_gen2 = (ventilation("kabul"), generator("kabul"),
                            generator("kabul", 2))
    f = process.reserve()
    first = demand.records()["demand_base_average"]["value"]
    share = f["average"] / process.CAPACITY
    full, day, early = energy(1.0), energy(share), energy(
        first / process.CAPACITY)
    pipes = {name: pipe(name) for name in PIPES}
    path = waste_path()
    new = restart(TANK, TANKS)
    old = restart(FIRST_TANK, 1)
    step, k_step = load_step("herat", g["size"]), load_step(
        "kabul", k_gen["size"])
    larger = total("kabul", True)[0] - loads("kabul")[0][1] + k["power_new"]
    out = [
        ("bed_air_temperature_hot", bed_air_hot(), "C", 2,
         "outdoor 42 + aftercooler 10 - 8.75 at the dryer: air to the beds, "
         "hot day, Herat"),
        ("compressor_suction_needed", need, "m3/h", 0,
         "V = F (P0/(P1 - p_w)) (T1/T0)/((1 - l)(1 - d)), hot day, Herat"),
        ("compressor_discharge_pressure", p2 / BAR, "bar", 2,
         "P2 = P_receiver + swing/2 + losses at the end of filter life"),
        ("compressor_discharge_gauge", (p2 - p_h) / BAR, "bar", 2,
         "P2 - P_atm in Herat, gauge; the set pressure"),
        ("compressor_pressure_ratio", ratio, "", 2,
         "P2/(P_atm - dP_filter), Herat"),
        ("compressor_package_efficiency", package_efficiency(), "", 3,
         "isentropic / electric power of the package, sheet of GA45VSD"),
        ("compressor_power_duty", duty, "kW", 1,
         "P1 V 3.5 (r^(2/7) - 1)/eta, electric, full product, hot day"),
        ("compressor_power_rated", rated, "kW", 1,
         "the same with the full plate and 7.5 bar gauge: for the supply"),
        ("compressor_shaft_power", shaft(rated), "kW", 1,
         "(package - fan) x motor efficiency; must be below the nameplate"),
        ("compressor_motor_limit_herat", MOTOR
         * el.table(el.ABB_T, site("herat")[1]) / 100, "kW", 1,
         "nameplate x factor of ABB for 42 C (below 1000 m)"),
        ("compressor_isentropic_temperature", hot, "C", 0,
         "T1 r^(2/7), dry one-stage machine: too hot, so oil injection"),
        ("compressor_two_stage_saving", save, "", 3,
         "1 - 2 (r^(1/7) - 1)/(r^(2/7) - 1), ideal gas work"),
        ("compressor_delivery_cold", el.normal_flow(
            PLATE, p_h - INTAKE_DROP, 0.0,
            outdoor.conditions("herat")["temperature_cold"]), "Nm3/h", 0,
         "V (P1/P0)(T0/T1) at the cold design temperature: most air that "
         "the relief valves can meet"),
        ("compressor_heat", duty, "kW", 1,
         "all electric power leaves as heat in the cooling air"),
        ("compressor_idle_share", IDLE, "", 3,
         "power unloaded / loaded, sheet of a GA 250-5.2"),
        ("compressor_vsd_saving", -day["vsd"], "kW", 2,
         "fixed speed - variable speed (4 % worse at full flow), mean day"),
        ("compressor_condensate_wet", wet["cooler"], "kg/h", 2,
         "intake - saturated air behind the aftercooler, wet case"),
        ("compressor_condensate_hot", dry["cooler"], "kg/h", 2,
         "the same on the hot day: the air stays unsaturated"),
        ("dryer_condensate_wet", wet["dryer"], "kg/h", 2,
         "water behind the cooler - water to the beds, wet case"),
        ("dryer_condensate_hot", dry["dryer"], "kg/h", 2,
         "the same on the hot day"),
        ("dryer_inlet_temperature", dry["temperature"], "C", 0,
         "outdoor + approach of the aftercooler, hot day, Herat"),
        ("dryer_flow", d["flow"], "m3/h", 0,
         "F/(1 - l) at 20 C and 1 bar, the state of the maker's plate"),
        ("dryer_factor", d["factor"], "", 3,
         "f_in f_room f_pressure, table of a maker, hot day, Herat"),
        ("dryer_plate_needed", d["plate"], "m3/h", 0,
         "V_plate = V/(f_in f_room f_pressure), Herat"),
        ("dryer_plate_full_flow", d["full"], "m3/h", 0,
         "the same for the whole delivery of the compressor"),
        ("dryer_plate_room_air", dryer("herat", ROOM_HOT)["plate"], "m3/h",
         0, "the same if aftercooler and condenser take the 44 C air of the "
         "room: more than the chosen plate, so both must have outdoor air"),
        ("dryer_power", DRYER_PLATE * DRYER_WATT / 1000, "kW", 2,
         "1100 W per 630 m3/h of the plate, scaled from one sheet"),
        ("filter_loss_new", sum(a for a, _ in LINE.values()), "bar", 2,
         "sum of the losses, compressor to receiver, clean"),
        ("filter_loss_old", sum(b for _, b in LINE.values()), "bar", 2,
         "the same when the filters must be changed"),
        ("filter_oil_before", 3.0 * oil, "kg/year", 2,
         "3 mg/m3 x flow x 8760 h, behind the compressor"),
        ("filter_oil_after", 0.01 * oil, "kg/year", 3,
         "0.01 mg/m3 x flow x 8760 h, class 1 of oil"),
        ("air_receiver_volume_needed", r["need"], "m3", 2,
         "V = R T dn_max/dP, range of the running surplus of the feed"),
        ("air_receiver_swing", r["swing"], "bar", 2,
         "R T dn_max/V with the chosen volume"),
        ("air_receiver_feed_peak", r["peak"], "", 2,
         "largest / mean flow into the beds"),
        ("air_receiver_load_cycle", r["cycle"], "s", 0,
         "4 V dP/(R T n_c), shortest load cycle of the compressor"),
        ("valve_feed_kv_start", kv_of(process.FEED_START), "m3/h", 2,
         "C A 1e5/sonic(1), first stage of the feed path"),
        ("valve_feed_kv_full", kv_of(process.BASE.C_feed), "m3/h", 2,
         "the same, fully open"),
        ("valve_feed_kv_second", kv_of(process.BASE.C_feed)
         - kv_of(process.FEED_START), "m3/h", 2,
         "full - first stage: the second of the two parallel feed valves"),
        ("valve_waste_kv_simulated", kv_of(process.BASE.C_waste), "m3/h",
         1, "the whole waste path of the simulator; the least size"),
        ("valve_waste_path_kv", path, "m3/h", 1,
         "(sum 1/Kv^2)^(-1/2) of valve, pipe and silencer"),
        ("valve_waste_time", blowdown_time(path, back / BAR, 1.2), "s", 1,
         "sum (dn/dP) dP/n, from the equalised pressure to 1.2 bar"),
        ("valve_product_kv", kv_of(process.BASE.C_product), "m3/h", 2,
         "C A 1e5/sonic(1)"),
        ("valve_purge_kv", kv_of(process.BASE.C_purge), "m3/h", 3,
         "the same; set by an orifice"),
        ("valve_equalise_kv", kv_of(process.EQUALISE), "m3/h", 2,
         "the same; smaller than in the base case, so the bed is not lifted"),
        ("valve_openings_once", ops["once"], "1/year", 0,
         "8760 x 3600/t_cycle: each feed, waste and product valve"),
        ("valve_openings_twice", ops["twice"], "1/year", 0,
         "twice that: purge and equalising valve"),
        ("valve_openings_train", ops["all"], "1/year", 0,
         "12 openings a cycle, all ten valves: 8 x 1 + 2 x 2"),
        ("valve_service_years_once", CYCLES_SERVICE / ops["once"], "year",
         2, "1.5 million/openings, first service, never stopped"),
        ("valve_service_years_twice", CYCLES_SERVICE / ops["twice"], "year",
         2, "the same for purge and equalising valve"),
        ("instrument_air_flow", ops["air"], "Nm3/h", 2,
         "10 strokes of 75 x 20 mm + 2 of 90 x 26 mm a cycle, 7 bar/(R T)")]
    for name, about in (("air", "compressor to receiver, hot day"),
                        ("feed", "receiver to bed, peak flow"),
                        ("equalise", "first moment, upper bound"),
                        ("product", "bed to buffer, mean over the 39 s of "
                         "the feed step; not the largest, see the peak"),
                        ("product_peak", "bed to buffer, largest flow")):
        out += [(f"line_{name}_velocity", pipes[name]["v"], "m/s", 1,
                 "n R T/(P A), " + about),
                (f"line_{name}_drop", pipes[name]["drop"], "bar", 3,
                 "(f L/D + 30 f n_elbow + 1.5) rho v^2/2, " + about)]
    out += [
        ("line_product_peak_flow", product_peak()["n"], "mol/s", 2,
         "(peak/mean) n_P t_half/t_o, t_o = line_product_open_time"),
        ("line_product_peak_pressure", product_peak()["p"], "bar", 2,
         "bed pressure at that moment, absolute, simulated"),
        ("line_product_open_time", product_peak()["seconds"], "s", 1,
         "part of a half cycle in which gas passes the product valve"),
        ("line_product_bore_needed", product_bore_needed(), "m", 4,
         "sqrt(4 n R T/(pi P v_max)), largest flow, v_max 30 m/s"),
        ("line_vent_velocity", vent_velocity(), "m/s", 0,
         "n R T/(P A) behind the silencer, first moment of the blowdown"),
        ("oxygen_tank_pressure_needed", store["need"], "bar", 2,
         "P_atm + pipeline set pressure + regulator drop, Herat"),
        ("oxygen_tank_volume_needed", store["volume"], "m3", 2,
         "gas of the 15-minute event between start and needed pressure"),
        ("oxygen_tank_gas", store["gas"], "Nm3", 2,
         "V (P_start - P_need)/P0 x T0/T, worst moment, hot day"),
        ("oxygen_tank_event_pressure", store["event"], "bar", 2,
         "start pressure - event gas x P0 T/(V T0)"),
        ("oxygen_tank_time_peak", store["peak"], "min", 1,
         "gas/design peak, no train running"),
        ("oxygen_tank_time_average", store["average"], "min", 1,
         "gas/design-day mean, no train running"),
        ("oxygen_tank_shell_length", tank_wall(TANK, TANKS)[0], "m", 2,
         "(V - pi D^3/12)/(pi D^2/4), one vessel, 2:1 heads, D 1.2 m"),
        ("oxygen_tank_restart_gas", new["need"], "Nm3", 2,
         "Q_peak t_re: design peak x 15 min, no train running"),
        ("oxygen_tank_volume_restart", new["volume"], "m3", 2,
         "restart gas x P0 T/((P_start - P_need) T0), gas kept warm"),
        ("oxygen_tank_time_cooling", new["cooling"], "min", 1,
         "covered at the design peak if the gas cools, h A = 5 W/(m2 K) x "
         "inside surface: sizes the tank"),
        ("oxygen_tank_time_adiabatic", new["adiabatic"], "min", 1,
         "P1 V/(R T) (1 - (P2/P1)^(1/1.4))/n: no heat at all, a bound"),
        ("oxygen_tank_refill_time", new["refill"], "min", 0,
         "15 min of design-day mean/(capacity - mean), one train"),
        ("reserve_calls", new["calls"], "1/year", 1,
         "stops of the plant + grid cuts x share of hours in which the "
         "tank is too small; design day"),
        ("grid_cut_count", process.GRID_OUT * HOURS / backup23.OUTAGE,
         "1/year", 0, "u_grid x 8760 h/mean cut of 4.38 h"),
        ("first_tank_gas", old["gas"], "Nm3", 2,
         "before revision 2: usable gas of the 3 m3 tank"),
        ("first_tank_time_peak", old["peak"], "min", 1,
         "before revision 2: gas/design peak"),
        ("first_reserve_calls", old["calls"], "1/year", 1,
         "before revision 2: every grid cut called the cylinders"),
        ("oxygen_tank_starts", store["starts"], "1/h", 2,
         "R T n/(4 V dP), most loadings per hour, at half demand"),
        ("delivery_booster_ratio", boost["ratio"], "", 2,
         "stop pressure of the tank/lowest buffer pressure, Herat"),
        ("delivery_booster_power", boost["power"], "kW", 2,
         "n R T 3.5 (r^(2/7) - 1)/eta, shaft, one stage"),
        ("delivery_booster_temperature", boost["hot"], "C", 0,
         "T (1 + (r^(2/7) - 1)/eta_s), outlet, not cooled"),
        ("delivery_booster_energy", boost["energy"], "kWh/Nm3", 3,
         "shaft work per Nm3 at the largest ratio"),
        ("filling_booster_stages_needed", fill["stages"], "", 0,
         "ln(P2/P1)/ln(r_max), r_max for the temperature limit"),
        ("filling_booster_stage_ratio", fill["ratio"], "", 2,
         "(P2/P1)^(1/N)"),
        ("filling_booster_temperature", fill["hot"], "C", 0,
         "T (1 + (r^(2/7) - 1)/eta_s), hottest stage outlet"),
        ("filling_booster_energy", fill["energy"], "kWh/Nm3", 3,
         "shaft work, mean over the filling from 10 to 150 bar"),
        ("filling_booster_power", fill["power"], "kW", 2,
         "shaft power at the end of the filling"),
        ("load_connected", 2 * p_all[0] - filling_input(), "kW", 1,
         "sum of all inputs: two trains and the one filling booster"),
        ("load_active", p_all[0], "kW", 1, "sum P, one train"),
        ("load_reactive", p_all[1], "kvar", 1, "sum P tan(phi)"),
        ("load_apparent", p_all[2], "kVA", 1, "sqrt(P^2 + Q^2)"),
        ("load_current", el.line_current(p_all[2]), "A", 0,
         "S/(sqrt(3) x 400 V)"),
        ("load_generator_active", p_gen[0], "kW", 1,
         "one train without the filling booster"),
        ("load_generator_apparent", p_gen[2], "kVA", 1, "the same, S"),
        ("motor_start_current_direct", s["direct"], "A", 0, "k I_n"),
        ("motor_start_current_star", s["star"], "A", 0, "k I_n/3"),
        ("motor_start_power_direct", s["kva_direct"], "kVA", 0,
         "sqrt(3) U k I_n"),
        ("motor_start_power_star", s["kva_star"], "kVA", 0,
         "one third of it: star-delta start"),
        ("cable_drop_running", c["run"], "", 4,
         "sqrt(3) I L (r cos + x sin)/U at the rated current"),
        ("cable_drop_start", c["start"], "", 4,
         "the same at the star-delta starting current, cos 0.3"),
        ("generator_limit_alternator", g["alternator"], "kVA", 0,
         "S/f_alternator, Herat, one train"),
        ("generator_limit_engine", g["engine"], "kVA", 0,
         "P/(0.8 f_engine), Herat, one train"),
        ("generator_limit_start", g["start"], "kVA", 0,
         "X S_start (1 - d)/d, star-delta"),
        ("generator_size", g["size"], "kVA", 0,
         "next size sold above the largest limit; one train, Herat"),
        ("generator_size_two_trains", g2["size"], "kVA", 0,
         "the same if both trains must run on it: needed in an outbreak "
         "with a grid cut, open decision of the hospital"),
        ("generator_limit_engine_two_trains", g2["engine"], "kVA", 0,
         "P/(0.8 f_engine), Herat, both trains"),
        ("generator_dip", g["dip"], "", 3, "X/(X + S_set/S_start), X 0.20"),
        ("first_generator_dip", el.dip(s["kva_star"], FIRST_GENERATOR,
                                       REACTANCE), "", 3,
         "the same with the 100 kVA set of the first design: too much"),
        ("generator_load_share", step["running"], "", 3,
         "P/(0.8 S f_engine), Herat, one train, hot day"),
        ("generator_step_start", step["start"], "", 3,
         "S_start cos_0 (1 - d)^2/(0.8 S f_engine), cos_0 = 0.3, star"),
        ("generator_step_load", step["load"], "", 3,
         "(1 - x0) P_screw/(0.8 S f_engine): idling -> load; the maker "
         "must confirm this step"),
        ("generator_engine_factor_herat", g["factor"], "", 3,
         "1 - 0.015 h/100 - 0.005 (t - 25)/5, engine without turbocharger"),
        ("generator_fuel_flow", FUEL * p_gen[0] / ETA_GENERATOR / DIESEL,
         "L/h", 1, "fuel per kWh x P/(eta rho), one train"),
        ("room_heat", air["heat"], "kW", 1, "all electric input, one train"),
        ("room_duct_flow", air["duct"], "m3/s", 2,
         "0.9 Q/(rho cp 20 K), exhaust duct of the package, hot day"),
        ("room_air_flow", air["room"], "m3/s", 2,
         "0.1 Q/(rho cp 6 K), room air, hot day"),
        ("room_air_for_waste_leak", risk["waste"], "Nm3/h", 0,
         "W (0.195 - y_W)/(y_air - 0.195), all waste gas in the room"),
        ("room_air_for_product_leak", risk["product"], "Nm3/h", 0,
         "P (y_P - 0.235)/(0.235 - y_air), all product in the room"),
        ("energy_specific_full", full["specific"], "kWh/Nm3", 3,
         "(P_plate (x0 + (1 - x0) x) + rest)/product, x = V/V_plate: "
         "the larger compressor idles; full load, mean temperature"),
        ("energy_specific_design_day", day["specific"], "kWh/Nm3", 3,
         "the same at the design-day mean, compressor idles in between"),
        ("energy_specific_first_year", early["specific"], "kWh/Nm3", 3,
         "the same at the mean demand of the first year"),
        ("energy_compressor_specific", full["screw"] / process.CAPACITY,
         "kWh/Nm3", 3, "P_plate (x0 + (1 - x0) x)/C, compressor package "
         "alone, idling included, full load"),
        ("energy_year_first", early["power"] * HOURS / 1000, "MWh/year", 0,
         "mean power x 8760 h, first year, one train; no cylinder filling"),
        ("energy_year_design", day["power"] * HOURS / 1000, "MWh/year", 0,
         "the same at the design-day mean: upper value, tenth year"),
        ("kabul_recovery_factor", k["psi"], "", 4,
         "recovery Kabul/Herat, simulator, same gauge pressure"),
        ("kabul_air_factor", k["air"], "", 4,
         "dry air in the same suction volume, Kabul/Herat, hot days"),
        ("kabul_train_product", k["product"], "Nm3/h", 1,
         "capacity x plate/plate needed there, hot day, worst tolerance"),
        ("kabul_train_product_mean", k["product_mean"], "Nm3/h", 1,
         "the same at the mean temperature; at most what the beds give"),
        ("kabul_beds_product", k["beds"], "Nm3/h", 1,
         "what the beds could give with enough air, simulator"),
        ("kabul_suction_needed", k["plate"], "m3/h", 0,
         "suction volume for the full capacity in Kabul, hot day"),
        ("kabul_power_factor", k["power"], "", 3,
         "power Kabul/Herat, same plate and same gauge pressure"),
        ("kabul_compressor_power_rated", k["power_new"], "kW", 1,
         "package with the larger suction at 7.5 bar gauge"),
        ("kabul_compressor_shaft_power", shaft(k["power_new"]), "kW", 1,
         "(package - fan) x motor efficiency, larger machine"),
        ("kabul_motor_limit", k["motor"], "kW", 1,
         "nameplate x ABB factors for 1790 m and 35 C"),
        ("kabul_dryer_plate_needed", dryer("kabul")["plate"], "m3/h", 0,
         "V/(f_in f_room f_pressure) in Kabul: the dryer is large enough"),
        ("kabul_generator_limit_engine", k_gen["engine"], "kVA", 0,
         "P/(0.8 f_engine), Kabul, one train"),
        ("kabul_generator_size", k_gen["size"], "kVA", 0,
         "next size sold, one train, Kabul"),
        ("kabul_generator_size_two_trains", k_gen2["size"], "kVA", 0,
         "the same for both trains"),
        ("kabul_generator_limit_engine_larger", larger / 0.8
         / k_gen["factor"], "kVA", 0,
         "the same with the larger compressor that Kabul needs"),
        ("kabul_generator_dip", k_gen["dip"], "", 3,
         "X/(X + S_set/S_start), one train, Kabul"),
        ("kabul_generator_load_share", k_step["running"], "", 3,
         "P/(0.8 S f_engine), Kabul, one train, hot day"),
        ("kabul_generator_step_load", k_step["load"], "", 3,
         "(1 - x0) P_screw/(0.8 S f_engine), Kabul"),
        ("kabul_engine_factor", k_gen["factor"], "", 3,
         "1 - 0.015 h/100 - 0.005 (t - 25)/5"),
        ("kabul_room_duct_flow", k_air["duct"], "m3/s", 2,
         "0.9 Q/(rho cp 20 K) in the thinner air of Kabul")]
    return out


CHOICES = [
    ("compressor_suction_flow", PLATE, "m3/h", "plate of the machine"),
    ("compressor_motor_power", MOTOR, "kW", "nameplate, shaft output"),
    ("compressor_rated_gauge", RATED_GAUGE, "bar",
     "gauge; the least value that WHO asks for"),
    ("compressor_stages", 1, "", "one oil-injected screw stage, fixed speed"),
    ("compressor_intake_drop", INTAKE_DROP / BAR, "bar", "intake filter"),
    ("compressor_air_lost", AIR_LOST, "", "l: drains, leaks, control air"),
    ("compressor_flow_tolerance", TOLERANCE, "", "d: maker's tolerance"),
    ("compressor_cooler_approach", COOLER, "K", "aftercooler - outdoors"),
    ("dryer_plate", DRYER_PLATE, "m3/h", "refrigerated dryer, chosen size; "
     "holds ONLY if aftercooler and condenser take outdoor air by duct"),
    ("filter_fine_grade", 0.01, "um", "fine coalescing filter"),
    ("filter_coarse_grade", 1.0, "um", "coarse coalescing filter"),
    ("filter_oil_limit", 0.01, "mg/m3", "total oil at the beds"),
    ("air_receiver_volume", RECEIVER, "m3",
     "one per train, behind dryer and filters"),
    ("valve_count_train", 10, "",
     "2 x (two parallel feed valves, waste, product) + purge + equalising"),
    ("valve_waste_kv", KV_WASTE, "m3/h", "waste valve alone"),
    ("valve_silencer_kv", KV_SILENCER, "m3/h", "clean silencer"),
    ("line_air_bore", 0.053, "m", "compressor to receiver, DN 50"),
    ("line_feed_bore", 0.053, "m", "receiver to bed, DN 50"),
    ("line_waste_bore", WASTE_LINE[0], "m", "bed to silencer, DN 65"),
    ("line_vent_bore", 0.154, "m", "silencer to the open air, DN 150"),
    ("line_equalise_bore", 0.041, "m", "bed to bed, DN 40"),
    ("line_product_bore", LINE_PRODUCT, "m", "bed to buffer, DN 20"),
    ("oxygen_buffer_volume", BUFFER, "m3", "one per train, at bed pressure"),
    ("oxygen_tank_volume", TANK, "m3",
     "delivery tank of the plant, all vessels together"),
    ("oxygen_tank_count", TANKS, "",
     "equal vessels side by side, both open; one can be shut for a test"),
    ("oxygen_tank_volume_each", TANK_EACH, "m3", "one vessel"),
    ("oxygen_tank_bore", TANK_BORE, "m", "inside diameter of one vessel"),
    ("oxygen_tank_wall_heat", H_WALL, "W/(m2 K)",
     "h, still gas to the wall while the tank empties"),
    ("first_tank_volume", FIRST_TANK, "m3",
     "before revision 2; only for the comparison"),
    ("first_generator_size", FIRST_GENERATOR, "kVA",
     "before revision 2; only for the comparison"),
    ("plant_restart_time", 60 * backup23.RESTART, "min",
     "t_re, from a grid cut to accepted product; to be measured"),
    ("oxygen_tank_start", TANK_LOW, "bar", "a train starts, absolute"),
    ("oxygen_tank_stop", TANK_HIGH, "bar", "the train idles, absolute"),
    ("delivery_booster_motor", MOTOR_DELIVERY, "kW",
     "one per train, oil-free; a non-return bypass lets gas pass it"),
    ("filling_booster_flow", constant("ch26_booster_flow"), "Nm3/h",
     "one for the plant; only spare product is filled"),
    ("filling_booster_stages", STAGES_FILLING, "", "N, cooled between"),
    ("filling_booster_motor", MOTOR_FILLING, "kW", "nameplate"),
    ("motor_efficiency", ETA_MOTOR, "", "ABB IE4, 55 kW, read by Ch 29"),
    ("motor_power_factor", COS_MOTOR, "", "the same motor"),
    ("motor_rated_current", AMPERE, "A", "the same motor, 400 V"),
    ("motor_start_ratio", START_RATIO, "", "k = I_start/I_n, same motor"),
    ("cable_section", COPPER, "mm2", "copper, to the compressor"),
    ("cable_length", LENGTH_CABLE, "m", "board to compressor"),
    ("generator_dip_allowed", DIP, "", "largest dip of the voltage"),
]


def chapter(key):
    """Owner chapter of a key of this module."""
    for number, starts in (
            (23, ("reserve_calls", "first_reserve", "grid_cut",
                  "plant_restart")),
            (24, ("bed_air", "compressor", "dryer", "filter_", "air_receiver")),
            (25, ("valve", "line_", "instrument")),
            (26, ("oxygen", "first_tank", "delivery", "filling"))):
        if key.startswith(starts):
            return number
    return 29


def records():
    """Records for bookdata.publish; the note begins with the formula."""
    out = {}
    for key, value, unit, note in CHOICES:
        out[key] = {"value": round(value, 6), "unit": unit, "note": note,
                    "tag": "assumed", "retrieved": TODAY, "source":
                    "chosen for teaching (companion/design/equipment.py)"}
    for key, value, unit, digits, note in rows():
        value = float(value)
        out[key] = {"value": round(value, digits) if digits else round(value),
                    "unit": unit, "note": note, "tag": "computed",
                    "source": "companion/design/equipment.py; illustrative, "
                    "with assumed inputs", "retrieved": TODAY}
    out["generator_reactance"] = {
        "value": REACTANCE, "unit": "", "note": "X, per unit of the set; "
        "four points of the printed dip curve of a 150 kVA set give it",
        "tag": "document", "retrieved": TODAY, "source":
        "data sheet of a 150 kVA set, p. 3, as read for chapter 29 "
        "(kohlerb165)"}
    out["line_product_velocity_limit"] = {
        "value": V_OXYGEN, "unit": "m/s", "note": "v_max of oxygen where it "
        "hits a wall, 3 to 15 bar absolute", "tag": "document",
        "retrieved": TODAY, "source": "AIGA 021 (aiga021), as read for "
        "chapter 25"}
    out["load_list"] = {
        "value": [[n, round(p, 2), c, a, b] for n, p, c, a, b in loads()],
        "unit": "kW", "note": "rows: name, electric input (kW), cos phi, "
        "runs normally, runs on the generator; one train, hot day, Herat",
        "tag": "computed", "retrieved": TODAY, "source":
        "companion/design/equipment.py; illustrative, with assumed inputs"}
    return out


def report():
    lines = ["Equipment, one train unless stated"]
    for key, r in records().items():
        if key == "load_list":
            continue
        mark = "*" if r["tag"] == "assumed" else " "
        lines.append(f"{key:36}{r['value']:>12.10g}{mark} {r['unit']}")
    lines += ["* chosen for teaching", "",
              "Load list, one train    input kW  cos  normal  generator"]
    return lines + [f"{n:24}{p:8.2f}{c:6.2f}{a:6}{b:9}"
                    for n, p, c, a, b in loads()]


if __name__ == "__main__":
    write_output(__file__, "equipment", report())
