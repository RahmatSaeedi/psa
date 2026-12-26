"""Hospital side of the project: pipeline, changeover, cylinder manifold.

    python companion/design/hospital.py

A textbook example, not an approved design. The relations of a pipe, a
ring and the source steps are those of chapter 30 (companion/ch30), the
real gas of a cylinder is that of chapter 26 (companion/ch26); this module
applies them to the design year and to the outbreak.

 1. flows       chapter 30: everything downstream; x growth of 10 years
 2. sizes       least copper tube whose loss per metre is allowed
 3. pressure    ring with its worst section closed, every branch end
 4. changeover  window for the set pressure of the second source
 5. manifold    cylinders for the backup volume; how long they last

Pipeline pressures are gauge, in bar; the tank pressure is absolute.
Pipe flows are L/min at 20 C, 101.325 kPa; source flows are Nm3/h.
Lengths are assumed. No paid standard was read (ISO 7396-1, NFPA 99).
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, write_output  # noqa: E402
from ch26 import realgas26 as gas  # noqa: E402
from ch30 import ch30_pipeline as pipe  # noqa: E402
from design import demand, outdoor, process  # noqa: E402

TODAY = "2026-12-25"
BAR = 1e5

# ---- choices (assumed, chosen for teaching) ------------------------------
# [start: choices]
MAIN = [("M1", 120, 42), ("M2", 45, 35), ("M3", 45, 35), ("M4", 60, 35),
        ("M5", 110, 35)]       # name, m, mm; M2 to M5 are the ring
BRANCH = {                     # name: (node, m)
    "emergency": (1, 30), "theatres": (1, 30), "family": (2, 40),
    "wards": (3, 40), "high dependency": (4, 25), "intensive care": (4, 25)}
LEAST = 22                     # mm, least tube of the distribution
SET_1 = pipe.P_SET / BAR       # bar, first source: the PSA plant
SET_2 = 3.98                   # bar, second source: the manifold
DROOP = 0.10                   # bar, regulator, no flow -> design flow
NON_RETURN = 0.05              # bar, valve of each source
GAP = 0.10                     # bar, between two sources
REGULATOR = 0.30               # bar, least drop over the plant regulator
SUPPLY_EXTRA = 1.25            # source line / design flow
CONNECTED_HOURS = 4.0          # h, connected cylinders, outbreak
BANK = 10                      # cylinders in one bank
FULL, EMPTY = 150.0, 14.0      # bar absolute at 20 C, start and changeover
STORE = 20.0                   # C, heated cylinder room
# [end: choices]
GROWTH = demand.growth(demand.YEARS)
PLACES = (sum(a.beds for a in demand.AREAS) + demand.THEATRES
          + demand.RECOVERY)


# [start: flows]
def flows(case):
    """(flow of M1, {branch: flow}) in L/min.

    first     first year, chapter 30: all beds at once in the two critical
              wards, else Q = sum n a q + kappa sqrt(sum n a (1 - a) q^2)
    design    the same x (1 + g)^10
    outbreak  design, one operating room, plus the severe patients of the
              outbreak in the wards; the critical ones lie in intensive
              care, where every bed already counts with 60 L/min
    """
    k = 1.0 if case == "first" else GROWTH
    main = k * pipe.section_flows()["M1"]
    out = {"emergency": pipe.level(["emergency"])[1],
           "theatres": pipe.THEATRE,
           "family": pipe.level(pipe.FAMILY)[1],
           "wards": pipe.level(pipe.WARDS)[1],
           "high dependency": pipe.HDU, "intensive care": pipe.ICU}
    out = {name: k * q for name, q in out.items()}
    if case == "outbreak":
        extra = demand.OUTBREAK * demand.SEVERE * demand.SEVERE_FLOW \
            / (1 - demand.LEAK)
        less = out["theatres"] - 50
        out["wards"] += extra
        out["theatres"] = 50.0
        main += extra - less
    return main, out
# [end: flows]


# [start: size]
def gradient():
    """Allowed loss, Pa per m of real length: g = dP_allow / L_path."""
    return pipe.LOSS / sum(length for _, length in pipe.PATH)


def tube(q):
    """(least inside diameter in m, chosen outside diameter in mm).

    D = (8 f F rho_b P_b Q^2 / (pi^2 P g))^(1/5), F = 1.3 for fittings;
    then the first tube that is not smaller, at least LEAST.
    """
    need = pipe.bore_needed(pipe.P_SET + pipe.PATM, gradient(), q)
    return need, min(s for s, d in pipe.BORE.items()
                     if d >= need and s >= LEAST)


def branch_sizes():
    """Every branch is sized for its largest flow of the three cases."""
    cases = [flows(c)[1] for c in ("first", "design", "outbreak")]
    return {b: tube(max(c[b] for c in cases))[1] for b in BRANCH}
# [end: size]


def after(p, length, size, q):
    """Gauge pressure (Pa) at the end: P2^2 = P1^2 - 1.3 f L G^2 R T/(D M)."""
    square = (p + pipe.PATM)**2 - pipe.squares(length, pipe.BORE[size], q)
    return math.sqrt(square) - pipe.PATM


# [start: network]
def network(case, cut=None):
    """{branch: gauge pressure (bar) at its last outlet}, source at SET_1,
    without regulator droop and non-return valve. `cut`: closed section of
    the ring, 0 to 3 = M2 to M5. The last 5 m of 15 mm carry 60 L/min."""
    main, q = flows(case)
    p1 = after(SET_1 * BAR, *MAIN[0][1:], main)
    ring = [(length, pipe.BORE[size]) for _, length, size in MAIN[1:]]
    loads = [q["family"], q["wards"],
             q["high dependency"] + q["intensive care"]]
    nodes = [p1] + pipe.ring_pressures(p1, ring, pipe.ring(ring, loads, cut),
                                       cut)
    sizes, out = branch_sizes(), {}
    for name, (node, length) in BRANCH.items():
        end = after(nodes[node - 1], length, sizes[name], q[name])
        out[name] = after(end, pipe.DROP, 15, pipe.DROP_FLOW) / BAR
    return out


def loss(case, any_cut=True):
    """(largest loss in bar, branch) from the regulator to an outlet; with
    any_cut the worst closed section of the ring counts."""
    cuts = (None, 0, 1, 2, 3) if any_cut else (None,)
    return max((SET_1 - p, name) for cut in cuts
               for name, p in network(case, cut).items())
# [end: network]


# [start: changeover]
def window(drop):
    """Allowed set pressures (bar) of the second source.

    low  = P_min + dP + d_valve + d_droop   (the last bed is served)
    high = P_set1 - d_droop - d_gap         (closed while the plant works)
    """
    return (pipe.P_MIN / BAR + drop + NON_RETURN + DROOP,
            SET_1 - DROOP - GAP)


def outlet(set_pressure, drop):
    """Lowest pressure at the farthest outlet: P_set - d_r - d_v - dP."""
    return set_pressure - DROOP - NON_RETURN - drop


def tank(site="herat"):
    """Least absolute tank pressure (bar): P_atm + P_set1 + dP_reg."""
    atm = outdoor.conditions(site)["pressure_standard"] / 100
    return atm + SET_1 + REGULATOR
# [end: changeover]


def pipes():
    """[(length, size)] of mains and branches, without the 15 mm drops."""
    sizes = branch_sizes()
    return ([(m[1], m[2]) for m in MAIN]
            + [(length, sizes[b]) for b, (_, length) in BRANCH.items()])


# [start: manifold]
def cylinder(t=STORE):
    """Usable gas of one cylinder, Nm3: V_c (rho_full - rho_empty) v_n.

    Filled to FULL at 20 C, left at EMPTY and t (Celsius); real gas.
    """
    full = gas.density(FULL * BAR, 293.15)
    empty = gas.density(EMPTY * BAR, 273.15 + t)
    return constant("cylinder_water_volume") / 1000 * (full - empty) * gas.VN


def manifold():
    """Cylinders of the backup and the hours they last, t = V / Q.

    n = ceil(V_backup / V_u); banks on line = ceil(Q_out t_c / (10 V_u)),
    made even because an automatic manifold has two banks.
    """
    unit, f = cylinder(), process.reserve()
    day, out = f["average"], f["emergency"]
    count = math.ceil(process.BACKUP_VOLUME / unit)
    bank = BANK * unit
    banks = 2 * math.ceil(out * CONNECTED_HOURS / bank / 2)
    line, total = banks * bank, count * unit
    spare = process.CAPACITY - day
    return {"unit": unit, "count": count, "bank": bank, "banks": banks,
            "line": line, "total": total, "bank_day": bank / day,
            "bank_out": bank / out, "line_day": line / day,
            "line_out": line / out, "total_day": total / day,
            "total_out": total / out,
            "total_one": total / (out - process.CAPACITY),
            "refill": total / min(spare, constant("ch26_booster_flow"))}
# [end: manifold]


def rows():
    """(key, value, unit, digits, formula or meaning)."""
    out, sizes, m = [], branch_sizes(), manifold()
    q1 = {c: flows(c)[0] for c in ("first", "design", "outbreak")}
    normal, worst = loss("first", False)[0], loss("first")[0]
    grown, spread = loss("design")[0], loss("outbreak")[0]
    low, high = window(grown)
    supply = SUPPLY_EXTRA * q1["design"]
    vol = pipe.volume(pipes())
    have = tank_available()
    fall = have - (tank() - SET_1)
    for case, text in (("first", "first year"), ("design", "after 10 years"),
                       ("outbreak", "outbreak, 30 severe patients more")):
        out.append((f"pipeline_flow_{case}", q1[case], "L/min", 0,
                    f"flow of the main M1, {text}; 20 C, 101.325 kPa"))
    out += [
        ("pipeline_flow_design_nm3h", demand.nm3h(q1["design"]), "Nm3/h", 1,
         "the design flow of M1 in the reference state"),
        ("pipeline_supply_flow", supply, "L/min", 0,
         "1.25 x flow after 10 years: line from the sources to M1"),
        ("pipeline_supply_bore_needed", 1000 * tube(supply)[0], "mm", 1,
         "D from Darcy at the allowed loss per metre; M1 is 39.6 mm"),
        ("pipeline_loss_gradient", gradient(), "Pa/m", 1,
         "g = 0.05 x 4 bar / 295 m, loss allowed per metre of path"),
        ("pipeline_loss_normal", normal, "bar", 3,
         "worst outlet, first year, ring closed; P1^2 - P2^2 = "
         "1.3 f L G^2 R T/(D M)"),
        ("pipeline_loss_first", worst, "bar", 3,
         "the same with the worst section of the ring shut"),
        ("pipeline_loss_design", grown, "bar", 3,
         "the same after 10 years, worst section shut"),
        ("pipeline_loss_outbreak", spread, "bar", 3,
         "the same in the outbreak, worst section shut"),
        ("pipeline_outlet_pressure_plant", outlet(SET_1, grown), "bar", 2,
         "P_set1 - d_r - d_v - dP, gauge, farthest outlet, after 10 years"),
        ("pipeline_outlet_pressure_backup", outlet(SET_2, grown), "bar", 2,
         "P_set2 - d_r - d_v - dP, gauge, the same on the manifold"),
        ("pipeline_outlet_pressure_outbreak", outlet(SET_2, spread), "bar",
         2, "the same on the manifold in the outbreak, gauge"),
        ("changeover_set_min", low, "bar", 3,
         "P_min + dP + d_v + d_r, gauge, flows after 10 years"),
        ("changeover_set_max", high, "bar", 3, "P_set1 - d_r - d_g, gauge"),
        ("changeover_time", pipe.fall_time(vol, SET_1 * BAR, SET_2 * BAR,
                                           q1["design"]), "s", 1,
         "V (P_set1 - P_set2)/(P_b Q), gas of the pipes only"),
        ("pipeline_hold_time", pipe.fall_time(vol, SET_1 * BAR, pipe.P_MIN,
                                              q1["design"]), "s", 1,
         "V (P_set1 - P_min)/(P_b Q), no source at all, design flow"),
        ("pipeline_volume", 1000 * vol, "L", 0,
         "sum pi D^2 L/4, mains and branches, without the 15 mm drops"),
        ("pipeline_tank_pressure_needed", tank(), "bar", 2,
         "P_atm + P_set1 + dP_reg, absolute, Herat; full set pressure"),
        ("pipeline_tank_pressure_margin", have - tank(), "bar", 2,
         "product_pressure_min_herat - needed, before the delivery "
         "booster; negative = the booster is needed"),
        ("pipeline_set_fallback", fall, "bar", 2,
         "product_pressure_min_herat - P_atm - dP_reg, gauge: set pressure "
         "that this pressure can hold if the booster stands still"),
        ("pipeline_outlet_pressure_fallback", outlet(fall, grown), "bar", 2,
         "farthest outlet with that set pressure, gauge; WHO minimum 3.0"),
        ("manifold_cylinder_gas", m["unit"], "Nm3", 3,
         "V_c (rho_150 - rho_14) v_n, real gas, 20 C; one 50 L cylinder"),
        ("manifold_cylinder_gas_cold", cylinder(-15), "Nm3", 3,
         "the same cylinder emptied at -15 C"),
        ("manifold_cylinder_count", m["count"], "", 0,
         "ceil(backup volume / gas of one cylinder)"),
        ("manifold_gas_total", m["total"], "Nm3", 1, "count x gas of one"),
        ("manifold_bank_count", m["banks"], "", 0,
         "even number >= Q_outbreak t_c / (10 V_u); two banks each manifold"),
        ("manifold_cylinders_connected", BANK * m["banks"], "", 0,
         "banks x 10"),
        ("manifold_cylinders_stored", m["count"] - BANK * m["banks"], "", 0,
         "count - connected; full, in the store"),
        ("manifold_bank_gas", m["bank"], "Nm3", 1, "10 x gas of one"),
        ("manifold_bank_time_day", m["bank_day"], "h", 2,
         "one bank / design-day mean, no train runs"),
        ("manifold_bank_time_outbreak", m["bank_out"], "h", 2,
         "one bank / outbreak mean, no train runs"),
        ("manifold_connected_time_day", m["line_day"], "h", 1,
         "connected gas / design-day mean, no train runs"),
        ("manifold_connected_time_outbreak", m["line_out"], "h", 1,
         "connected gas / outbreak mean, no train runs"),
        ("manifold_total_time_day", m["total_day"], "h", 1,
         "all cylinders / design-day mean, no train runs"),
        ("manifold_total_time_outbreak", m["total_out"], "h", 1,
         "all cylinders / outbreak mean, no train runs"),
        ("manifold_total_time_outbreak_one_train", m["total_one"], "h", 1,
         "all cylinders / (outbreak mean - one train)"),
        ("manifold_refill_time", m["refill"], "h", 0,
         "all cylinders / min(train capacity - design mean, booster flow)")]
    main, q = flows("design")
    for name, size in sizes.items():
        key = name.replace(" ", "_")
        out += [(f"pipeline_{key}_size", size, "mm", 0,
                 "outside diameter: first tube with D >= D needed, >= 22"),
                (f"pipeline_{key}_flow", q[name], "L/min", 0,
                 "design flow of the branch after 10 years")]
    return out


def tank_available():
    """Lower bound of the tank pressure in Herat, bar absolute, as published
    by process.py (small feed valve only)."""
    return process.records()["product_pressure_min_herat"]["value"]


CHOICES = [
    ("pipeline_set_pressure", SET_1, "bar", "P_set1, plant regulator, gauge"),
    ("changeover_set_pressure", SET_2, "bar", "P_set2, manifold, gauge"),
    ("changeover_droop", DROOP, "bar", "d_r, regulator at design flow"),
    ("changeover_valve_loss", NON_RETURN, "bar", "d_v, non-return valve"),
    ("changeover_gap", GAP, "bar", "d_g, distance between two sources"),
    ("pipeline_regulator_drop", REGULATOR, "bar",
     "dP_reg, least drop over the plant regulator"),
    ("manifold_connected_time", CONNECTED_HOURS, "h",
     "t_c, least time of the connected cylinders in the outbreak"),
    ("manifold_store_temperature", STORE, "C", "heated cylinder room"),
    ("pipeline_drop_length", PLACES * pipe.DROP, "m",
     f"{PLACES} patient places x 5 m of 15 mm tube, one outlet each"),
    ("pipeline_drop_count", PLACES, "",
     "beds + operating rooms + recovery places"),
] + [(f"pipeline_{n.lower()}_length", length, "m", f"length of main {n}")
     for n, length, _ in MAIN] \
  + [(f"pipeline_{n.lower()}_size", size, "mm",
      f"outside diameter of main {n}") for n, _, size in MAIN] \
  + [(f"pipeline_{b.replace(' ', '_')}_length", length, "m",
      f"length of the branch from node {node}")
     for b, (node, length) in BRANCH.items()]

DOCUMENT = [
    ("pipeline_outlet_pressure_min", pipe.P_MIN / BAR, "bar",
     "P_min, least pressure at the bed, gauge", "par. 4.55"),
    ("pipeline_loss_allowed", pipe.LOSS / BAR, "bar",
     "0.05 x 4 bar, source to outlet", "par. 4.7"),
    ("manifold_bank_size", BANK, "",
     "largest bank of an automatic manifold", "par. 5.30")]


def chapter(key):
    """Owner chapter of a key of this module."""
    return 26 if key.startswith("manifold") else 30


def records():
    """Records for bookdata.publish; the note begins with the formula."""
    out = {}

    def add(key, value, unit, note, tag, source):
        out[key] = {"value": value, "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": TODAY}

    for key, value, unit, note in CHOICES:
        add(key, value, unit, note, "assumed",
            "chosen for teaching (companion/design/hospital.py)")
    for key, value, unit, note, par in DOCUMENT:
        add(key, value, unit, note, "document",
            f"HTM 02-01 Part A 2026, {par}, as read for chapters 26 and 30 "
            "(nhs2026htm0201a)")
    for key, value, unit, digits, note in rows():
        add(key, round(float(value), digits) if digits else round(value),
            unit, note, "computed", "companion/design/hospital.py; "
            "illustrative, with assumed inputs")
    return out


def report():
    lines = ["Branch            node    m   mm   first  design  outbreak"
             "  (L/min)"]
    cases = [flows(c)[1] for c in ("first", "design", "outbreak")]
    for name, size in branch_sizes().items():
        node, length = BRANCH[name]
        lines.append(f"{name:17}{node:5}{length:5}{size:5}"
                     + "".join(f"{c[name]:8.0f}" for c in cases))
    lines += ["", "Farthest outlet, loss from the plant regulator (bar)",
              "case        ring whole   worst section shut   branch"]
    for case in ("first", "design", "outbreak"):
        cut, name = loss(case)
        lines.append(f"{case:10}{loss(case, False)[0]:12.3f}{cut:21.3f}"
                     f"   {name}")
    lines.append("")
    lines += [f"{key:40}{value:12.{digits}f} {unit}"
              for key, value, unit, digits, _ in rows()]
    return lines


if __name__ == "__main__":
    write_output(__file__, "hospital", report())
