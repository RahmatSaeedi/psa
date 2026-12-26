"""Design studio at the end of Part 4: a hospital of 80 beds at 2600 m (invented).

    python companion/ch30/studio30.py

Every input stands in DATA and is printed in chapters/30/_30-y-studio.qmd. Nothing is read
from companion/design: this hospital is not the running project. The functions repeat the
relations of chapters 20 to 30; the pipe loss is taken from ch30_pipeline.py.
"""
from __future__ import annotations

import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402
from ch30 import ch30_pipeline as pipe  # noqa: E402

R, P0, T0 = 8.314, 101.325, 273.15        # J/(mol K), kPa, K
VN = 0.022414                             # Nm3/mol
# ward: beds, probability a that a bed takes oxygen in winter, flow of one bed (L/min)
WARDS = {"intensive": (4, 0.85, 15), "emergency": (6, 0.33, 10),
         "medicine": (40, 0.22, 5), "mother": (30, 0.10, 2)}
H, OR_PEAK, OR_MEAN = 1.04, 32.0, 8.0     # hour factor; theatre and recovery, L/min
GROWTH, LEAK, KAPPA = 1.025**10, 0.05, 1.645
EVENT, EVENT_H = 110.0, 0.25              # L/min for 15 minutes
SURGE = 9 * 10 + 3 * 30                   # L/min, twelve more patients
HEIGHT, T_HOT, PW = 2600.0, 304.15, 0.90  # m, K, kPa
PSI, PSI_LOW, YP, YF = 0.42, 0.38, 0.93, 0.2095
DPF, LOST, TOL = 1.5, 0.03, 0.05          # intake filter kPa, air lost, tolerance of the sheet
P_OUT, ETA = 650.0, 0.65                  # discharge gauge kPa; ideal work / shaft work
P_SET, D_REG, P_BEDS = 420.0, 30.0, 470.0  # kPa: gauge, difference, product of the beds (absolute)
P_ON, P_OFF, RESTART, STARTS = 650.0, 750.0, 0.2, 4.0  # kPa abs, kPa abs, h, 1/h
DROOP, NRV, GAP, P_BED = 0.10, 0.05, 0.10, 3.70        # bar
INLET = P_SET - 100 * (DROOP + GAP + DROOP + NRV)      # kPa gauge: pipe fed by the second source
RECORD = 790                              # cylinders used in January of last winter
PATHS = [("main", 70), ("riser", 50), ("icu", 25)]     # m


# [start: demand]
def demand():
    """Mean of the busiest hour, basis, mean of the day, outbreak, short event (L/min)."""
    mean = sum(n * a * v for n, a, v in WARDS.values())
    var = sum(n * a * (1 - a) * v * v for n, a, v in WARDS.values())
    hour = GROWTH * (mean * H + OR_PEAK) / (1 - LEAK)
    s = math.sqrt(GROWTH * var) / (1 - LEAK)
    basis = hour + KAPPA * s
    day = GROWTH * (mean + OR_MEAN) / (1 - LEAK)
    surge = (GROWTH * mean + SURGE) / (1 - LEAK)
    return {"ward_mean": mean, "var": var, "hour": hour, "s": s, "basis": basis, "day": day,
            "surge": surge, "surge_peak": surge + basis - day, "event": basis + EVENT / (1 - LEAK)}
# [end: demand]


def nm3h(lpm):
    return lpm * 0.06 * T0 / 293.15


def lpm(v):
    return v / (0.06 * T0 / 293.15)


def exact_level(share=0.05):
    """Level of the winter ward flow passed in `share` of the time: the four binomial
    distributions are added exactly, without the normal curve. Also the normal level."""
    dist = {0: 1.0}
    for n, a, v in WARDS.values():
        new = {}
        for j in range(n + 1):
            p = math.comb(n, j) * a**j * (1 - a)**(n - j)
            for q, w in dist.items():
                new[q + j * v] = new.get(q + j * v, 0.0) + p * w
        dist = new
    over = 0.0
    for q in sorted(dist, reverse=True):
        over += dist[q]
        if over > share:
            break
    d = demand()
    return q, d["ward_mean"] + KAPPA * math.sqrt(d["var"])


def capacity(basis, surge, n):
    return max(basis / (n - 1), surge / n)


def pressure(h):
    """Standard atmosphere, kPa."""
    return P0 * (1 - 0.0065 * h / 288.15)**5.256


# [start: compressor]
def intake(air, p1, t1, pw):
    """Volume of outside air (m3/h) that holds `air` Nm3/h of dry air."""
    return air * P0 / (p1 - pw) * t1 / T0


def plate(volume, p1):
    return volume * p1 / (p1 - DPF) / ((1 - LOST) * (1 - TOL))


def shaft(volume, p1, t1):
    """Shaft power (kW) of a one-stage compressor that takes in `volume` m3/h."""
    flow = (p1 - DPF) * volume / 3.6 / (R * t1)          # mol/s
    ratio = (p1 + P_OUT) / (p1 - DPF)
    return flow * 3.5 * R * t1 * (ratio**(2 / 7) - 1) / ETA / 1000
# [end: compressor]


def motor_factor(h):
    """Maker's table: 0.92 at 2000 m, 0.84 at 3000 m."""
    return 0.92 - 0.08 * (h - 2000) / 1000


# [start: tank]
def tank_volume(gas, p1, pmin, t):
    """m3 of tank for `gas` Nm3 between two absolute pressures (kPa)."""
    return gas / VN * R * t / ((p1 - pmin) * 1000)


def tank_minutes(v, p1, pmin, t, flow, warm=True):
    """Minutes for which a tank feeds `flow` Nm3/h: gas kept warm, or no heat at all."""
    n1 = p1 * 1000 * v / (R * t)
    part = 1 - pmin / p1 if warm else 1 - (pmin / p1)**(1 / 1.4)
    return n1 * part / (flow / 3600 / VN) / 60
# [end: tank]


# [start: generator]
def generator(motor_kw, shaft_kw, eff, pf, rest_kw, rest_pf, start, h, t, xd=0.20, dip=0.25):
    """The three limits (kVA): alternator, engine, start (star-delta)."""
    motor = shaft_kw / eff
    real = motor + rest_kw
    reactive = sum(p * math.sqrt(1 - c * c) / c for p, c in ((motor, pf), (rest_kw, rest_pf)))
    ka = 1 - 0.03 * (h - 1000) / 500
    ke = 1 - 0.015 * h / 100 - 0.005 * (t - 25) / 5
    s_start = start * motor_kw / eff / pf / 3
    return {"real": real, "apparent": math.hypot(real, reactive), "ka": ka, "ke": ke,
            "s_start": s_start, "alternator": math.hypot(real, reactive) / ka,
            "engine": real / (0.8 * ke), "start": xd * s_start * (1 - dip) / dip}
# [end: generator]


def pipe_flows():
    """Design flow (L/min) of the three sections in the tenth year."""
    def level(names):
        mean = sum(WARDS[w][0] * WARDS[w][1] * WARDS[w][2] for w in names)
        var = sum(WARDS[w][0] * WARDS[w][1] * (1 - WARDS[w][1]) * WARDS[w][2]**2 for w in names)
        return mean + 2.326 * math.sqrt(var)
    icu, theatre = 4 * 60, 50 + 2 * 6
    first = {"main": icu + theatre + level(["emergency", "medicine", "mother"]),
             "riser": icu + level(["medicine"]), "icu": icu}
    return {k: GROWTH * v for k, v in first.items()}, first


def path_loss(sizes, flows, p_atm, more=1.0):
    """Loss (bar) of each section, with P1^2 - P2^2, while the second source feeds the pipe:
    its lower pressure gives the larger loss. `more` raises the loss on purpose."""
    p, out = INLET * 1000 + p_atm * 1000, []
    for (name, length), size in zip(PATHS, sizes):
        end = math.sqrt(p * p - more * pipe.squares(length, pipe.BORE[size], flows[name]))
        out.append((p - end) / 1e5)
        p = end
    return out


def report():
    d, o = demand(), []
    o.append("1 demand (L/min, Nm3/h)")
    o += [f"  {k:10s} {v:8.2f} {nm3h(v):7.2f}" for k, v in d.items() if k != "var"]
    o.append(f"  var {d['var']:.1f}  growth {GROWTH:.4f}")
    q, normal = exact_level()
    o.append(f"  5 % level of the wards, exact {q:.0f}, normal {normal:.1f} L/min")
    first = nm3h((d["ward_mean"] + OR_MEAN) / (1 - LEAK))
    book = RECORD * 6.71 / (31 * 24)
    o.append(f"  first winter: calculated {first:.2f}, store book {book:.2f} Nm3/h, "
             f"ratio {book/first:.2f}")
    basis, surge, peak = nm3h(d["basis"]), nm3h(d["surge"]), nm3h(d["surge_peak"])
    o.append("2 trains")
    for n in (2, 3):
        o.append(f"  n={n}: least C {capacity(basis, surge, n):.2f}")
    for n, c in ((2, 15), (3, 7.5)):
        o.append(f"  {n} x {c}: all {n*c:.1f}, one lost {(n-1)*c:.1f}, outbreak mean {surge:.2f} "
                 f"peak {peak:.2f}, margin at the peak {n*c-peak:+.2f}")
    t_normal, t_out = 2 + 10 + 24, 2 + 10
    v1, v2 = nm3h(d["day"]) * t_normal, surge * t_out
    o.append(f"  backup {v1:.0f} and {v2:.0f} Nm3, cylinders {max(v1, v2)/6.71:.1f}")
    high = nm3h(d["day"] + KAPPA * d["s"])
    o.append(f"  day passed by 5 % of days {high:.2f} Nm3/h: {high*t_normal:.0f} Nm3, cylinders "
             f"{high*t_normal/6.71:.1f}; 53 last {53*6.71/high:.1f} h, 65 last {65*6.71/high:.1f} h")
    o.append("3 compressor")
    p1 = pressure(HEIGHT)
    air = YP * 15 / (PSI * YF)
    vol = intake(air, p1, T_HOT, PW)
    need = plate(vol, p1)
    o.append(f"  outside pressure {p1:.2f} kPa; air {air:.1f} Nm3/h; intake {vol:.1f}; plate {need:.1f}")
    o.append(f"  plate at sea level, 20 C, dry: {plate(intake(air, P0, 293.15, 0), P0):.1f}")
    w = shaft(290, p1, T_HOT)
    kh = motor_factor(HEIGHT)
    o.append(f"  shaft of the 290 machine {w:.2f} kW; motor factor {kh:.3f}: 30 -> {30*kh:.1f}, 37 -> {37*kh:.1f}")
    o.append(f"  air of the 290 machine at the lower tolerance: {air*290/need:.1f} Nm3/h; "
             f"lowest recovery for the basis {YP*basis/(air*290/need*YF):.3f}")
    o.append(f"  recovery {PSI_LOW}: product {15*290/need*PSI_LOW/PSI:.2f} Nm3/h")
    o.append(f"  240 machine: product {15*240/need:.2f} Nm3/h")
    o.append("4 tank")
    pmin = p1 + P_SET + D_REG
    o.append(f"  least useful pressure {pmin:.1f} kPa; beds give {P_BEDS:.0f}")
    event = (nm3h(d["event"]) - 15) * EVENT_H
    restart = basis * RESTART
    nc = 15 / 3600 / VN
    v_starts = R * T_HOT * nc / (4 * STARTS / 3600 * (P_OFF - P_ON) * 1000)
    o.append(f"  event {event:.2f} Nm3 -> {tank_volume(event, P_ON, pmin, T_HOT):.2f} m3; restart "
             f"{restart:.2f} -> {tank_volume(restart, P_ON, pmin, T_HOT):.2f} m3; starts {v_starts:.2f} m3")
    sea = P0 + P_SET + D_REG
    o.append(f"  at sea level: least {sea:.1f} kPa, restart {tank_volume(restart, P_ON, sea, T_HOT):.2f} m3, "
             f"4 m3 without heat {tank_minutes(4, P_ON, sea, T_HOT, basis, False):.1f} min")
    for v in (2, 3, 4):
        o.append(f"  {v} m3: warm {tank_minutes(v, P_ON, pmin, T_HOT, basis):.1f} min, "
                 f"no heat {tank_minutes(v, P_ON, pmin, T_HOT, basis, False):.1f} min")
    o.append("5 generator")
    g = generator(37, w, 0.93, 0.85, 5, 0.80, 7.5, HEIGHT, T_HOT - T0)
    o += [f"  {k:10s} {v:8.3f}" for k, v in g.items()]
    for s in (60, 80, 100):
        o.append(f"  {s} kVA: engine {0.8*g['ke']*s:.1f} kW, load {g['real']/(0.8*g['ke']*s):.2f}, "
                 f"dip {0.2/(0.2+s/g['s_start']):.3f}, direct {0.2/(0.2+s/3/g['s_start']):.3f}")
    o.append("6 pipeline")
    flows, first = pipe_flows()
    limit = P_SET / 100 - P_BED - 2 * DROOP - NRV - GAP
    length = 1.3 * sum(x for _, x in PATHS)
    grad = limit * 1e5 / length
    pa = p1 * 1000 + INLET * 1000
    o.append(f"  allowed {limit:.3f} bar, {length:.1f} m, {grad:.1f} Pa/m, inlet {pa/1e5:.3f} bar abs (second source)")
    for k, _ in PATHS:
        o.append(f"  {k:6s} first {first[k]:.1f} tenth {flows[k]:.1f} L/min, bore "
                 f"{1000*pipe.bore_needed(pa, grad*1.3, flows[k]):.1f} mm")
    for sizes in ((22, 22, 22), (28, 22, 22), (28, 28, 22), (28, 28, 28)):
        loss = path_loss(sizes, flows, p1)
        high = path_loss(sizes, flows, p1, 1.15)
        o.append(f"  {sizes}: " + " ".join(f"{x:.4f}" for x in loss)
                 + f" sum {sum(loss):.4f}, 15 % more {sum(high):.4f}, bed "
                   f"{INLET/100-sum(loss):.2f}")
    surge_flow = {"main": flows["main"] + 9 * 10 / 0.95 - GROWTH * 62 + 50,
                  "riser": flows["riser"] + 9 * 10 / 0.95, "icu": flows["icu"]}
    o.append(f"  outbreak main {surge_flow['main']:.0f}, riser {surge_flow['riser']:.0f} L/min")
    for sizes in ((22, 22, 22), (28, 22, 22), (28, 28, 22)):
        o.append(f"    {sizes}: loss " + ", with 15 % more ".join(
            f"{sum(path_loss(sizes, surge_flow, p1, m)):.3f}" for m in (1.0, 1.15)) + " bar")
    for each in (30, 60):                 # three new beds instead of the four that are there
        extra = {k: v + 3 * each / 0.95 for k, v in surge_flow.items()}
        o.append(f"    three new beds with {each} L/min, 15 % more: " + ", ".join(
            f"{z} {sum(path_loss(z, extra, p1, 1.15)):.3f}" for z in ((28, 22, 22), (28, 28, 22))))
    o.append("7 values on the way, for the reader who works by hand")
    motor = w / 0.93
    o.append(f"  240 machine: shaft {shaft(240, p1, T_HOT):.1f} kW; motor input {motor:.1f} kW, "
             f"reactive {motor*math.sqrt(1-0.85**2)/0.85 + 5*0.75:.1f} kvar")
    o.append(f"  tank: least {pmin/100:.2f} bar abs, product {nc:.3f} mol/s, basis "
             f"{basis/3600/VN:.4f} mol/s, bracket {1-(pmin/P_ON)**(1/1.4):.3f}")
    mean = sum(WARDS[k][0] * WARDS[k][1] * WARDS[k][2] for k in ("emergency", "medicine", "mother"))
    bore = pipe.bore_needed(pa, grad * 1.3, flows["main"])
    f = pipe.friction(pipe.flux(flows["main"], bore)[1], pipe.ROUGH / bore)
    o.append(f"  wards on the main {mean:.1f} L/min; main {flows['main']/60000:.5f} m3/s, "
             f"f {f:.4f}, bore {bore:.4f} m")
    o.append(f"  backup if the pass is closed in an outbreak {surge*t_normal:.0f} Nm3; "
             f"40 cylinders last {40*6.71/nm3h(d['day']):.1f} h")
    return fold(o)


def fold(lines, width=76):
    out = []
    for s in lines:
        while len(s) > width:
            k = s.rfind(" ", 0, width)
            out.append(s[:k])
            s = "    " + s[k + 1:]
        out.append(s)
    return out


def curves():
    """Tank pressure (bar) against minutes for 3 and 4 m3, both limits."""
    basis = nm3h(demand()["basis"]) / 3600 / VN * 60     # mol/min
    path = os.path.join(HERE, "..", "..", "diagrams", "data", "ch30-studio.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        out = csv.writer(fh)
        out.writerow(["minute", "warm3", "cold3", "warm4", "cold4"])
        for i in range(0, 41):
            t, row = i / 2, []
            for v in (3, 4):
                left = 1 - basis * t / (P_ON * 1000 * v / (R * T_HOT))
                row += [P_ON / 100 * left, P_ON / 100 * left**1.4]
            out.writerow([t] + [f"{x:.4f}" for x in row])


if __name__ == "__main__":
    write_output(__file__, "y_studio", report())
    curves()
