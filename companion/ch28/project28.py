"""Chapter 28, lesson j: the logic of the chapter carried over to the project plant.

    python companion/ch28/project28.py

Every project value is read by name from companion/design; only the valve times (close, open,
scan) and the isolation time are the sample values of lessons a and c.
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import read, write_output  # noqa: E402
from ch25 import valves  # noqa: E402
from ch28 import loop, sequence as sq  # noqa: E402

CLOSE, OPEN, SCAN = 0.8, 0.1, 0.05        # s: sample valve times of lesson a (delay + travel; delay; scan)
VALVES = sq.VALVES + ("feed2_A", "feed2_B")                 # the project: two parallel feed valves per bed


def d(key):
    return read("design", key)


def project_steps():
    """The same six steps as the sample sequence, with the ten valves and the times of the project cycle.
    In a feed step the product valve and the second feed valve are ALLOWED; the pressure opens them."""
    seconds = [d("cycle_pressurise_time"), d("cycle_adsorb_time"), d("cycle_equalise_time")] * 2
    bed = [None if "equal" in v else "A" if "feed_A" in v else "B" for _, v in sq.STEPS]
    return [(t, v if b is None else v | {f"feed2_{b}"}) for t, (_, v), b in zip(seconds, sq.STEPS, bed)]


def waste_delay():
    """Seconds until the actuator of the waste valve (90 x 26 mm) has 5.0 bar gauge: relation of chapter 25,
    pilot valve Kv 0.1, control air 7 bar absolute. The travel of the valve is NOT in it."""
    return valves.pilot_delay(math.pi / 4 * 0.090 ** 2 * 0.026, valves.P_L + 5.0, 0.1, 7.0)[1]


def capacity_with_gaps(flow, cycle, gaps, wait):
    """The gas made in one cycle is the same, but the cycle is gaps x wait seconds longer."""
    return flow * cycle / (cycle + gaps * wait)


def longest_gap(flow, needed, cycle, gaps):
    return cycle / gaps * (flow / needed - 1)


def full_stage_allowed(pressure, signal_ok=True):
    """Interlock of the second stage of the feed valve: the pressure of the bed decides, not the clock.
    An invalid signal keeps the stage closed."""
    return bool(signal_ok) and pressure >= d("feed_valve_full_at")


def time_available(volume, start, lowest, flow, T):
    """Hours; the equation of lesson g."""
    return volume * (start - lowest) / (loop.P0 * flow) * loop.T0 / T


def alarm_pressure(volume, lowest, flow, hours, T):
    return lowest + loop.P0 * T / (loop.T0 * volume) * flow * hours


def main():
    steps = project_steps()
    cycle, gaps = sum(t for t, _ in steps), sq.gaps_needed(steps)
    wait = sq.dead_time(CLOSE, OPEN, SCAN)
    n_all, n_bad = sq.combinations(VALVES)
    cap = capacity_with_gaps(d("train_capacity"), cycle, gaps, wait)
    peak, T = d("demand_design_peak"), d("site_herat_temperature_hot") + 273.15
    longest = longest_gap(d("train_capacity"), peak, cycle, gaps)
    close_max = longest - SCAN      # the opening delay of the project's equalising valve is not measured: 0
    offered = sq.dead_time(waste_delay() + 1.0, 0.0, SCAN)          # self-test question 3
    V, start, low = d("oxygen_tank_volume"), d("oxygen_tank_start"), d("oxygen_tank_pressure_needed")
    hours = time_available(V, start, low, peak, T)
    alarm = alarm_pressure(V, low, peak, d("plant_restart_time") / 60, T)
    N = loop.normal_volume(V, start, T)
    tau = N / d("train_capacity") * 3600
    x = loop.EX
    iso = loop.line_delay(x["bore"], x["line"], x["sample"]) + x["confirm"] + x["valve"] + loop.time_to(
        x["limit"], x["y0"], x["y1"], x["tau"])
    after = loop.first_order(iso, x["y0"], x["y1"], tau)
    free = loop.time_to(x["limit"], x["y0"], x["y1"], tau)
    single = time_available(d("oxygen_tank_volume_each"), start, low, peak, T)
    assert len(VALVES) == d("valve_count_train")
    write_output(__file__, "j_project", [
        f"valves of one train {len(VALVES)}: combinations {n_all}, forbidden by the two rules {n_bad}",
        f"project cycle {steps[0][0]:g} + {steps[1][0]:g} + {steps[2][0]:g} s per half, {cycle:g} s; gaps {gaps}",
        f"gaps of {wait:.2f} s: {gaps * wait:.1f} s = {100 * gaps * wait / cycle:.1f} % of the cycle",
        f"capacity of one train {d('train_capacity'):g} -> {cap:.2f} Nm3/h; design peak {peak:.2f}",
        f"  margin over the peak {d('train_capacity') - peak:.2f} -> {cap - peak:.2f} Nm3/h",
        f"  longest gap that keeps the peak: {longest:.2f} s",
        f"  closing time (delay + travel) that this gap allows, opening delay 0: {close_max:.2f} s",
        f"  delay of the waste valve {waste_delay():.2f} s; left for its travel {close_max - waste_delay():.2f} s,",
        f"  with the sample closing time of {CLOSE:g} s: {CLOSE - waste_delay():.2f} s",
        f"  offered valve, travel 1 s: gap {offered:.2f} s, {capacity_with_gaps(d('train_capacity'), cycle, gaps, offered):.2f} Nm3/h",
        f"gas passes a product valve {d('line_product_open_time'):.1f} of {d('cycle_half_time'):g} s",
        f"feed valve full above {d('feed_valve_full_at'):g} bar; ratio to the lift limit {d('bed_lift_ratio'):.2f},",
        f"  if fully open at once {d('bed_lift_ratio_one_stage'):.2f}",
        f"tank {V:g} m3 from {start:g} to {low:.2f} bar at {T - 273.15:g} C: {60 * hours:.1f} min at the peak",
        f"  one of the {d('oxygen_tank_count'):g} vessels alone: {60 * single:.1f} min",
        f"  with cooling gas {d('oxygen_tank_time_cooling'):.1f} min; restart {d('plant_restart_time'):g} min",
        f"  pressure that still covers the restart, gas kept warm: {alarm:.2f} bar",
        f"  pressure after the short event: {d('oxygen_tank_event_pressure'):.2f} bar",
        f"gas of the tank at {start:g} bar {N:.1f} Nm3; time constant {tau / 60:.0f} min at one train",
        f"  fall of purity in {iso:.1f} s from 93 to 80 %: {x['y0'] - after:.3f}",
        f"  90 % without isolation after {free / 60:.0f} min",
        f"generator {d('generator_size'):g} kVA carries one train; two trains need {d('generator_size_two_trains'):g} kVA"])


if __name__ == "__main__":
    main()
