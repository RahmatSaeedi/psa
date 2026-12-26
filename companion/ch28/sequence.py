"""Chapter 28, lessons a, b and i: the valve sequence and the plant states as a state machine.

    python companion/ch28/sequence.py

The checker tries EVERY state with EVERY combination of inputs, so a rule that holds here
holds for the written logic, not only for the cases somebody thought of.
"""
from __future__ import annotations

import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402

VALVES = ("feed_A", "feed_B", "vent_A", "vent_B", "product_A", "product_B", "equal", "purge")
STEPS = [  # (seconds, open valves); a small example for teaching
    (10, {"feed_A", "product_A", "vent_B"}),
    (20, {"feed_A", "product_A", "vent_B", "purge"}),
    (5, {"equal"}),
    (10, {"feed_B", "product_B", "vent_A"}),
    (20, {"feed_B", "product_B", "vent_A", "purge"}),
    (5, {"equal"}),
]
INPUTS = ("power", "start", "reset", "air_ok", "signal_ok", "valves_ok", "purity_ok", "purity_held")


def forbidden(open_valves) -> bool:
    """Rule 1: no bed has its feed and its vent open together.
    Rule 2: while the beds equalise, no feed and no vent is open.
    feed2: the second, parallel feed valve of a bed; only the project plant has it."""
    o = open_valves
    bed = any(f"vent_{x}" in o and bool(o & {f"feed_{x}", f"feed2_{x}"}) for x in "AB")
    linked = "equal" in o and any(v.startswith(("feed", "vent")) for v in o)
    return bed or linked


def changeover(now, following):
    """Between two steps only the valves needed by both stay open (first close, then open)."""
    return now & following


def gaps_needed(steps=STEPS):
    """Changeovers in which one valve closes AND another opens: only these need the wait."""
    s = [v for _, v in steps]
    return sum(bool(a - b) and bool(b - a) for a, b in zip(s, s[1:] + s[:1]))


def dead_time(close_slowest, open_fastest, scan):
    """Shortest wait between the close command and the open command.
    close_slowest = delay + travel of the slowest valve, open_fastest = delay of the fastest one."""
    return max(0.0, close_slowest - open_fastest + scan)


# [start: next]
def next_state(state, i):
    """One scan of the plant logic. i: dict of the eight inputs."""
    healthy = i["signal_ok"] and i["valves_ok"] and i["air_ok"]
    if not i["power"]:
        return "LOCKED" if state == "LOCKED" else "STOP"   # lock stays
    if state == "STOP":
        return "PREPARE" if healthy and i["start"] else "STOP"
    if state == "PREPARE":                       # cycle runs, product goes to vent
        if not healthy:
            return "LOCKED"
        return "SUPPLY" if i["purity_ok"] and i["purity_held"] else "PREPARE"
    if state == "SUPPLY":                        # product goes to the receiver
        return "SUPPLY" if healthy and i["purity_ok"] else "LOCKED"
    return "STOP" if healthy and i["reset"] else "LOCKED"
# [end: next]


def outputs(state):
    return {"product_isolation_open": state == "SUPPLY", "cycle_runs": state in ("PREPARE", "SUPPLY")}


def check(rule=next_state):
    """Return (number of cases, list of broken rules)."""
    bad, n = [], 0
    for state in ("STOP", "PREPARE", "SUPPLY", "LOCKED"):
        for bits in itertools.product((False, True), repeat=len(INPUTS)):
            i, n = dict(zip(INPUTS, bits)), n + 1
            new = rule(state, i)
            if outputs(new)["product_isolation_open"]:
                if not all(i[k] for k in ("power", "signal_ok", "valves_ok", "air_ok", "purity_ok")):
                    bad.append(("R1 supply with a missing condition", state, bits))
                if state not in ("PREPARE", "SUPPLY"):
                    bad.append(("R2 supply without preparation", state, bits))
            if state == "LOCKED" and new != "LOCKED" and not i["reset"]:
                bad.append(("R3 left the lock without a reset", state, bits))
            if state == "STOP" and new != "STOP" and not i["start"]:
                bad.append(("R4 started without the start signal", state, bits))
    return n, bad


# Faults of the cause-and-effect matrix (lesson i): the input that each fault makes false.
FAULTS = {"purity below limit": "purity_ok", "analyser signal invalid": "signal_ok",
          "valve not in commanded position": "valves_ok", "low air pressure or wet air": "air_ok",
          "power failure": "power"}


def combinations(valves):
    """(all combinations, those that break one of the two rules)."""
    every = [frozenset(c) for r in range(len(valves) + 1) for c in itertools.combinations(valves, r)]
    return len(every), sum(map(forbidden, every))


def main():
    allowed = [frozenset(s) for _, s in STEPS]
    n_all, n_bad = combinations(VALVES)
    moves = [changeover(a, b) for (_, a), (_, b) in zip(STEPS, STEPS[1:] + STEPS[:1])]
    n, bad = check()
    good = dict.fromkeys(INPUTS, True)
    d = dead_time(0.8, 0.1, 0.05)
    gaps = gaps_needed()
    cycle = sum(t for t, _ in STEPS)
    after = {f: next_state("SUPPLY", {**good, k: False}) for f, k in FAULTS.items()}
    rows = [f"{f:34s} {s:10s} {'runs' if outputs(s)['cycle_runs'] else 'stops'}" for f, s in after.items()]
    write_output(__file__, "a_sequence", [
        f"valves {len(VALVES)}, combinations {n_all}, used by the sequence {len(set(allowed))}",
        f"combinations forbidden by the two rules: {n_bad}",
        f"forbidden among steps: {sum(map(forbidden, allowed))}, among changeovers: {sum(map(forbidden, moves))}",
        f"cycle {cycle} s",
        f"changeovers {len(STEPS)}, of which {gaps} close one valve and open another",
        f"dead time {d:.2f} s; {gaps} gaps = {gaps * d:.1f} s make the cycle {100 * gaps * d / cycle:.1f} % longer",
        f"plant logic: {n} cases tried, {len(bad)} rules broken",
        "fault injected in SUPPLY           next state cycle", *rows])


if __name__ == "__main__":
    main()
