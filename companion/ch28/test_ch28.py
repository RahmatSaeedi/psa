import math
import random

from bookdata import read
from ch28 import alarms as al, loop as lo, project28 as pj, protection as pr, sequence as sq


# --- sequence
def test_steps_and_changeovers_never_join_feed_and_vent():
    s = [v for _, v in sq.STEPS]
    for a, b in zip(s, s[1:] + s[:1]):
        assert not sq.forbidden(a) and not sq.forbidden(sq.changeover(a, b))
    # without the changeover the union of two steps IS forbidden: the rule is needed
    assert sq.forbidden(s[2] | s[3])


def test_logic_exhaustive_and_checker_can_fail():
    n, bad = sq.check()
    assert n == 4 * 2 ** 8 and not bad

    def wrong(state, i):                       # goes straight back to supply when power returns
        return "SUPPLY" if i["power"] and i["start"] and state == "STOP" else sq.next_state(state, i)
    found = {b[0][:2] for b in sq.check(wrong)[1]}
    assert {"R1", "R2"} <= found


def test_lock_survives_a_power_cut_and_the_checker_sees_it():
    good = {**dict.fromkeys(sq.INPUTS, True), "reset": False}
    s = sq.next_state("SUPPLY", {**good, "purity_ok": False})
    for power in (False, True, True, True):
        s = sq.next_state(s, {**good, "power": power})
        assert s == "LOCKED"
    assert sq.next_state(s, {**good, "reset": True}) == "STOP"

    def forgets(state, i):                     # the first version of the logic: a power cut opened the lock
        return "STOP" if not i["power"] else sq.next_state(state, i)
    assert {b[0][:2] for b in sq.check(forgets)[1]} == {"R3"}


def test_only_four_changeovers_need_the_gap():
    assert sq.gaps_needed() == 4 and len(sq.STEPS) == 6


def test_every_fault_closes_the_product_valve_and_stops_the_cycle():
    good = dict.fromkeys(sq.INPUTS, True)
    for k in sq.FAULTS.values():
        out = sq.outputs(sq.next_state("SUPPLY", {**good, k: False}))
        assert not out["product_isolation_open"] and not out["cycle_runs"]


def test_power_returns_through_preparation():
    good = {**dict.fromkeys(sq.INPUTS, True), "purity_held": False}
    s = sq.next_state("SUPPLY", {**good, "power": False})
    s = sq.next_state(s, good)
    assert s == "PREPARE" and sq.next_state(s, good) == "PREPARE"


# --- response and loop
def test_first_order_against_small_steps():
    y, dt = 93.0, 1e-3
    for _ in range(5000):
        y += (80 - y) / 10 * dt
    assert math.isclose(y, lo.first_order(5, 93, 80, 10), rel_tol=1e-4)
    t = lo.time_to(90, 93, 80, 10)
    assert math.isclose(lo.first_order(t, 93, 80, 10), 90)
    assert lo.time_to(90, 93, 91, 10) == math.inf


def test_normal_volume_by_hand():
    assert math.isclose(lo.normal_volume(2, 5, 293.15), 2 * 5 / 1.01325 * 273.15 / 293.15)


def test_line_delay_grows_with_line_pressure():
    a = lo.line_delay(4e-3, 10, 1.0)
    assert math.isclose(a, math.pi * 0.004 ** 2 * 10 / 4 * 1000 * 60)          # litres, times 60 s per litre
    assert math.isclose(lo.line_delay(4e-3, 10, 1.0, 5 / 1.01325), 37.2, abs_tol=0.05)


def test_pi_gain_limit_by_simulation():
    k, th, ti = 1e-3, 5.0, 40.0
    limit = lo.pi_gain_limit(k, th, ti)
    assert limit < math.pi / (2 * k * th)
    for f, grows in ((0.95, False), (1.05, True)):
        y = lo.simulate(f * limit, ti, k, th, 20, 400)
        assert (max(map(abs, y[-6000:])) > max(map(abs, y[14000:20000]))) == grows


def test_fall_during_dead_time_is_the_same_for_every_gain():
    for g in (100, 300):
        assert math.isclose(lo.simulate(g, 40, 7.25e-4, 5, 20, 5)[-1], -7.25e-4 * 20 * 5, rel_tol=1e-3)


def test_dead_time_limit_of_gain():
    k, th = 1e-3, 5.0
    limit = math.pi / (2 * k * th)
    size = lambda f: (lambda y: max(map(abs, y[-6000:])) / max(map(abs, y[4000:10000])))(     # noqa: E731
        [v + 20 / (f * limit) for v in lo.simulate(f * limit, 0, k, th, 20, 300)])
    assert size(0.95) < 0.9 and size(1.05) > 1.1


def test_offset_and_its_removal():
    k = 7e-4
    K, ti = lo.simc(k, 5)
    assert math.isclose(lo.simulate(K, 0, k, 5, 20, 400)[-1], -20 / K, rel_tol=1e-3)
    assert abs(lo.simulate(K, ti, k, 5, 20, 600)[-1]) < 1e-3
    assert math.isclose(k * K * ti, 4)                       # damping one


# --- protection
def test_short_forms_against_integral():
    for name, f in pr.SHORT.items():
        x = 0.002
        assert math.isclose(pr.pfd_average(name, x, 1), f(x), rel_tol=5e-3)
    assert math.isclose(pr.pfd_average("1oo1", 0.1, 1), pr.pfd1(0.1, 1), rel_tol=1e-6)
    x = 0.1                                                   # exact 2oo3: 1 - 3e^-2x + 2e^-3x averaged
    exact = 1 - 3 * (1 - math.exp(-2 * x)) / (2 * x) + 2 * (1 - math.exp(-3 * x)) / (3 * x)
    assert math.isclose(pr.pfd_average("2oo3", 0.1, 1), exact, rel_tol=1e-6)


def test_voting_by_random_devices():
    rng, n = random.Random(1), 200000
    hit = {"1oo2": 0, "2oo2": 0, "2oo3": 0}
    for _ in range(n):
        t = rng.random()
        dead = [rng.expovariate(0.5) < t for _ in range(3)]
        hit["1oo2"] += dead[0] and dead[1]
        hit["2oo2"] += dead[0] or dead[1]
        hit["2oo3"] += sum(dead) >= 2
    for k, h in hit.items():
        assert math.isclose(h / n, pr.pfd_average(k, 0.5, 1), rel_tol=0.03)


def test_ntnu_example_of_common_cause():
    # Lundteigen and Rausand, chapter 8 slides: 2oo3, 1e-6 per hour, 8760 h, beta 10 %: about 87 %
    lam, T, b = 1e-6, 8760, 0.1
    assert abs(b * lam * T / 2 / pr.pfd_common("2oo3", lam, T, b) - 0.87) < 0.01


def test_event_rate_simple_formula_and_simulation():
    lam = pr.ANALYSER + pr.LOGIC + pr.VALVE
    exact = pr.event_rate_exact(lam, 0.6, 1)
    assert math.isclose(pr.simulate(False, 1, 300000, 5), exact, rel_tol=0.08)
    d = pr.designs()
    assert exact < d["B separate function, yearly test"][1]
    a = d["A shared analyser, yearly test"][1]                # upper bound, as in the text
    assert 0.88 * a < pr.simulate(True, 1, 300000, 5) < a


def test_shared_cause_by_simulation():
    pfd = pr.designs()["C separate function, monthly test"][0]
    assert math.isclose(pr.simulate(False, 1 / 12, 600000, 7, beta=0.1), pr.with_shared_cause(pfd), rel_tol=0.08)


def test_common_cause_of_false_trips():
    assert math.isclose(pr.spurious("1oo2", 0.2, 1, 1.0), 0.2) and math.isclose(pr.spurious("1oo2", 0.2, 1, 0.1), 0.38)


# --- alarms
def test_band_rate():
    p = al.below(90.5, 90, 0.3)
    assert math.isclose(al.band_rate(p, 1 - p), al.false_rate(p, 1))            # no band: the same formula
    q = 1 - al.below(90.5, 90.6, 0.3)
    rng = random.Random(4)
    y = [rng.gauss(90.5, 0.3) for _ in range(400000)]
    assert math.isclose(al.count_alarms(y, 90, 0.6) / len(y), al.band_rate(p, q), rel_tol=0.05)


def test_filtered_noise_keeps_its_spread():
    y = al.filtered(random.Random(5), 300000, 90.5, 0.3, 10)
    m = sum(y) / len(y)
    assert abs(m - 90.5) < 0.01 and math.isclose(math.sqrt(sum((v - m) ** 2 for v in y) / len(y)), 0.3, rel_tol=0.03)


def test_signal():
    assert al.value(12, 0, 100) == 50 and al.value(3.5, 0, 100) is None and al.value(21.5, 0, 100) is None


def test_false_alarm_rate_against_simulation():
    rng = random.Random(3)
    p = al.below(90.5, 90, 0.3)
    y = [rng.gauss(90.5, 0.3) for _ in range(400000)]
    for n in (1, 2):
        got = al.count_alarms(y, 90, 0, n) / len(y)
        assert math.isclose(got, al.false_rate(p, n), rel_tol=0.08)


# --- the project plant
def test_project_cycle_and_its_gaps():
    steps = pj.project_steps()
    assert sum(t for t, _ in steps) == read("design", "cycle_time") and sq.gaps_needed(steps) == 4
    assert not any(sq.forbidden(v) for _, v in steps)
    used = set().union(*(v for _, v in steps))
    assert used == set(pj.VALVES) and len(used) == read("design", "valve_count_train")
    wait = pj.longest_gap(35, 33.54, 86, 4)
    assert math.isclose(pj.capacity_with_gaps(35, 86, 4, wait), 33.54)


def test_waste_valve_is_shut_before_the_equalising_valve_opens():
    delay, travel, scan = pj.waste_delay(), 0.5, 0.05
    assert 0.25 < delay < 0.31                                # chapter 25: 0.26 (choked) to 0.29 s
    wait = sq.dead_time(delay + travel, 0.1, scan)
    shut, gas = scan + delay + travel, wait + 0.1             # worst case, counted from the closing command
    assert sq.dead_time(delay + travel, 0.0, scan) >= shut - 1e-12         # opening delay unknown: the COMMAND waits
    assert gas >= shut - 1e-12 and sq.dead_time(delay, 0.1, scan) + 0.1 < shut    # the delay alone is not enough


def test_ten_valves_counted_by_hand():
    # equalising valve open: 64 - 1; closed: 64 - 5 x 5; times 2 product valves and the purge valve
    assert sq.combinations(pj.VALVES) == (2 ** 10, 8 * (63 + 39)) and sq.combinations(sq.VALVES) == (256, 176)
    assert sq.forbidden({"feed2_A", "vent_A"}) and sq.forbidden({"feed2_B", "equal"})


def test_project_tank_agrees_with_the_design():
    d = pj.d
    T = d("site_herat_temperature_hot") + 273.15
    args = d("oxygen_tank_volume"), d("oxygen_tank_start"), d("oxygen_tank_pressure_needed"), d("demand_design_peak"), T
    assert abs(60 * pj.time_available(*args) - d("oxygen_tank_time_peak")) < 0.1
    p = pj.alarm_pressure(args[0], args[2], args[3], pj.time_available(*args), T)       # the way back
    assert math.isclose(p, args[1])


def test_second_stage_waits_for_the_pressure():
    assert not pj.full_stage_allowed(3.9) and pj.full_stage_allowed(4.0) and not pj.full_stage_allowed(5, False)
