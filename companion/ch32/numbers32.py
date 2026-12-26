"""Prints every number of chapter 32 and writes the plot data.

    python companion/ch32/numbers32.py
"""
from __future__ import annotations

import json
import math
import os
import sys
import textwrap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE)]
from bookdata import ROOT, constant, publish, read, write_output  # noqa: E402
from ch06 import gasflow as gas  # noqa: E402
from ch32 import internals as s  # noqa: E402
from design import process, vessel  # noqa: E402

PI, BAR = math.pi, 1e5


D, WALL = constant("fat_vessel_diameter"), constant("fat_vessel_wall")            # mm
AREA = PI / 4 * (D / 1000)**2
T, M = constant("example_flow_temperature"), gas.M
P_FEED, P_BLOW = constant("example_flow_pressure") * BAR, constant("internals_blowdown_pressure") * BAR
BEAD = constant("example_flow_bead_diameter")
MU = gas.viscosity(T)
DEPTH = (constant("internals_alumina") + constant("internals_zeolite")) / 1000
S_ALLOW = min(2 / 3 * constant("fat_steel_yield"), 5 / 12 * 360)
ETA = s.ligament(constant("internals_hole"), constant("internals_pitch"))
R_SUP = (D - constant("internals_ring_width")) / 2                         # middle of the ring
PHI_P = s.open_plate(constant("internals_hole"), constant("internals_pitch"))
PHI_S = s.open_screen(constant("screen18_opening"), constant("screen18_wire"))
BLUE = {}


def table(name, head, rows):
    path = os.path.join(ROOT, "diagrams", "data", f"ch32-{name}.csv")
    text = "".join(",".join(r) + "\n" for r in [head] + [[f"{x:.6g}" for x in r] for r in rows])
    if os.path.exists(path) and open(path, encoding="utf-8").read() == text:
        return                                  # unchanged: the figures stay up to date
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def save(name, lines):
    write_output(__file__, name, [w for x in lines for w in textwrap.wrap(
        x, 78, subsequent_indent="    ", break_on_hyphens=False)])


def flow(n, P):
    rho = gas.density(P, T)
    return n * gas.R * T / P / AREA, rho


def lift_simulated():
    """Largest u/u_mf of the pressurisation: runs of chapter 22 with the two-stage valve of the project."""
    with open(os.path.join(ROOT, "companion", "ch22", "expected", "variants22.json"), encoding="utf-8") as fh:
        cases = json.load(fh)
    rows = [cases[k] for k in ("design", "Herat", "Kabul")]
    return ("simulator, two-stage valve, sea level %.2f, Herat %.2f, Kabul %.2f" % tuple(
        r["loads"]["pressurise"]["ratio"] for r in rows)
        + "; upwards in the bed that gives gas while equalising %.2f, %.2f, %.2f" % tuple(
        r["loads"]["equalise"]["ratio"] for r in rows)
        + ("" if all(r["steady"] for r in rows) else " (not fully steady)"))


def a_load():
    fill = [(constant("internals_alumina"), constant("alumina_bulk_density")), (constant("internals_zeolite"), constant("lilsx_bed_density")),
            (constant("internals_balls"), constant("internals_ball_density"))]
    masses = [h / 1000 * r * AREA for h, r in fill]
    weight = sum(h / 1000 * r for h, r in fill) * s.G0
    u, rho = flow(constant("internals_feed"), P_FEED)
    au, bu = s.gradient(u, rho, MU, BEAD)
    feed = (au + bu) * DEPTH
    U, rb = flow(constant("internals_blowdown"), P_BLOW)
    a2, b2 = s.gradient(U, rb, MU, BEAD)
    blow = s.outflow_drop(U, rb, MU, BEAD, DEPTH)
    design = weight + constant("internals_dp_design") * 1000
    w_mean = weight / (DEPTH + constant("internals_balls") / 1000)
    H = DEPTH + constant("internals_balls") / 1000
    jan, lam = s.janssen(w_mean, H, D / 1000, constant("janssen_k"), constant("janssen_mu"))
    BLUE.update(weight=weight, u=u, rho=rho, feed=feed, blow=blow, design=design, U=U, rb=rb, s_feed=bu / (au + bu))
    save("a_load", [
        "area %.4f m2; masses alumina %.1f zeolite %.1f balls %.1f, total %.0f kg" % (AREA, *masses, sum(masses)),
        "weight per area: %s = %.2f kPa" % (" + ".join(f"{h/1000*r*s.G0/1000:.2f}" for h, r in fill), weight / 1000),
        f"mu {MU:.4e}; bed depth for the gas {DEPTH:.2f} m",
        f"feed: u {u:.4f} m/s rho {rho:.3f}; terms {au:.0f} + {bu:.0f} = {au+bu:.0f} Pa/m; drop {feed/1000:.2f} kPa",
        f"   a {au/u:.0f} b {bu/u/u:.0f}; net on the support during feed {(weight-feed)/1000:.2f} kPa",
        f"blowdown: U {U:.4f} rho {rb:.3f}; terms at outlet {a2:.0f}, {b2:.0f}; b {b2/U/U:.0f}",
        f"   halves and thirds {a2/2:.0f} + {b2/3:.0f} = {a2/2+b2/3:.0f} Pa/m; drop {blow/1000:.2f} kPa;"
        f" same flow all the way {(a2+b2)*DEPTH/1000:.2f} kPa",
        f"   load {(weight+blow)/1000:.2f} kPa = {(weight+blow)/weight:.2f} x weight",
        f"design load {design/1000:.2f} kPa = {design/weight:.2f} x weight; force {design*AREA/1000:.2f} kN ="
        f" weight of {design*AREA/s.G0:.0f} kg",
        f"range in a cycle {(weight-feed)/1000:.2f} to {(weight+blow)/1000:.2f}: {(feed+blow)/1000:.2f} kPa",
        f"Janssen: mean weight {w_mean:.0f} N/m3, length {lam:.3f} m, depth {H:.2f} m, stress {jan/1000:.2f} kPa,"
        f" part {jan/weight:.2f}; with 1-exp {1-math.exp(-H/lam):.3f}",
        f"lift velocity at 6 bar {gas.lift_velocity(P_FEED):.4f}; ratio {u/gas.lift_velocity(P_FEED):.2f};"
        f" jet of the nozzle, upper bound 0.115: {1.115*u/gas.lift_velocity(P_FEED):.2f}",
        "project vessel, u/u_mf at the opening of the feed valve: relation"
        f" {read('design', 'bed_lift_ratio'):.3f}; " + lift_simulated(),
        f"project cycle {read('design', 'cycle_time'):.0f} s, {read('design', 'cycles_per_year'):.0f} cycles a year",
    ])
    rows = []
    for k in range(0, 41):
        U_ = 0.8 * k / 40
        rows.append((U_, weight / 1000, (weight + (s.outflow_drop(U_, rb, MU, BEAD, DEPTH) if U_ else 0)) / 1000))
    table("load", ["u", "weight", "total"], rows)


def b_plate():
    p, w = BLUE["design"] / 1e6, BLUE["weight"] / 1e6
    t = constant("internals_plate")
    solid = s.plate_stress(w, R_SUP, t)
    real = s.plate_stress(p, R_SUP, t, ETA)
    treq = s.plate_thickness(p, R_SUP, S_ALLOW, ETA)
    gap, b, h = constant("internals_beam_gap"), constant("internals_beam_width"), constant("internals_beam_height")
    strip = s.strip_stress(p, gap, t, ETA)
    beam = s.beam_stress(p, gap, 2 * R_SUP, b, h)
    d_plate = D - 2 * constant("internals_plate_gap")
    holes = PHI_P * d_plate**2 / constant("internals_hole")**2
    kg = lambda th: 7850e-9 * PI / 4 * d_plate**2 * th * (1 - PHI_P)      # noqa: E731
    rho = constant("internals_steel_density") * 1e-9
    chords = [2 * math.sqrt((d_plate / 2 - b)**2 - x * x) for x in (-gap, 0, gap)]
    beams, rim = rho * sum(chords) * b * h, rho * PI * (d_plate - b) * b * h
    flex = s.plate_deflection(p, R_SUP, 16)
    span_max = math.sqrt(S_ALLOW * ETA * t**2 / (0.75 * p))
    BLUE.update(treq=treq, real=real, solid=solid)
    swing = (BLUE["feed"] + BLUE["blow"]) / BLUE["design"]
    r_rim = D / 2 - constant("internals_plate_gap") - b / 2
    old = s.beam_stress(p, gap, 2 * R_SUP, b - 2, h - 2)
    bend = s.strip_deflection(p, gap, t, ETA)
    save("b_plate", [
        f"radius of the support {R_SUP:.0f} mm; allowable {S_ALLOW:.0f} MPa; ligament {ETA:.4f}",
        f"coefficient 3(3+nu)/8 = {3*(3+s.NU)/8:.4f}; clamped 0.75",
        f"workshop: solid, weight only: {solid:.1f} MPa",
        f"gas force x{BLUE['design']/BLUE['weight']:.2f}, holes x{1/ETA:.2f}: {real:.0f} MPa, {real/solid:.1f} times,"
        f" {real/S_ALLOW:.1f} times allowable",
        f"solid with design load {s.plate_stress(p, R_SUP, t):.0f}; perforated, weight only"
        f" {s.plate_stress(w, R_SUP, t, ETA):.0f} MPa",
        f"needed thickness {treq:.2f} mm, with 1 mm corrosion {treq+1:.2f} -> 16 mm;"
        f" stress of 15 mm {s.plate_stress(p, R_SUP, 15, ETA):.0f} MPa",
        f"with beams: strip {strip:.1f} MPa (7 mm: {s.strip_stress(p, gap, 7, ETA):.0f}), largest gap {span_max:.0f} mm;"
        f" beam W {b*h*h/6:.0f} mm3,"
        f" M {p*gap*(2*R_SUP)**2/8/1e6:.3f} kN m, {beam:.1f} MPa",
        f"beam on its flat side (80 wide, 10 high): {s.beam_stress(p, gap, 2*R_SUP, h, b):.0f} MPa",
        f"deflection: solid 16 mm {flex:.2f} mm, over ligament {flex/ETA:.1f} mm; beam"
        f" {s.beam_deflection(p, gap, 2*R_SUP, b, h):.2f} mm",
        f"plate diameter {d_plate:.0f}; holes {holes:.0f}; mass 8 mm {kg(8):.1f}, 16 mm {kg(16):.1f}, beams {beams:.1f},"
        f" rim {rim:.1f}, frame {kg(8)+beams+rim:.1f} kg",
        f"rim at radius {r_rim:.0f}: beam {s.beam_stress(p, gap, 2*r_rim, b, h):.1f} MPa",
        f"after corrosion of 1 mm on every face: plate 7 mm {strip*(8/7)**2:.0f}, beam 8 x 78 {old:.0f} MPa",
        "7 mm plate, walls of the holes corroded too: " + ", ".join(
            f"{c} mm: {s.strip_stress(p, gap, 7, s.corroded_ligament(constant('internals_hole'), constant('internals_pitch'), c)):.0f} MPa"
            for c in (0.5, 1)),
        f"strip between beams {bend:.2f} mm, with the beam {bend+s.beam_deflection(p, gap, 2*R_SUP, b, h):.1f} mm",
        f"range of strip stress in a cycle {strip*swing:.0f} MPa",
        f"range of beam stress in a cycle {beam*(BLUE['feed']+BLUE['blow'])/BLUE['design']:.0f} MPa;"
        f" cycles a year at 120 s {8760*30}",
    ])
    table("plate", ["t", "solid", "gas", "holes"], [
        (x / 2, s.plate_stress(w, R_SUP, x / 2), s.plate_stress(p, R_SUP, x / 2), s.plate_stress(p, R_SUP, x / 2, ETA))
        for x in range(10, 61)])


def c_screen():
    w, d = constant("screen18_opening"), constant("screen18_wire")
    lines = [f"screen open {PHI_S:.3f}; plate open {PHI_P:.3f}; together {PHI_S*PHI_P:.3f}",
             f"ball limit for a 1.2 mm bead: three balls {2/math.sqrt(3)-1:.4f}, D below {1.2/s.throat_of_three(1):.3f} mm;"
             f" four in a square {s.throat_of_four(1):.4f}, D below {1.2/s.throat_of_four(1):.3f} mm"]
    for ball in (13, 6, 3):
        lines.append(f"balls {ball} mm: three {s.throat_of_three(ball):.2f}, four {s.throat_of_four(ball):.2f} mm")
    for name, u, rho in (("feed", BLUE["u"], BLUE["rho"]), ("blowdown", BLUE["U"], BLUE["rb"])):
        uh = u / PHI_P
        re = rho * uh * d / 1000 / MU
        K = s.screen_loss(PHI_S, re)
        kp = s.hole_loss(PHI_P, constant("internals_contraction"))
        lines += [f"{name}: velocity over a hole {uh:.3f}, Re {re:.1f}, K screen {K:.2f}, drop"
                  f" {K*rho*uh**2/2:.2f} Pa; plate K {kp:.2f}, drop {kp*rho*u*u/2:.2f} Pa"]
        BLUE["screen_" + name], BLUE["plate_" + name] = K * rho * uh**2 / 2, kp * rho * u * u / 2
    clean = BLUE["screen_blowdown"] + BLUE["plate_blowdown"]
    for f in (0.5, 0.9, 0.95, 0.98):
        lines.append(f"blocked {f:.2f}: {1/(1-f)**2:.0f} times, {clean/(1-f)**2/1000:.2f} kPa")
    for name, u, rho in (("feed", BLUE["u"], BLUE["rho"]), ("blowdown", BLUE["U"], BLUE["rb"])):
        for f in (0.9, 0.95):
            sc = s.blocked_screen(f, u, rho, MU, d / 1000, PHI_S, PHI_P)
            pl = BLUE["plate_" + name] / (1 - f)**2
            lines.append(f"{name}, blocked {f:.2f}, viscous part counted: screen {sc:.0f} + plate {pl:.0f} ="
                         f" {sc+pl:.0f} Pa")
    spare = BLUE["design"] - BLUE["weight"] - BLUE["blow"]
    lines += [f"clean in blowdown {clean:.1f} Pa; spare in the design load {spare/1000:.2f} kPa,"
              f" used up at blocked part {1-math.sqrt(clean/spare):.3f}",
              f"settling: void 0.41 to 0.39 in 1600 mm: {1600*(1-.59/.61):.0f} mm; 0.40: {1600*(1-.60/.61):.0f} mm",
              f"electronics cooling example plate: d 3, s 4: {s.open_plate(3,4):.3f}"]
    save("c_screen", lines)
    table("blocked", ["f", "dp"], [(x / 100, clean / (1 - x / 100)**2 / 1000) for x in range(0, 99)])


def d_jet():
    bore = constant("internals_nozzle_bore")
    an = PI / 4 * (bore / 1000)**2
    u, rho = BLUE["u"], BLUE["rho"]
    v = u * AREA / an
    q = rho * v * v / 2
    slope = 1 + BLUE["s_feed"]
    dist = D / 4 + constant("internals_ring_height") + constant("internals_ring_thickness") + constant("internals_beam_height")
    lines = [f"nozzle {an*1e4:.2f} cm2, area ratio {AREA/an:.0f}, velocity {v:.2f} m/s, dynamic pressure {q:.0f} Pa,"
             f" bed velocity head {rho*u*u/2:.4f} Pa",
             f"bed drop {BLUE['feed']:.0f} Pa, inertial part {BLUE['s_feed']:.3f}, slope {slope:.3f}",
             f"mouth to plate {dist:.0f} mm"]
    for ang in (5, 12, 22.5):
        vj, dj = s.jet(v, bore, dist, ang)
        qj = rho * vj * vj / 2
        ue = s.extra_velocity(qj, u, rho, MU, BEAD, DEPTH)
        lines.append(f"half angle {ang}: jet {dj:.0f} mm, {vj:.2f} m/s, {qj:.0f} Pa; excess velocity linear"
                     f" {qj/BLUE['feed']/slope:.3f}, exact {ue/u-1:.3f}; part of the area {(dj/D)**2:.3f}")
    ue = s.extra_velocity(q, u, rho, MU, BEAD, DEPTH)
    lines.append(f"no decay: linear {q/BLUE['feed']/slope:.3f}, exact {ue/u-1:.3f}")
    BLUE.update(v=v, q=q, slope=slope)
    # resistance needed in a plate in series with the bed: du/u = q/(slope*bed + 2 dPd)
    for eps in (0.03, 0.01):
        dp = (q / eps - slope * BLUE["feed"]) / 2
        phi = 1 / (constant("internals_contraction") * (1 + math.sqrt(dp / (rho * u * u / 2))))
        lines.append(f"plate that spreads by resistance, {100*eps:.0f} %: {dp/1000:.1f} kPa, open {100*phi:.2f} %;"
                     f" in blowdown {dp*(BLUE['U']/u)**2*BLUE['rb']/rho/1000:.0f} kPa")
    db, hb = constant("internals_deflector"), constant("internals_deflector_height")
    ac = PI * db * hb / 1e6
    vc = u * AREA / ac
    qc = rho * vc**2 / 2
    lines += [f"deflector: curtain {ac:.4f} m2, {ac/an:.2f} times the nozzle; {vc:.2f} m/s, {qc:.1f} Pa,"
              f" excess {qc/BLUE['feed']/slope:.4f}; force of the jet {rho*v*v*an:.1f} N",
              f"   needed ratio for 1 %: {math.sqrt(q/(0.01*slope*BLUE['feed'])):.2f}, height"
              f" {1000*an*math.sqrt(q/(0.01*slope*BLUE['feed']))/(PI*db/1000):.0f} mm;"
              f" U blowdown nozzle {BLUE['U']*AREA/an:.0f} m/s"]
    top, rt = PI / 4 * 0.0729**2, gas.density(1.2 * BAR, T)
    vt = 20 * gas.R * T / (1.2 * BAR) / top
    vd, dd = s.jet(vt, 72.9, 450, 12)
    lines += [f"top nozzle, bore 72.9, 20 mol/s at 1.2 bar: rho {rt:.3f}, {vt:.1f} m/s, {rt*vt*vt/2:.0f} Pa;"
              f" 450 mm further {dd:.0f} mm, {vd:.1f} m/s, {rt*vd*vd/2:.0f} Pa; bed velocity"
              f" {20*gas.R*T/(1.2*BAR)/AREA:.3f}"]
    z = constant("internals_ring_height") + constant("internals_ring_thickness") + constant("internals_beam_height")
    feed30 = 30 * constant("internals_feed")
    vol = PI * (D / 1000)**3 / 24 + AREA * z / 1000
    void = constant("lilsx_bed_void") * AREA * DEPTH
    swing = P_FEED - 1.01325e5
    lines += [f"space below the plate {PI*(D/1000)**3/24:.4f} + {AREA*z/1000:.4f} = {vol:.3f} m3,"
              f" {vol*swing/gas.R/T:.1f} mol a cycle; voids of the bed {void:.3f} m3, {void*swing/gas.R/T:.1f} mol;"
              f" ratio {vol/void:.2f}",
              f"   feed in 30 s {feed30:.0f} mol; part {vol*swing/gas.R/T/feed30:.3f}"]
    save("d_jet", lines)
    rows = []
    for k in range(1, 61):
        ratio = k / 5
        if ratio >= 1:
            qk = q / ratio**2
            rows.append((ratio, 100 * (s.extra_velocity(qk, u, rho, MU, BEAD, DEPTH) / u - 1)))
    table("deflector", ["ratio", "excess"], rows)


def f_views():
    r = D / 2 + 150
    lines = []
    for name, ang in (("H2", 180), ("N3", 90)):
        th = math.radians(ang)
        lines.append(f"{name} at {ang}: x {r*math.sin(th):.0f}, y {r*math.cos(th):.0f} mm")
    rho = constant("internals_steel_density") * 1e-9
    m = rho * PI * (D + WALL) * WALL * 2000
    lines += [f"shell mass {m:.1f} kg; 2.5 mm on paper at 1:20 is {2.5*20:.0f} mm; 0.5 mm error {0.5*20:.0f} mm",
              f"with the inside diameter {rho*PI*D*WALL*2000:.1f}; one mm of wall {m/8:.1f} kg",
              f"ring {rho*PI*(D-50)*50*12:.1f} kg"]
    save("e_views", lines)


def g_chain():
    # handhole bore above the plate
    parts = [("H2 height", 300, 3), ("half bore", -49.15, 0.5), ("ring height", -100, 2), ("ring", -12, 0.5),
             ("beam", -80, 2), ("plate", -8, 0.3)]
    gap = sum(x[1] for x in parts)
    ts = [x[2] for x in parts]
    e = constant("internals_ovality") * D / 2
    girth = 4 / PI
    dg = D - 2 * constant("internals_plate_gap")
    fit = [girth, e, 4.0]
    clear = D - dg
    mass_left = gap / 1000 * AREA * constant("alumina_bulk_density")
    side = clear + s.worst(fit)
    save("f_chain", [
        f"handhole above plate: {gap:.2f} mm; worst +-{s.worst(ts):.1f}, rss +-{s.rss(ts):.2f};"
        f" left behind {mass_left:.0f} kg",
        f"plate in shell: diameter from girth +-4: +-{girth:.2f}; oval +-{e:.1f}; plate +-4; clearance {clear:.0f}"
        f" worst +-{s.worst(fit):.1f} ({clear-s.worst(fit):.1f} to {side:.1f}), rss +-{s.rss(fit):.1f}",
        f"overlap on the ring, plate pushed aside: {constant('internals_ring_width')-side:.1f} mm",
        f"plate made 996: clearance 4, least {4-s.worst(fit):.1f}",
        f"chain of 6 equal steps +-3: worst {6*3}, rss {3*math.sqrt(6):.1f}; from a datum: 3, between two 6 or"
        f" {3*math.sqrt(2):.1f}",
    ])


def h_datum():
    slope = 1 + BLUE["s_feed"]
    tilt = 6.0
    save("g_datum", [
        f"plate tilted {tilt:.0f} mm over the diameter: angle {math.degrees(math.atan(tilt/D)):.2f} deg; bed depth"
        f" +-{tilt/2:.0f} of {DEPTH*1000:.0f}; velocity +-{100*tilt/2/DEPTH/1000/slope:.3f} %",
        f"flatness class F 3 mm, E 1.5 mm; smallest bead {constant('internals_bead_min')} mm",
        "tape: gap 3 mm, may lose 0.3 of its free thickness: at least"
        f" {s.tape_free(3, 0.3):.0f} mm free; pressed {0.7*s.tape_free(3, 0.3):.0f} to {s.tape_free(3, 0.3):.0f} mm;"
        f" H2 chain: g {50.85-8.5-2*0.355:.1f} +-{8.3+1.5:.1f}, least {50.85-8.5-0.71-9.8:.1f} mm",
        f"vessel leaning 1 in 500 over 3 m: {3000/500:.0f} mm",
    ])


def i_weld():
    p = BLUE["design"] / 1e6
    e = 15.0
    f, m, two, one = s.ring_weld(p, D, e, constant("internals_ring_thickness"), 5.0)
    f2, m2, two2, one2 = s.ring_weld(p, D, e, constant("internals_ring_thickness"), s.throat(5.0))
    rho = constant("internals_steel_density") * 1e-9
    L = 2 * PI * D
    far = 30.3 + constant("internals_beam_width") / 2
    f3, m3, two3, _ = s.ring_weld(p, D, far, constant("internals_ring_thickness"), 5.0)
    f4, m4, _, one4 = s.ring_weld(p, D, far, constant("internals_ring_thickness"), s.throat(5.0))
    r_rim = D / 2 - e
    save("h_weld", [
        f"load per length {f:.2f} N/mm; moment {m:.0f} N mm/mm; couple force {m/12:.2f} N/mm",
        f"a5 both sides: shear {f/10:.2f}, couple {m/12/5:.2f}, together {two:.2f} MPa; one side only: {f/5:.2f} +"
        f" {6*m/25:.1f} = {one:.1f} MPa, {one/two:.0f} times",
        f"z5: throat {s.throat(5):.2f} mm; both sides {two2:.2f}; one side {one2:.1f} MPa, {one2/one:.2f} times;"
        f" z7 throat {s.throat(7):.2f}; a5 leg {5*math.sqrt(2):.2f}",
        f"plate pushed aside, load at {far:.1f} mm: a5 both sides {two3:.1f} MPa, z5 one side {one4:.0f} MPa",
        f"end of the middle beam: p s l/2 over the gap s = {p*r_rim:.1f} N/mm, {p*r_rim/f:.1f} times the mean",
        f"ring as a cantilever: {s.ring_bending(m, 12):.1f} MPa; pushed aside and end of a beam"
        f" {s.ring_bending(m3 * p * r_rim / f, 12):.1f} MPa",
        f"weld metal of two fillets a5: {rho*L*25:.2f} kg; z5: {rho*L*12.5:.2f} kg",
        f"stress ratio of the same load on z5 for a5: {math.sqrt(2):.3f}; life ratio with slope 3 {2**1.5:.2f}",
    ])


def m_examples():
    out = []
    # 1: chapter 6 vessel, bed 0.60 m, 180 kg
    A = PI / 4 * 0.36
    w = 180 * s.G0 / A
    U = 30 * gas.R * T / P_BLOW / A
    rb = gas.density(P_BLOW, T)
    a, b = s.gradient(U, rb, MU, BEAD)
    L = 180 / 631.35 / A
    dp = s.outflow_drop(U, rb, MU, BEAD, L)
    tot = w + dp
    sup = 280.0
    out += [f"ex1: area {A:.4f}, weight {w/1000:.2f} kPa, L {L:.3f}, U {U:.3f}, terms {a:.0f} {b:.0f}, drop"
            f" {dp/1000:.2f}, load {tot/1000:.2f} kPa; t solid {s.plate_thickness(tot/1e6, sup, S_ALLOW):.2f},"
            f" perforated {s.plate_thickness(tot/1e6, sup, S_ALLOW, ETA):.2f} mm;"
            f" with half as much again {s.plate_thickness(1.5*tot/1e6, sup, S_ALLOW, ETA):.2f}"]
    # 2: deflector for DN 50
    n = 10.0
    u = n * gas.R * T / P_FEED / A
    rho = gas.density(P_FEED, T)
    a, b = s.gradient(u, rho, MU, BEAD)
    bed = (a + b) * L
    sl = 1 + b / (a + b)
    an = PI / 4 * 0.0525**2
    v = u * A / an
    q = rho * v * v / 2
    need = math.sqrt(q / (0.02 * sl * bed))
    out += [f"ex2: u {u:.4f} v {v:.2f} q {q:.0f} bed {bed:.0f} slope {sl:.3f} excess {q/bed/sl:.3f}; ratio for 2 %"
            f" {need:.2f}; height with 150 mm deflector {1000*need*an/(PI*.15):.1f} mm; for 1 %"
            f" {1000*need*math.sqrt(2)*an/(PI*.15):.1f}"]
    # 3: ring too narrow? tolerance: bed 600
    ts = [4 / PI, 3.0, 3.0]
    out += [f"ex3: vessel 600, plate 584 +-3, girth +-4, oval 1 %: worst +-{s.worst(ts):.2f}, rss {s.rss(ts):.2f};"
            f" clearance {16-s.worst(ts):.2f} to {16+s.worst(ts):.2f}; ring at least"
            f" {16+s.worst(ts)+10:.1f} for 10 mm overlap; statistical {16+s.rss(ts)+10:.1f}"]
    save("m_examples", out)


def project_bed():
    """Weight and largest downward loss (Pa) on the lower tangent line of the project vessel, from its
    published masses, velocity and pressure: a second route to vessel_bed_load and vessel_bed_drop_down."""
    get = lambda k: read("design", k)                                     # noqa: E731
    d = get("vessel_inner_diameter")
    head = constant("internals_ball_density") * PI * d**3 / 24
    above = get("bed_guard_mass") + get("bed_zeolite_mass") + get("vessel_ball_mass") - head
    u, P, warm = get("bed_velocity_down_max"), get("cycle_pressure_low") * BAR, get("feed_temperature") + 273.15
    depth = get("bed_height") + get("bed_guard_height")
    a, b = s.gradient(u, gas.density(P, warm), gas.viscosity(warm), get("bed_pellet_diameter"))
    return dict(head=head, above=above, weight=above * s.G0 / get("bed_area"), u=u, P=P, depth=depth, a=a, b=b,
                drop=(a + b) * depth)


def dead_factor(free):
    """Factor of the dead gas (chapter 22) with `free` m3 of the upper head without balls; flows of the bed
    itself. Written out here as a second route to recovery_factor_dead_gas_filled."""
    get = lambda k: read("design", k)                                     # noqa: E731
    r, half = process.recovery_estimate(), get("cycle_half_time")
    d, lost, void = get("vessel_inner_diameter"), process.TOP_LOST, process.VOID_BALLS
    gas_top = void * (PI * d**3 / 24 + PI / 4 * d**2 * get("bed_balls_height")) + (1 - void) * free
    top = gas_top * r["drop"] / gas.R / (get("feed_temperature") + 273.15)
    n_f = get("feed_flow_molar") * half - r["low"]
    n_p = get("train_capacity") * 101325 / (gas.R * 273.15) / 3600 * half + lost * top
    return dict(volume=gas_top, top=top, low=r["low"], n_f=n_f, n_p=n_p, drop=r["drop"],
                factor=(1 - lost * top / n_p) / (1 + r["low"] / n_f))


def top_head(d, od, wall):
    """Upper head of the project vessel: balls up to the closed end of the strainer of N2."""
    get = lambda k: read("design", k)                                     # noqa: E731
    length, rho = get("vessel_strainer_length_top"), constant("internals_ball_density")
    level = d / 4 - length
    free = s.head_free(d, level) / 1e6                                                     # litres
    full = 2 * s.head_free(d, 0) / 1e6 + PI / 4 * d**2 * get("bed_balls_height") / 1000
    phi = PHI_S * PHI_P
    ratio = phi * 4 * od * length / (od - 2 * wall)**2
    v = get("bed_velocity_down_max") * (d / (od - 2 * wall))**2
    swing = (get("cycle_pressure_high") - get("cycle_pressure_low")) * BAR
    warm = get("feed_temperature") + 273.15
    low_balls = rho * s.head_free(d, 0) / 1e9
    dead = dead_factor(free / 1000)
    return [
        f"N2: length {length:.0f}, level of the balls {level:.0f} mm above the tangent line, x {level/(d/4):.4f};"
        f" free {free:.2f} L of {s.head_free(d, 0)/1e6:.2f}, published {get('vessel_top_free_volume'):.1f}",
        f"   all ball spaces {full:.2f} L, filled {full-free:.2f} L, {rho*(full-free)/1000:.1f} kg, published"
        f" {get('vessel_ball_mass_poured'):.1f}; for loads {get('vessel_ball_mass'):.1f};"
        f" difference {rho*free/1000*s.G0/get('bed_area')/1000:.2f} kPa",
        f"   open area {phi:.4f}, ratio {ratio:.3f}, published {get('vessel_strainer_open_ratio_top'):.2f};"
        f" used up at blocked part {1-1/ratio:.3f}; tube {v:.1f} m/s, published"
        f" {get('vessel_nozzle_velocity_equalise'):.1f}; openings {v/ratio:.0f} m/s",
        f"   gas of the free space {free/1000*swing/gas.R/warm:.2f} mol a cycle",
        f"   balls below {low_balls:.1f} kg, above the zeolite {rho*(full-free)/1000-low_balls:.1f} kg",
        f"   gas above the bed {dead['volume']:.4f} m3, pressure drop {dead['drop']/BAR:.2f} bar: n_top {dead['top']:.2f},"
        f" n_low {dead['low']:.2f}, n_P {dead['n_p']:.1f}, n_F {dead['n_f']:.0f} mol; f_dead {dead['factor']:.3f},"
        f" published {get('recovery_factor_dead_gas_filled'):.3f}, used in the design"
        f" {get('recovery_factor_dead_gas'):.3f}",
    ]


def j_dead():
    """The project vessel: balls instead of a grid. Values by name from companion/design."""
    get = lambda k: read("design", k)                                     # noqa: E731
    d, load, bed = 1000 * get("vessel_inner_diameter"), get("vessel_bed_load"), project_bed()
    od, wall, length = vessel.STRAINER_OD, vessel.STRAINER_T, get("vessel_strainer_length")
    ratio = PHI_S * PHI_P * (4 * od * length + od**2) / (od - 2 * wall)**2
    start = process.cycle_pressures()[0][2]
    warm = get("feed_temperature") + 273.15
    b_low = s.gradient(1.0, gas.density(start, warm), gas.viscosity(warm), get("bed_pellet_diameter"))[1]
    save("j_dead", [
        f"project vessel D {d:.0f} mm; {bed['above']:.0f} kg above the line, {bed['weight']/1000:.1f} kPa; design load"
        f" {bed['weight']/1000+constant('internals_dp_design'):.1f} kPa, published {load:.1f};"
        f" part of the design pressure {load/100/get('vessel_design_pressure'):.3f}",
        f"equalisation, valve fully open at once: u {bed['u']:.3f} m/s at {bed['P']/BAR:.3f} bar, a {bed['a']/bed['u']:.0f}"
        f" b {bed['b']/bed['u']**2:.0f}, ({bed['a']:.0f} + {bed['b']:.0f}) x {bed['depth']:.2f} = {bed['drop']/1000:.1f} kPa,"
        f" published {get('vessel_bed_drop_down'):.1f}",
        f"start of blowdown, waste valve fully open: U {vessel.waste_velocity():.3f} m/s at"
        f" {start/BAR:.2f} bar, b {b_low:.0f}, drop"
        f" {1000*vessel.support_load()['blowdown']:.1f} kPa",
        f"balls of one head {bed['head']:.0f} kg; in 1000 mm {(1000/d)**3:.1f} times",
        f"strainer {od} x {wall}, {length:.0f} mm: {PHI_S*PHI_P:.3f} -> ratio {ratio:.2f}, published"
        f" {get('vessel_strainer_open_ratio'):.2f}",
        f"balls below {get('vessel_ball_low'):.0f} mm, above {get('vessel_ball_top'):.0f} mm",
    ] + top_head(d, od, wall))


def x_exercises():
    p, w = BLUE["design"] / 1e6, BLUE["weight"] / 1e6
    out = [f"1: screens: 14 mesh 1.31/0.50 open {s.open_screen(1.31,.5):.3f}; 20 mesh .915/.355"
           f" {s.open_screen(.915,.355):.3f}; 24 mesh .703/.355 {s.open_screen(.703,.355):.3f}",
           f"2: pitch 12, hole 10: ligament {s.ligament(10,12):.4f} open {s.open_plate(10,12):.3f}; t"
           f" {s.plate_thickness(p, R_SUP, S_ALLOW, s.ligament(10,12)):.1f} mm; pitch 20: {s.ligament(10,20):.2f}"
           f" {s.open_plate(10,20):.3f} t {s.plate_thickness(p, R_SUP, S_ALLOW, .5):.1f}"]
    out += [f"3: clamped: stress ratio {0.75/(3*(3+s.NU)/8):.3f}, thickness ratio {math.sqrt(.75/(3*(3+s.NU)/8)):.3f}"]
    U2 = BLUE["U"] * 1.5
    drop = s.outflow_drop(U2, BLUE["rb"], MU, BEAD, DEPTH)
    a, b = s.gradient(U2, BLUE["rb"], MU, BEAD)
    out += [f"4: blowdown 150 mol/s: U {U2:.3f}, {a/2:.0f}+{b/3:.0f}, drop {drop/1000:.2f} kPa, load"
            f" {(BLUE['weight']+drop)/1000:.2f} kPa against {p*1000:.2f}"]
    out += [f"5: tilt for 1 %: +-{0.01*(1+BLUE['s_feed'])*DEPTH*1000:.0f} mm"]
    out += [f"6: DN 150 nozzle, bore 152: velocity {BLUE['v']*(98.3/152)**2:.2f}, q {BLUE['q']*(98.3/152)**4:.0f} Pa,"
            f" excess {BLUE['q']*(98.3/152)**4/BLUE['feed']/BLUE['slope']:.3f}"]
    out += [f"7: beam 60 high: {s.beam_stress(p, 250, 2*R_SUP, 10, 60):.0f} MPa; 12 x 70"
            f" {s.beam_stress(p, 250, 2*R_SUP, 12, 70):.0f}; allowed height for 150 MPa"
            f" {80*math.sqrt(s.beam_stress(p, 250, 2*R_SUP, 10, 80)/150):.1f}"]
    lam = 1 / (4 * .75 * .5)
    gam = w * 1e6 / 1.7
    out += [f"8: wall friction with gas force: {(1-math.exp(-1.7/lam))*lam*(gam+20e3/1.7)/1000:.2f} kPa"]
    # Kabul: free depressurisation to 0.82 bar
    out += [f"7b: length 970: {s.beam_stress(p, 250, 970, 10, 60):.0f}, {s.beam_stress(p, 250, 970, 12, 70):.0f} MPa"]
    out += [f"9: 90 % blocked at feed: {(BLUE['screen_feed']+BLUE['plate_feed'])*100:.0f} Pa,"
            f" 95 %: {(BLUE['screen_feed']+BLUE['plate_feed'])*400:.0f} Pa of {BLUE['feed']:.0f}"]
    # piece width through a DN 200 hole
    out += [f"10: manhole: DN 200 bore 199.1, largest strip, 80 mm beam + 8 mm plate"
            f" {math.sqrt(199.1**2-88**2):.1f} mm; pieces of a 980 plate {math.ceil(980/math.sqrt(199.1**2-8**2))}"]
    save("x_exercises", out)


def main():
    a_load()
    b_plate()
    c_screen()
    d_jet()
    f_views()
    g_chain()
    h_datum()
    i_weld()
    m_examples()
    x_exercises()
    j_dead()
    rec = lambda v, u, n: dict(value=round(v, 5), unit=u, note=n, tag="computed",      # noqa: E731
                               source="companion/ch32/numbers32.py", retrieved="2026-12-25")
    publish("ch32", {
        "support_load": rec(BLUE["design"] / 1000, "kPa", "design load on the bed support of the example vessel"),
        "support_plate_no_beams": rec(BLUE["treq"], "mm", "least thickness of its perforated plate without beams,"
                                      " corrosion not included"),
    })


if __name__ == "__main__":
    main()
