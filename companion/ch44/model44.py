"""Chapter 44: uncertain inputs, the three outputs, and three ways to follow them.

    python companion/ch44/model44.py

The design judged here is the TRIAL DESIGN of this chapter (the base case of the
simulator, two beds of 0.5 m), not the plant of the project: Chapters 22 and 23 own that.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import constant, publish, read                       # noqa: E402
from ch44 import surrogate44 as SG                                         # noqa: E402
from design import demand as DEM, outdoor as OD                            # noqa: E402

R, YO, YP = constant("gas_constant"), constant("air_oxygen"), 0.93
CN = 101325 / (R * 273.15)                     # mol per Nm3
AREA = math.pi / 4 * 0.5 ** 2                  # m2, trial design
HERAT, KABUL = (OD.conditions(c) for c in ("herat", "kabul"))
DEMAND = round(DEM.nm3h(DEM.summary(True, DEM.YEARS)["peak"]), 1)          # Nm3/h
U_DEMAND = 6.5                                 # standard uncertainty, Ch 20
GP, GR = SG.grid_factor()
E_EXTRA = 50.0                                 # kPa lost before the receiver
YEAR = 8760.0
SEED, N = 44, 400_000


# ---- distributions: inverse of the distribution function ------------------
# [start: inverse]
def uniform(lo, hi):
    return lambda u: lo + (hi - lo) * u


def loguniform(lo, hi):
    return lambda u: lo * (hi / lo) ** u


def triangular(lo, mode, hi):
    cut = (mode - lo) / (hi - lo)

    def inverse(u):
        left = lo + np.sqrt(u * (hi - lo) * (mode - lo))
        right = hi - np.sqrt((1 - u) * (hi - lo) * (hi - mode))
        return np.where(u < cut, left, right)
    return inverse


def lognormal(median, s):
    from scipy.special import ndtri            # inverse of the normal table
    return lambda u: median * np.exp(s * ndtri(u))
# [end: inverse]


S_DEMAND = math.sqrt(math.log(1 + (U_DEMAND / DEMAND) ** 2))


def site(v):
    """p_w (water vapour, kPa) is kept for the whole year; free_air at the hot temperature."""
    return {"p_amb": v["pressure_standard"], "cold": v["temperature_cold"],
            "mean": v["temperature_mean"], "hot": v["temperature_hot"],
            "p_w": v["water_pressure_hot"], "free_air": v["free_air_hot"]}


PLACE = {c: site(v) for c, v in (("herat", HERAT), ("kabul", KABUL))}
P_WATER = PLACE["herat"]["p_w"]


def inputs(place="herat"):
    """name -> (inverse function, nominal value of the first sheet)"""
    p = PLACE[place]
    return {
        "demand": (lognormal(DEMAND, S_DEMAND), DEMAND),
        "a": (uniform(0.80, 1.00), 1.0),
        "f_o": (loguniform(1.0, 2.4), 1.0),
        "f_k": (loguniform(0.5, 2.0), 1.0),
        "m": (uniform(0.65, 1.00), 1.0),
        "t_out": (triangular(p["cold"], p["mean"], p["hot"]), 15.0),
        "p_gauge": (uniform(480.0, 520.0), 600 - 101.325),
        "eta": (uniform(0.55, 0.75), 0.65),
        "e_aux": (uniform(0.03, 0.10), 0.05),
        "t_grid": (uniform(1.0, 8.0), 4.0),
        "p_d": (uniform(0.01, 0.10), 0.05),
        "lam": (uniform(2.0, 6.0), 4.0),
        "t_wait": (loguniform(4.0, 240.0), 24.0),
        "t_fix": (uniform(2.0, 12.0), 6.0),
    }


GROUP = {"capacity": ("a", "f_o", "f_k", "m", "t_out", "p_gauge"),
         "margin": ("demand", "a", "f_o", "f_k", "m", "t_out", "p_gauge"),
         "energy": ("a", "f_o", "f_k", "m", "t_out", "p_gauge", "eta", "e_aux"),
         "down": ("t_grid", "p_d", "lam", "t_wait", "t_fix")}
OUTAGES = 13.0                                 # per month, World Bank 2026


# ---- the model --------------------------------------------------------------
# [start: capacity]
ROOM = 10.0                                    # C, the plant room is not colder


def feed_temperature(t_out):
    """Air at the beds (K): 10 K above a plant room that is kept above ROOM."""
    return np.maximum(t_out, ROOM) + 10.0 + 273.15


def bed_state(x, p_amb):
    z = {"a": x["a"], "f_o": x["f_o"], "f_k": x["f_k"],
         "t_feed": feed_temperature(x["t_out"]), "p_amb": p_amb,
         "p_gauge": x["p_gauge"]}
    return GP * SG.predict("product", z), GR * SG.predict("recovery", z)


def ceilings(x, p_amb, d2=1.0, suction=None, p_w=None):
    """Product flow (Nm3/h) that the beds and that the compressor allow.
    d2 = area of the beds / area of the trial design; the compressor grows with it.
    suction (m3/h) and p_w (kPa) belong to the place; without them: Herat."""
    n_p, psi = bed_state(x, p_amb)
    beds = x["m"] * d2 * AREA * n_p * 3600 / CN
    dry = p_amb - (P_WATER if p_w is None else p_w)            # kPa
    phi = OD.P0 / dry * (x["t_out"] + 273.15) / 273.15
    feed = d2 * (SUCTION if suction is None else suction) / phi
    return beds, feed * YO * x["m"] * psi / YP


def capacity(x, p_amb, d2=1.0, suction=None, p_w=None):
    return np.minimum(*ceilings(x, p_amb, d2, suction, p_w))
# [end: capacity]


def base_feed():
    """Feed (Nm3/h) of the trial design in the base case of the simulator."""
    return read("psa", "product_flow") * AREA * 3600 / CN * read("psa", "specific_feed")


def suction_of(place):
    """Suction flow (m3/h) of a compressor chosen for the hot air of this place."""
    return base_feed() * PLACE[place]["free_air"]


SHEET = round(read("psa", "product_flow") * AREA * 3600 / CN, 1)   # Nm3/h, on the first sheet
SUCTION = suction_of("herat")                  # m3/h, chosen at 42 C


def at_place(place):
    """The arguments of ceilings() and capacity() that belong to a place."""
    return dict(p_amb=PLACE[place]["p_amb"], suction=suction_of(place), p_w=PLACE[place]["p_w"])


# [start: energy]
def energy(x, p_amb):
    """kWh per Nm3 of product: isentropic work, one stage (Ch 15)."""
    _, psi = bed_state(x, p_amb)
    k = 0.4 / 1.4
    ratio = (p_amb + x["p_gauge"] + E_EXTRA) / p_amb
    w = R * (x["t_out"] + 273.15) / k * (ratio ** k - 1)          # J/mol of air
    return YP / (YO * x["m"] * psi) * w / x["eta"] * CN / 3.6e6 + x["e_aux"]
# [end: energy]


# [start: down]
def down_parts(x):
    """Fraction of time without product: (no electricity, plant broken)."""
    grid = OUTAGES * 12 * x["t_grid"] / YEAR
    tau = x["lam"] * (x["t_wait"] + x["t_fix"]) / YEAR
    return grid * x["p_d"], tau / (1 + tau)


def down(x):
    """Hours per year; both parts independent."""
    u, v = down_parts(x)
    return YEAR * (1 - (1 - u) * (1 - v))
# [end: down]


def output(name, x, place="herat", d2=1.0):
    p = PLACE[place]["p_amb"]
    if name == "capacity":
        return capacity(x, d2=d2, **at_place(place))
    if name == "margin":
        return np.log(capacity(x, d2=d2, **at_place(place)) / x["demand"])
    return energy(x, p) if name == "energy" else down(x)


# ---- Monte Carlo ------------------------------------------------------------
def sample(n=N, place="herat", seed=SEED, fixed=None):
    rng = np.random.default_rng(seed)
    x = {k: f(rng.random(n)) for k, (f, _) in inputs(place).items()}
    for k, v in (fixed or {}).items():
        x[k] = np.full(n, float(v))
    return x


def nominal(place="herat"):
    return {k: v for k, (_, v) in inputs(place).items()}


def middle(place="herat"):
    """Every input at the median of its distribution."""
    return {k: float(f(np.array(0.5))) for k, (f, _) in inputs(place).items()}


def moments(place="herat"):
    """Mean and standard deviation of every input, by the rectangle rule in u."""
    u = (np.arange(20000) + 0.5) / 20000
    return {k: (float(f(u).mean()), float(f(u).std())) for k, (f, _) in inputs(place).items()}


# ---- first-order propagation ---------------------------------------------------
# [start: propagate]
def propagate(name, names, place="herat"):
    """Mean point, slopes c_i by central differences, contributions c_i u_i."""
    mu = moments(place)
    x0 = {k: v[0] for k, v in mu.items()}
    parts = {}
    for k in names:
        h = 0.05 * mu[k][1]
        up, dn = dict(x0, **{k: x0[k] + h}), dict(x0, **{k: x0[k] - h})
        parts[k] = float((output(name, up, place) - output(name, dn, place)) / (2 * h)) * mu[k][1]
    return float(output(name, x0, place)), parts, math.sqrt(sum(v * v for v in parts.values()))
# [end: propagate]


# ---- variance-based indices -----------------------------------------------------
# [start: sobol]
def sobol(f, inverses, n=2 ** 17, seed=SEED):
    """First-order S_i and total T_i of y = f(dict of inputs), independent inputs."""
    names = list(inverses)
    k = len(names)
    rng = np.random.default_rng(seed)
    A, B = rng.random((n, k)), rng.random((n, k))

    def y(U):
        return f({m: inverses[m](U[:, j]) for j, m in enumerate(names)})
    ya, yb = y(A), y(B)
    mean, var = np.concatenate([ya, yb]).mean(), np.concatenate([ya, yb]).var()
    S, T = {}, {}
    for j, m in enumerate(names):
        AB = A.copy()
        AB[:, j] = B[:, j]                     # only input j comes from B
        yab = y(AB)
        S[m] = float(np.mean((yb - mean) * (yab - ya)) / var)
        T[m] = float(np.mean((ya - yab) ** 2) / (2 * var))
    return S, T, float(var)
# [end: sobol]


def indices(name, place="herat", n=2 ** 16):
    inv = {k: inputs(place)[k][0] for k in GROUP[name]}
    return sobol(lambda x: output(name, x, place), inv, n)


def first_by_bins(name, key, place="herat", bins=50):
    """Second route to S_i: variance of the mean of y inside narrow slices of x_i."""
    rng = np.random.default_rng(7)
    inv = inputs(place)
    u = {k: rng.random(200_000) for k in GROUP[name]}
    y = output(name, {k: inv[k][0](v) for k, v in u.items()}, place)
    slot = (u[key] * bins).astype(int)
    means = np.array([y[slot == b].mean() for b in range(bins)])
    return float(means.var() / y.var())


# ---- what follows ----------------------------------------------------------------
def enough(x, place="herat", d2=1.0):
    return float(np.mean(output("capacity", x, place, d2) >= x["demand"]))


def area_needed(x, place="herat", c=0.95):
    """Factor on bed area and compressor so that demand is met with probability c."""
    g = x["demand"] / capacity(x, **at_place(place))
    return float(np.quantile(g, c))


# [start: update]
def update(u0, um):
    """Standard uncertainty after a measurement: precisions add."""
    return 1 / math.sqrt(1 / u0 ** 2 + 1 / um ** 2)
# [end: update]


def mode_for_mean(lo, mean, hi):
    """Most likely value of a triangular distribution that has this mean."""
    return 3 * mean - lo - hi


def energy_with_idling(x, p_amb, idle):
    """The compressor delivers x = used / available air and runs unloaded in between:
    its power falls only to idle + (1 - idle) x (Ch 24)."""
    b, c = ceilings(x, p_amb)
    load = np.minimum(b / c, 1.0)
    return (energy(x, p_amb) - x["e_aux"]) * (idle / load + 1 - idle) + x["e_aux"]


def index_of_temperature(room):
    """S_i and S_tot of the outdoor temperature for the margin, with another lowest room
    temperature. Not below 0 C: the runs behind the surrogate start at 10 C at the beds."""
    global ROOM
    keep, ROOM = ROOM, room
    try:
        S, T, _ = indices("margin")
    finally:
        ROOM = keep
    return S["t_out"], T["t_out"]


def cases(x):
    """One assumption changed at a time: what each statement of the text rests on."""
    p, n = PLACE["herat"]["p_amb"], len(x["a"])
    cap, ok = capacity(x, p), capacity(x, p) >= x["demand"]
    alpha = read("ch09", "selectivity_n2_o2_23C") / x["f_o"]
    one = np.ones(n)
    out = [f"m = 1: P(enough) {100 * enough({**x, 'm': one}):.1f} %; m = 1 and f_O = 1: "
           f"{100 * enough({**x, 'm': one, 'f_o': one}):.1f} %",
           f"capacity above {SHEET:.1f} in {100 * np.mean(cap > SHEET):.2f} % of the samples, largest "
           f"{cap.max():.1f}",
           f"selectivity: median {np.median(alpha):.2f}, above 6.5 in "
           f"{pct(np.mean(alpha > 6.5))} %; P(enough) of the samples below 6.5: "
           f"{100 * ok[alpha < 6.5].mean():.1f} %",
           f"m psi: median {np.median(x['m'] * bed_state(x, p)[1]):.3f}"]
    c = PLACE["herat"]
    mode = mode_for_mean(c["cold"], c["mean"], c["hot"])
    v = np.random.default_rng(12).random(n)
    for label, m in (("mode = yearly mean", c["mean"]), ("mode for the right mean", mode)):
        t = triangular(c["cold"], m, c["hot"])(v)
        out.append(f"{label} {m:.1f} C: mean {t.mean():.1f}, P(enough) "
                   f"{100 * enough({**x, 't_out': t}):.1f} %")
    mu = {k: w[0] for k, w in moments().items()}
    out.append("capacity at the means against the outdoor temperature: " + ", ".join(
        f"{t:.0f} C {float(capacity({**mu, 't_out': float(t)}, p)):.1f}" for t in (0, 10, 20, 30, 42)))
    best = {**nominal(), "eta": 0.75, "e_aux": 0.03}
    out.append(f"energy of the sheet {float(energy(nominal(), p)):.2f}, with eta 0.75 and e_aux "
               f"0.03 {float(energy(best, p)):.2f} kWh/Nm3")
    rel = [abs(v) / float(mu["m"] * bed_state(mu, p)[1]) for v in recovery_parts(mu, p)]
    out.append(f"relative u of m psi {math.sqrt(sum(r * r for r in rel)):.3f}, of eta "
               f"{moments()['eta'][1] / mu['eta']:.3f}")
    idle = read("design", "compressor_idle_share")
    out.append(f"energy, mean, with the idle share {idle}: "
               f"{energy_with_idling(x, p, idle).mean():.2f} (without {energy(x, p).mean():.2f})")
    d2 = (read("design", "vessel_inner_diameter") / 0.5) ** 2
    out.append(f"beds of {read('design', 'vessel_inner_diameter')} m: one train {pct(enough(x, d2=d2))} %, "
               f"two together {pct(np.mean(2 * capacity(x, p, d2) >= x['demand']))} %")
    out.append("index of the outdoor temperature (S, S_tot): " + "; ".join(
        "room above {:.0f} C {:.3f}, {:.3f}".format(r, *index_of_temperature(r))
        for r in (10.0, 0.0)))
    s_c, s_d = float(np.std(np.log(cap))), S_DEMAND
    s_r = math.sqrt(math.log(1 + (math.hypot(U_FLOW, U_GROWTH) / DEMAND) ** 2))
    left = sum(indices("capacity")[0][k] for k in ("t_out", "a", "p_gauge"))
    s_t = math.sqrt(U_TEST ** 2 + left * s_c ** 2)
    out.append(f"by hand: s_C {s_c:.3f}, s_D {s_d:.3f}, together {math.hypot(s_c, s_d):.3f}; after: "
               f"s_C {s_t:.3f} (share left {left:.3f}), s_D {s_r:.3f}, together "
               f"{math.hypot(s_t, s_r):.3f}")
    h, y = 0.02, []
    for sign in (1, -1):
        y.append(float(capacity({**mu, "f_o": mu["f_o"] + sign * h}, p)))
    out.append(f"slope for f_O at the means, h = {h}: {y[0]:.3f}, {y[1]:.3f}, c = "
               f"{(y[0] - y[1]) / (2 * h):.2f} Nm3/h")
    dem = x["demand"]
    z = (cap.mean() - dem.mean()) / math.hypot(cap.std(), dem.std())
    out.append(f"normal curves with the counted means and s: P(enough) "
               f"{50 * math.erfc(-z / math.sqrt(2)):.1f} %")
    q = {k: math.exp(np.quantile(g, 0.95)) for k, g in ways(x).items()}
    small = math.exp(1.645 * (update(0.20, 0.08) - 0.20))          # example 3
    for n_c in (1.0, 0.6):
        out.append(f"cost ~ area^{n_c}: saving, order now -> both measurements "
                   f"{1 - (q['both'] / q['order now']) ** n_c:.2f}; example 3 "
                   f"{1 - small ** n_c:.2f}")
    q95 = math.exp(1.645 * float(np.std(np.log(x["demand"] / cap))))
    out.append(f"margin from the log-normal formula, order now: {q95:.2f}")
    return out


def recovery_parts(mu, p):
    """c_i u_i of the recovery m psi, central differences."""
    out = []
    for k in ("a", "f_o", "f_k", "m", "t_out", "p_gauge"):
        s = moments()[k][1]
        h = 0.05 * s
        f = [float(q["m"] * bed_state(q, p)[1]) for q in
             ({**mu, k: mu[k] + h}, {**mu, k: mu[k] - h})]
        out.append((f[0] - f[1]) / (2 * h) * s)
    return out


def pct(v):
    return f"{100 * v:.1f}"


def show(title, names, S, T):
    lines = [title, "  input      S_i      T_i"]
    for k in sorted(names, key=lambda m: -T[m]):
        lines.append(f"  {k:9s} {S[k]:6.3f}   {T[k]:6.3f}")
    return lines + [f"  sum       {sum(S.values()):6.3f}   {sum(T.values()):6.3f}"]


def summary(y):
    q = np.quantile(y, [0.025, 0.05, 0.5, 0.95, 0.975])
    return (f"mean {y.mean():.3f}, s {y.std():.3f}, median {q[2]:.3f}, 5 % {q[1]:.3f}, "
            f"95 % {q[3]:.3f}")


def main():
    out = []
    mu = moments()
    out += ["input      nominal    mean      u       median"]
    med = middle()
    for k, (m, u) in mu.items():
        out.append(f"{k:9s} {nominal()[k]:8.3f} {m:8.3f} {u:8.4f} {med[k]:8.3f}")
    SG.save("a_inputs", out)

    p = PLACE["herat"]["p_amb"]
    x0 = nominal()
    sea = {**x0, "t_out": 15.0}
    b, c = ceilings(sea, 101.325)
    out = [f"demand {DEMAND} Nm3/h, u {U_DEMAND}, s of ln {S_DEMAND:.4f}",
           f"trial design: area of a bed {AREA:.4f} m2, feed {base_feed():.1f} Nm3/h, "
           f"suction {SUCTION:.1f} m3/h",
           f"sea level, 25 C at the beds: beds {float(b):.2f}, compressor {float(c):.2f} Nm3/h"]
    for t in (15.0, 42.0):
        x = {**x0, "t_out": t}
        b, c = ceilings(x, p)
        n, psi = bed_state(x, p)
        phi = OD.P0 / (p - P_WATER) * (t + 273.15) / 273.15
        out.append(f"Herat, outdoor {t:.0f} C: n_P {float(n):.4f}, psi {float(psi):.4f}, phi "
                   f"{phi:.4f}, beds {float(b):.2f}, compressor {float(c):.2f}, e "
                   f"{float(energy(x, p)):.3f}")
    xm = {k: v[0] for k, v in mu.items()}
    n, psi = bed_state(xm, p)
    b, c = ceilings(xm, p)
    out += [f"mean of every input: t_out {xm['t_out']:.2f}, n_P {float(n):.4f}, psi {float(psi):.4f}",
            f"  m psi {xm['m'] * float(psi):.4f}; beds {float(b):.2f}, compressor {float(c):.2f}, "
            f"e {float(energy(xm, p)):.3f}, down {float(down(xm)):.1f} h/yr"]
    u, v = down_parts(xm)
    out.append(f"  no electricity {float(u):.5f}, broken {float(v):.5f} of the time")
    SG.save("b_model", out)

    out = []
    for name in ("capacity", "margin", "energy", "down"):
        y0, parts, uc = propagate(name, GROUP[name])
        out.append(f"{name}: at the means {y0:.4f}, u_c {uc:.4f}")
        for k in sorted(parts, key=lambda m: -abs(parts[m])):
            out.append(f"  {k:9s} c u = {parts[k]:+9.4f}   share {100 * parts[k] ** 2 / uc ** 2:5.1f} %")
    y0, parts, uc = propagate("capacity", GROUP["capacity"])
    lin = 0.5 * math.erfc((DEMAND - y0) / math.hypot(uc, U_DEMAND) / math.sqrt(2))
    out.append(f"straight-line route to P(enough): u of the difference "
               f"{math.hypot(uc, U_DEMAND):.3f}, z {(y0 - DEMAND) / math.hypot(uc, U_DEMAND):.3f}, "
               f"P {100 * lin:.1f} %")
    SG.save("d_propagation", out)

    x = sample()
    y = {n: output(n, x) for n in ("capacity", "energy", "down")}
    pe = enough(x)
    b, c = ceilings(x, p)
    out = [f"{N} samples, Herat"] + [f"{n}: {summary(v)}" for n, v in y.items()]
    out += [f"P(capacity >= demand) = {100 * pe:.2f} %, standard error "
            f"{100 * math.sqrt(pe * (1 - pe) / N):.3f} %",
            f"compressor is the smaller ceiling in {pct(np.mean(c < b))} % of the samples",
            f"variance of the beds alone against the smaller of both: s {b.std():.3f}, "
            f"{y['capacity'].std():.3f}"]
    for k in (100, 1000, 10000, 100000):
        ok = (y["capacity"][:k] >= x["demand"][:k]).mean()
        out.append(f"  first {k:6d} samples: P {100 * ok:6.2f} %, standard error "
                   f"{100 * math.sqrt(pe * (1 - pe) / k):.2f} %")
    out.append(f"availability: mean {pct(1 - y['down'].mean() / YEAR)} %, 5 % level "
               f"{pct(1 - np.quantile(y['down'], .95) / YEAR)} %")
    SG.save("e_montecarlo", out)

    out, keep = [], {}
    for name in ("capacity", "margin", "energy", "down"):
        S, T, var = indices(name)
        keep[name] = (S, T)
        out += show(f"{name} (s = {math.sqrt(var):.4f}), Herat", GROUP[name], S, T)
    for name, key in (("margin", "m"), ("margin", "f_o"), ("energy", "eta"), ("down", "t_wait")):
        out.append(f"second route, slices: {name}, {key}: S = {first_by_bins(name, key):.3f}")
    SG.save("f_indices", out)

    out = []
    for place in PLACE:
        xs = sample(200_000, place)
        out.append(f"{place}: P(enough) {100 * enough(xs, place):.1f} %, capacity "
                   f"{summary(output('capacity', xs, place))}")
        out.append(f"   energy {summary(output('energy', xs, place))}")
        b, c = ceilings(xs, **at_place(place))
        out.append(f"   compressor {suction_of(place):.1f} m3/h, smaller in {pct(np.mean(c < b))} %")
        if place == "kabul":
            wrong = capacity(xs, **{**at_place(place), "suction": SUCTION})
            out.append(f"   with the compressor chosen for Herat ({SUCTION:.1f} m3/h): mean "
                       f"{wrong.mean():.3f}")
    S, T, _ = indices("capacity", "kabul")
    out += show("capacity, Kabul", GROUP["capacity"], S, T)
    long = sample(200_000, fixed={"t_wait": 2160.0})
    out.append(f"spare part after 90 days: availability {pct(1 - down(long).mean() / YEAR)} %")
    for k in ("t_wait", "lam", "p_d"):
        half = sample(200_000)
        half[k] = half[k] / 2
        out.append(f"{k} halved: mean down {down(half).mean():.1f} h/yr (before {down(x).mean():.1f})")
    SG.save("g_three", out)

    SG.save("h_measure", decisions(x))
    SG.save("k_cases", cases(x))
    publish("ch44", {
        "trial_design_probability_enough": dict(
            value=round(pe, 3), unit="", tag="computed",
            note="trial design of chapter 44 (two beds of 0.5 m), design peak, Herat; assumed "
                 "input distributions; not the plant of the project",
            source="companion/ch44/model44.py", retrieved="2026-12-25"),
        "trial_design_specific_energy_median": dict(
            value=round(float(np.median(y["energy"])), 3), unit="kWh/Nm3", tag="computed",
            note="trial design of chapter 44, Herat, median of the assumed distributions",
            source="companion/ch44/model44.py", retrieved="2026-12-25")})


U_FLOW, U_GROWTH = 0.055 * 33.5, 3.12          # Nm3/h, Ch 20: 90 days of record; growth
U_TEST = 0.03                                  # relative, capacity test; assumed


def tested(x, rng):
    """Capacity when a factory test has shown f_o, f_k and m together to 3 %; ageing,
    weather and pressure stay. Its median is kept, because no result exists yet."""
    p, n = PLACE["herat"]["p_amb"], len(x["a"])
    known = {k: np.full(n, v) for k, v in middle().items() if k in ("f_o", "f_k", "m")}
    y = capacity({**x, **known}, p) * np.exp(U_TEST * rng.standard_normal(n))
    return y * float(np.median(capacity(x, p)) / np.median(y))


def recorded(x, rng):
    """Demand after a winter of records: only this record and the growth are uncertain."""
    s = math.sqrt(math.log(1 + (math.hypot(U_FLOW, U_GROWTH) / DEMAND) ** 2))
    return DEMAND * np.exp(s * rng.standard_normal(len(x["a"])))


def after_measurement(x):
    rng = np.random.default_rng(5)
    return np.log(tested(x, rng) / recorded(x, rng))


def ways(x):
    """ln(demand / capacity) of the samples for the four ways of lesson h."""
    rng = np.random.default_rng(5)
    cap, dem = capacity(x, PLACE["herat"]["p_amb"]), x["demand"]
    stay, better = tested(x, rng), recorded(x, rng)
    return {"order now": np.log(dem / cap), "record the demand": np.log(better / cap),
            "factory test": np.log(dem / stay), "both": np.log(better / stay)}


def decisions(x):
    """Bed area for 95 % after each measurement (the medians kept as they are)."""
    u_dem, rng = math.hypot(U_FLOW, U_GROWTH), np.random.default_rng(5)
    cap, dem = capacity(x, PLACE["herat"]["p_amb"]), x["demand"]
    stay, better = tested(x, rng), recorded(x, rng)
    out = [f"u of the demand after a winter of records: {u_dem:.2f} Nm3/h = "
           f"{pct(u_dem / DEMAND)} %",
           f"s of ln capacity: now {np.log(cap).std():.4f}, after the factory test "
           f"{np.log(stay).std():.4f}",
           "case                s of ln(V_D/V_C)  F 95 %   area factor   D m"]
    for label, g in ways(x).items():
        q, m = np.quantile(g, 0.95), np.median(g)
        out.append(f"{label:20s}    {g.std():.4f}       {math.exp(q - m):.3f}     "
                   f"{math.exp(q):.3f}       {0.5 * math.exp(q / 2):.3f}")
    out.append(f"median capacity {np.median(cap):.2f} Nm3/h; area factor for 50 % "
               f"{math.exp(np.median(np.log(dem / cap))):.3f}")
    for u0, um in ((0.30, 0.03), (0.20, 0.10)):
        out.append(f"update: {u0} with {um} -> {update(u0, um):.4f}")
    for d in (0.5, 0.6, 0.7, 0.8, 0.9):
        out.append(f"D {d:.1f} m: P(enough) {100 * enough(x, d2=(d / 0.5) ** 2):.1f} %, after both "
                   f"{100 * np.mean(np.log(stay / better) + 2 * math.log(d / 0.5) >= 0):.1f} %")
    return out


if __name__ == "__main__":
    main()
