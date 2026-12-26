"""Chapter 28, lessons c and d: response of a measurement, mixing in the receiver, PI control.

    python companion/ch28/loop.py
"""
from __future__ import annotations

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import write_output  # noqa: E402

P0, T0 = 1.01325, 273.15             # bar, K: reference state of Nm3
EX = dict(y0=93.0, y1=80.0, limit=90.0, line=10.0, bore=4e-3, sample=1.0, tau=10.0, confirm=5.0,
          valve=2.0, V=2.0, P=5.0, T=293.15, flow=20.0)     # small example, chosen for teaching


def first_order(t, start, end, tau, delay=0.0):
    return start if t <= delay else end + (start - end) * math.exp(-(t - delay) / tau)


def time_to(limit, start, end, tau, delay=0.0):
    """Time at which a first-order reading passes the limit; inf if it never does."""
    if not min(start, end) < limit < max(start, end):
        return math.inf
    return delay + tau * math.log((start - end) / (limit - end))


def normal_volume(V, P, T):
    return V * P / P0 * T0 / T


# [start: loop]
def simulate(Kc, tau_i, k, theta, load, t_end, dt=0.01):
    """Pressure error of an integrating process with dead time; load step at t = 0.
    dP/dt = k (u(t - theta) - load),  u = Kc e + (Kc/tau_i) * integral of e,  e = -P."""
    lag, P, integral, out = round(theta / dt), 0.0, 0.0, [0.0]
    old = [0.0] * (lag + 1)                       # commands still on their way
    for _ in range(round(t_end / dt)):
        e = -P
        integral += e * dt
        old.append(Kc * e + (Kc / tau_i * integral if tau_i else 0.0))
        P += k * (old.pop(0) - load) * dt
        out.append(P)
    return out
# [end: loop]


def line_delay(bore, length, sample, ratio=1.0):
    """Gas in the sample line divided by the sample flow; bore, length in m, sample in L/min.
    ratio = pressure in the line / pressure at which the flow is stated (equal temperatures)."""
    return math.pi / 4 * bore ** 2 * length / (sample * 1e-3 / 60) * ratio


def pi_gain_limit(k, theta, tau_i):
    """Gain at which the PI loop with dead time keeps a constant amplitude.
    s^2 + a (s + 1/tau_i) exp(-s theta) = 0 at s = i w: w theta = atan(w tau_i), a = w^2/sqrt(w^2 + 1/tau_i^2)."""
    lo, hi = 1e-3 / theta, math.pi / 2 / theta
    for _ in range(100):
        w = (lo + hi) / 2
        lo, hi = (w, hi) if math.atan(w * tau_i) > w * theta else (lo, w)
    return w * w / math.hypot(w, 1 / tau_i) / k


def simc(k, theta, tau_c=None):
    tau_c = theta if tau_c is None else tau_c
    return 1 / (k * (tau_c + theta)), 4 * (tau_c + theta)


def main():
    x = EX
    dead = line_delay(x["bore"], x["line"], x["sample"])
    far = line_delay(x["bore"], x["line"], x["sample"], x["P"] / P0)      # reducer beside the analyser
    t_read = time_to(x["limit"], x["y0"], x["y1"], x["tau"])
    total = dead + t_read + x["confirm"] + x["valve"]
    N = normal_volume(x["V"], x["P"], x["T"])
    tau_r = N / x["flow"] * 3600
    y_after = first_order(total, x["y0"], x["y1"], tau_r)
    t_free = time_to(x["limit"], x["y0"], x["y1"], tau_r)
    stock = normal_volume(x["V"], 1.0, x["T"])
    slow = []
    for y in (60, 80, 88, 89.5):
        t = time_to(90, 93, y, x["tau"])
        iso = dead + t + x["confirm"] + x["valve"]
        slow.append((y, t, iso, first_order(iso, 93, y, tau_r)))
    write_output(__file__, "c_response", [
        f"sample line volume {1e6 * math.pi / 4 * x['bore']**2 * x['line']:.1f} mL, dead time {dead:.2f} s",
        f"first-order part {t_read:.2f} s, confirm {x['confirm']} s, valve {x['valve']} s, total {total:.1f} s",
        f"receiver gas {N:.2f} Nm3, time constant {tau_r:.0f} s = {tau_r / 60:.1f} min",
        f"low-purity gas passed {total * x['flow'] / 3600:.3f} Nm3; receiver after it {y_after:.2f} %",
        f"without isolation the receiver reaches 90 % after {t_free:.0f} s = {t_free / 60:.1f} min",
        f"supply from 5 to 4 bar: {stock:.2f} Nm3, {stock / x['flow'] * 60:.1f} min",
        f"reducer beside the analyser, line at 5 bar: delay {far:.1f} s, total {total - dead + far:.1f} s",
        *[f"to {y:4.1f} %: reading {t:.2f} s, valve closed {iso:.1f} s, "
          f"receiver {yr:.2f} %, fall {93 - yr:.2f}" for y, t, iso, yr in slow]])

    V, full, theta = 1.0, 240.0, 5.0             # air receiver m3; Nm3/h at 100 %; s
    k = P0 * 293.15 / (T0 * V) * full / 3600 / 100
    Kc, ti = simc(k, theta)
    kmax = math.pi / (2 * k * theta)
    load = 20.0                                  # per cent of full flow
    dt, t_end = 0.01, 200.0
    p = simulate(Kc, 0, k, theta, load, t_end, dt)
    pi = simulate(Kc, ti, k, theta, load, t_end, dt)
    fast = simulate(Kc, 10.0, k, theta, load, t_end, dt)
    with open(os.path.join(ROOT, "diagrams", "data", "ch28-loop.csv"), "w", newline="\n") as fh:
        fh.write("t,p,pi,fast\n")
        for j in range(0, len(p), 50):
            fh.write(f"{j * dt:.1f},{p[j]:.5f},{pi[j]:.5f},{fast[j]:.5f}\n")
    zeta = lambda K, t: 0.5 * math.sqrt(k * K * t)           # noqa: E731
    write_output(__file__, "d_loop", [
        f"k = {k:.3e} bar/s per %, dead time {theta} s, load step {load} %",
        f"limit of P gain {kmax:.0f} %/bar",
        f"SIMC: Kc = {Kc:.0f} %/bar, tau_I = {ti:.0f} s, damping without dead time {zeta(Kc, ti):.2f}",
        f"tau_I = 10 s: damping without dead time {zeta(Kc, 10):.2f}",
        f"P only: offset by formula {-load / Kc:.3f} bar, by simulation {p[-1]:.3f} bar",
        f"PI: lowest {min(pi):.3f} bar at {pi.index(min(pi)) * dt:.0f} s, after 200 s {pi[-1]:.4f} bar",
        f"PI with tau_I = 10 s: lowest {min(fast):.3f}, highest {max(fast):.3f} bar",
        f"fall during the dead time alone: k * step * dead time = {k * load * theta:.4f} bar",
        *[f"  PI, tau_I = 40 s, gain {g:.0f}: lowest {min(simulate(g, 40.0, k, theta, load, 100, dt)):.3f} bar"
          for g in (Kc, 250, 300)],
        f"gain limit of the PI loop with tau_I = 40 s: {pi_gain_limit(k, theta, 40.0):.0f} %/bar",
        f"gain 400 (P only) becomes unstable at dead time {math.pi / (2 * k * 400):.2f} s"])

    rise = P0 * 293.15 / T0
    k2 = rise / 2 * 40 / 3600 / 100
    K2, t2 = simc(k2, 8)
    write_output(__file__, "m_examples_loop", [
        f"alarm pressure: {4.5 + rise * 30 * 0.1 / 3:.3f} bar (rise {rise:.4f} bar per Nm3 in 1 m3)",
        f"oxygen receiver: k = {k2:.3e}, Kc = {K2:.0f} %/bar, tau_I = {t2:.0f} s",
        f"  limit {math.pi / (2 * k2 * 8):.0f}, offset 10 %: {10 / K2:.4f} bar",
        f"sample line 30 m: delay {3 * dead:.1f} s, total {3 * dead + t_read + 7:.1f} s"])

    with open(os.path.join(ROOT, "diagrams", "data", "ch28-response.csv"), "w", newline="\n") as fh:
        fh.write("t,line,reading,receiver\n")
        for j in range(0, 481, 2):
            t = j / 8 - 5
            fh.write(f"{t:.3f},{x['y0'] if t < 0 else x['y1']},"
                     f"{first_order(t, 93, 80, x['tau'], dead):.4f},"
                     f"{first_order(min(t, total), 93, 80, tau_r):.4f}\n")


if __name__ == "__main__":
    main()
