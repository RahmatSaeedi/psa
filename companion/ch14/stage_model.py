"""Chapter 14: equilibrium-stage model of the four-step (Skarstrom) cycle.

A bed is a row of N well-mixed stages. In each stage gas and zeolite are in
equilibrium; the pressure is the same in all stages and is prescribed; T is constant.
Two species: nitrogen (mole fraction y) and light gas, which is oxygen with argon.
All amounts are per kg of adsorbent in one bed: mol/kg. Pressures in bar (absolute).
Every array has the shape (cases, stages), so many cycles are solved at once.
"""
from __future__ import annotations

import os
import sys
from dataclasses import dataclass

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
from bookdata import constant  # noqa: E402

R = constant("gas_constant")
T0 = 296.15                         # K, 23 C as in chapter 9
YN = constant("air_nitrogen")
YO, YAR = constant("air_oxygen"), constant("air_argon")
O2_IN_LIGHT = YO / (YO + YAR)       # argon stays with oxygen (chapter 4)
AIR_N = YN / (YN + YO + YAR)        # nitrogen in N2 + O2 + Ar


@dataclass
class Langmuir:
    """Extended Langmuir of chapter 9 and the gas in the voids."""
    qmax: float
    b_n: float                      # 1/bar
    b_o: float
    void: float                     # mol/(kg bar): total void volume per kg / (R T)

    def hold(self, y, P):
        """Moles of all gas and of nitrogen held per kg, voids and surface."""
        x, z = self.b_n * P * y, self.b_o * P * (1 - y)
        s = 1 + x + z
        return self.void * P + self.qmax * (x + z) / s, self.void * P * y + self.qmax * x / s

    def slopes(self, y, P):
        """Derivatives of hold(): h_y, h_P, g_y, g_P."""
        x, z = self.b_n * P * y, self.b_o * P * (1 - y)
        s, sy = 1 + x + z, P * (self.b_n - self.b_o)
        k = self.qmax / s**2
        return (k * sy, self.void + k * (x + z) / P,
                self.void * P + k * (self.b_n * P * s - x * sy), self.void * y + k * self.b_n * y)


@dataclass
class Linear:
    """Two independent straight isotherms: the case with an exact solution.
    a_n, a_o: moles held per kg and per bar of partial pressure, voids included."""
    a_n: float
    a_o: float

    def hold(self, y, P):
        return P * (self.a_n * y + self.a_o * (1 - y)), P * self.a_n * y

    def slopes(self, y, P):
        one = np.ones_like(y)
        return (P * (self.a_n - self.a_o) * one, self.a_n * y + self.a_o * (1 - y),
                P * self.a_n * one, self.a_n * y)


def lilsx(T=T0):
    """The LiLSX granules of chapter 9 with the voids of the bed of Sun et al. 2023."""
    eb, ep, rho = (constant(k) for k in ("lilsx_bed_void", "lilsx_pellet_void", "lilsx_bed_density"))
    b = {g: constant(f"lilsx_{g}_b0") * 100 * np.exp(constant(f"lilsx_{g}_heat") / (R * T)) for g in ("n2", "o2")}
    return Langmuir(constant("lilsx_saturation"), b["n2"], b["o2"],
                    (eb + (1 - eb) * ep) / rho * 1e5 / (R * T))


# [start: stage]
def rates(iso, y, P, y_in, n_in, dP):
    """dy and the flow leaving each stage when gas passes stage 0, 1, 2 ...
    n_in enters stage 0 (None: the LAST stage is closed); dP is the pressure change."""
    N = y.shape[1]
    hy, hP, gy, gP = iso.slopes(y, P)
    up = np.concatenate([y_in, y[:, :-1]], axis=1)      # gas that enters a stage
    D = gy - y * hy
    a = 1 - hy * (up - y) / D                           # n_out = a n_in + b
    b = dP / N * (hy * (gP - y * hP) / D - hP)
    A = np.cumprod(a, axis=1)
    S = np.cumsum(b / A, axis=1)
    if n_in is None:
        n_in = -S[:, -1:]
    out = A * (n_in + S)
    into = np.concatenate([n_in, out[:, :-1]], axis=1)
    dy = (into * (up - y) - dP / N * (gP - y * hP)) / D * N
    return dy, n_in, out
# [end: stage]


def march(iso, y, P0, P1, y_in, n_in, steps, back=False):
    """One step of the cycle in `steps` equal parts (Heun). back=True: the gas moves from
    the product end to the feed end. Returns y, moles in, moles out, nitrogen in, nitrogen out."""
    if back:
        y = y[:, ::-1]
    part = (np.arange(steps + 1) / steps)[:, None, None]
    ladder = P0 * (P1 / P0) ** part                 # small steps at low pressure
    n_in = None if n_in is None else n_in / steps
    tot = np.zeros((4, y.shape[0], 1))
    for P, Pn in zip(ladder, ladder[1:]):
        dP = Pn - P
        d1, i1, o1 = rates(iso, y, P, y_in, n_in, dP)
        y2 = np.clip(y + d1, 0, 1)
        d2, i2, o2 = rates(iso, y2, Pn, y_in, n_in, dP)
        o1, o2 = o1[:, -1:], o2[:, -1:]
        tot += np.stack([(i1 + i2) / 2, (o1 + o2) / 2, (i1 + i2) / 2 * y_in,
                         (o1 * y[:, -1:] + o2 * y2[:, -1:]) / 2])
        y = np.clip(y + (d1 + d2) / 2, 0, 1)
    return (y[:, ::-1] if back else y), *tot


def produce(iso, y, feed, PH, PL, tank=None, fine=1.0):
    """Pressurise from PL to PH (with air, or with product of composition `tank`), then adsorb.
    Returns the states after both steps and the amounts."""
    air = np.full_like(feed, AIR_N)
    N = y.shape[1]                                   # enough parts for a stable sum
    swing, ads = int(8 * N * fine), max(10, int(4 * N * fine * feed.max()))
    gas = air if tank is None else tank
    s1, fill, _, _, _ = march(iso, y, PL, PH, gas, None, swing, back=tank is not None)
    s2, i2, e, _, ne = march(iso, s1, PH, PH, air, feed, ads)
    return s1, s2, fill, i2, e, ne / e


def regenerate(iso, y, tank, purge, PH, PL, fine=1.0):
    """Blow down from PH to PL and purge with `purge` mol/kg of composition `tank`."""
    N = y.shape[1]
    swing, rinse = int(8 * N * fine), max(10, int(16 * N * fine * purge.max()))
    s3, _, bd, _, nbd = march(iso, y, PH, PL, tank, np.zeros_like(tank), swing, back=True)
    s4, i4, w, _, nw = march(iso, s3, PL, PL, tank, purge, rinse, back=True)
    return s3, s4, bd, nbd, i4, w, nw


def cycle(iso, y, tank, feed, purge, PH, PL, fine=1.0, product_fill=False, keep=None, same=False):
    """Pressurise, adsorb, blow down, purge. `tank` = nitrogen fraction of the stored product.
    `feed` = air sent through at PH, `purge` = product returned, mol/kg. The purge has the
    composition `tank`, or with same=True that of the effluent of this very cycle."""
    s1, s2, fill, i2, e, ye = produce(iso, y, feed, PH, PL, tank if product_fill else None, fine)
    s3, y, bd, nbd, i4, w, nw = regenerate(iso, s2, ye if same else tank, purge, PH, PL, fine)
    zero = np.zeros_like(tank)
    press_air, press_prod = (zero, fill) if product_fill else (fill, zero)
    if keep is not None:
        keep[:] = [s1, s2, s3, y]
    return y, dict(air=press_air + i2, press_product=press_prod, press_air=press_air, effluent=e,
                   blowdown=bd, purge=i4, waste=bd + w, y_eff=ye, y_blow=nbd / bd, y_waste=(nbd + nw) / (bd + w))


def pair(iso, feed, purge, PH, PL, N=30, cycles=60, start="light", fine=1.0):
    """Two beds half a cycle apart. In every half cycle one bed is filled and makes product, and
    this product purges the other bed. Both beds start with the same gas. Returns one record per
    cycle of the first bed: oxygen purity and the state after its purge."""
    feed, purge, PH, PL = (np.array([[float(x)]]) for x in (feed, purge, PH, PL))
    first = np.full((1, N), 0.0 if start == "light" else AIR_N)
    ready, used, log = first, first, []              # ready: at PL; used: at PH, before blowdown
    for half in range(2 * cycles):
        _, full, _, _, _, ye = produce(iso, ready, feed, PH, PL, None, fine)
        clean = regenerate(iso, used, ye, purge, PH, PL, fine)[1]
        if half % 2 == 0:
            log.append({"purity": O2_IN_LIGHT * (1 - ye)})
        else:
            log[-1]["y"] = clean
        ready, used = clean, full
    return log


def summary(r):
    """Net product, oxygen purity, recovery of one bed in one cycle."""
    net = r["effluent"] - r["purge"] - r["press_product"]
    light = 1 - r["y_eff"]
    return dict(net=net, purity=O2_IN_LIGHT * light, recovery=net * light / (r["air"] * (1 - AIR_N)),
                o2=net * light * O2_IN_LIGHT)


def run(iso, feed, purge, PH, PL, N=30, cycles=60, start="light", history=False, tol=1e-6,
        target=None, net=None, **kw):
    """Repeat the cycle until nothing changes. start: 'light' (no nitrogen) or 'air'.
    With target (an oxygen purity) `feed` is only a first guess: after each cycle it is
    raised a little if the product is too pure and lowered if it is not pure enough.
    With net (mol/kg) the feed is changed until the net product has that size."""
    feed, purge, PH, PL = (a[:, None] for a in np.broadcast_arrays(
        *(np.atleast_1d(np.asarray(x, float)) for x in (feed, purge, PH, PL))))
    y = np.full((len(feed), N), 0.0 if start == "light" else AIR_N)
    tank = np.zeros_like(feed) if start == "light" else np.full_like(feed, AIR_N)
    log = []
    r, change = {}, 1.0
    for k in range(cycles):
        new, r = cycle(iso, y, tank, feed, purge, PH, PL, **kw)
        change = np.abs(new - y).max()
        y, tank = new, r["y_eff"]
        if target is not None:
            want = 1 - target / O2_IN_LIGHT
            factor = np.clip((want / np.maximum(tank, 1e-9)) ** 0.06, 0.9, 1.1)
            change, feed = max(change, np.abs(factor - 1).max()), feed * factor
        if net is not None:
            miss = net - summary(r)["net"]
            change, feed = max(change, np.abs(miss).max()), np.maximum(feed + 0.3 * miss, 1e-3)
        if history:
            log.append({**summary(r), "y": y.copy()})
        elif change < tol:
            break
    r.update(summary(r), y=y, feed=feed, cycles=k + 1, change=change)
    return (r, log) if history else r
