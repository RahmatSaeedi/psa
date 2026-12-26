"""Chapter 12, the second route: a packed bed solved cell by cell (finite volumes).

It uses the component balance, the total balance and the linear driving force. It knows
nothing of the shock speed or of the shape of the front; those are what it must find.
Constant pressure and temperature. N2 enters a clean bed that is full of O2.
"""
from __future__ import annotations

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [p for p in (os.path.dirname(HERE), HERE) if p not in sys.path]
import bed_waves as b  # noqa: E402


# [start: rhs]
def rates(y, qn, qo, u_in, y_in, dz, k, d_ax, c, p, bulk, ko=1.0):
    """Time derivatives of the N2 mole fraction and of both loadings in every cell."""
    en, eo = b.loadings(y, p)
    dqn, dqo = k * (en - qn), ko * k * (eo - qo)                # linear driving force
    u = np.full(len(y) + 1, u_in)
    if bulk:                                                    # total balance
        u[1:] -= np.cumsum(b.RHO * (dqn + dqo) * dz / c)
    yl = np.concatenate(([y_in], y))                            # value at the faces
    d = np.diff(np.concatenate(([y_in], y, [y[-1]])))
    a, e = d[:-1], d[1:]
    with np.errstate(divide="ignore", invalid="ignore"):        # van Leer limiter
        yl[1:] += np.where(a * e > 0, a * e / (a + e), 0.0)
    flux = u * c * yl
    flux[1:-1] -= b.EPS * d_ax * c * np.diff(y) / dz            # dispersion
    acc = -np.diff(flux) / dz - b.RHO * dqn
    return acc / (b.EPS * c), dqn, dqo, u
# [end: rhs]


class Result:
    def __init__(self, f, t, y, u, z, snap_t, snap_q, closure):
        self.f, self.t, self.y, self.u, self.z = f, np.array(t), np.array(y), np.array(u), z
        self.snap_t, self.snap_q, self.closure = snap_t, snap_q, closure
        self.u_early = float(np.interp(0.6 * f.t_st, self.t, self.u))

    def time_of(self, y):
        i = int(np.argmax(self.y >= y))
        return float(np.interp(y, self.y[i - 1:i + 1], self.t[i - 1:i + 1]))

    def y_at(self, t):
        return float(np.interp(t, self.t, self.y))

    def mean_y(self, t):
        m = self.t <= t
        return float(np.trapezoid(self.u[m] * self.y[m], self.t[m]) / np.trapezoid(self.u[m], self.t[m]))

    def q_from_curve(self, with_flow):
        out = self.u * self.y if with_flow else self.f.u * self.y
        held = np.trapezoid(self.f.u * self.f.y_f - out, self.t) * self.f.c
        return float((held / self.f.length - b.EPS * self.f.c * self.f.y_f) / b.RHO)


def run(f, bulk=True, d_ax=0.0, cells=400, t_end=None, courant=0.4, snaps=(5, 10, 15, 20, 25),
        purge=False, ko=1.0):
    """Follow the bed described by the Front `f` until well after breakthrough.
    purge=True: the bed starts in equilibrium with the feed and is swept with O2."""
    p, dz = f.c * b.R * b.T0 / b.ATM, f.length / cells
    t_end = t_end or f.t_st + 14 / f.k
    y, qn, qo = np.zeros(cells), np.zeros(cells), np.full(cells, f.qo0)
    if purge:
        y[:], qn[:], qo[:] = f.y_f, f.qn, f.qo
    y_in = 0.0 if purge else f.y_f
    fed0 = dz * float(np.sum(b.EPS * f.c * y + b.RHO * qn))
    dt = min(courant * dz * b.EPS / f.u,                    # flow, and exchange with the zeolite
             0.8 / (f.k * (1 + b.RHO * b.slope(0.0, p) / b.EPS)))
    if d_ax:
        dt = min(dt, 0.25 * dz**2 / d_ax)
    n = int(t_end / dt) + 1
    dt = t_end / n
    args = (f.u, y_in, dz, f.k, d_ax, f.c, p, bulk, ko)
    ts, ys, us, kept_t, kept_q, fed, left = [], [], [], [], [], fed0, 0.0
    want = [s for s in snaps if s < t_end]
    for i in range(n):
        t = i * dt
        a1, n1, o1, u1 = rates(y, qn, qo, *args)
        y2 = y + dt * a1
        a2, n2, o2, u2 = rates(y2, qn + dt * n1, qo + dt * o1, *args)
        if i % 10 == 0:
            ts.append(t); ys.append(y[-1]); us.append(u1[-1])          # noqa: E702
        fed += dt * f.u * f.c * y_in
        left += dt * f.c * (u1[-1] * y[-1] + u2[-1] * y2[-1]) / 2
        y = y + dt * (a1 + a2) / 2
        qn, qo = qn + dt * (n1 + n2) / 2, qo + dt * (o1 + o2) / 2
        if want and t + dt >= want[0]:
            kept_t.append(want.pop(0)); kept_q.append(qn.copy())       # noqa: E702
    held = dz * float(np.sum(b.EPS * f.c * y + b.RHO * qn))
    z = (np.arange(cells) + 0.5) * dz
    return Result(f, ts, ys, us, z, kept_t, kept_q, (held + left - fed) / fed)
