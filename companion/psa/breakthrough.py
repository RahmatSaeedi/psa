"""One bed: feed gas in at z = 0, gas out through a valve at z = L."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .column import Column, Port
from .parameters import AIR, LILSX, Bed


@dataclass
class Breakthrough:
    t: np.ndarray            # s
    y_out: np.ndarray        # mole fractions at the outlet, (3, times)
    flow_out: np.ndarray     # mol/(s m2)
    T_out: np.ndarray        # K
    profiles: list           # (t, z, y, q, T, P) at the wanted times
    column: Column
    moles_in: np.ndarray
    moles_out: np.ndarray
    moles_start: np.ndarray


def breakthrough(sorbent=LILSX, bed=Bed(), flow=10.0, y_feed=AIR,
                 y_start=(0.0, 1.0, 0.0), P=6e5, T=298.15, T_feed=None,
                 t_end=100.0, cells=60, dt_max=0.1, limited=True, save=()):
    """Feed `flow` mol/(s m2) from t = 0 into a bed full of `y_start` at
    the pressure P, which a large valve holds at the outlet."""
    col = Column(sorbent, bed, cells, 1, limited)
    col.fill(P, y_start, T)
    first = col.moles()
    inlet = Port(0, y=np.asarray(y_feed, float), T=T_feed or T, flow=flow)
    outlet = Port(cells - 1, P=P, y=np.asarray(y_start, float), T=T,
                  C=50 * flow / P, way=0)
    t, dt, save = 0.0, 1e-3, sorted(save)
    ts, ys, fs, Ts, profiles = [], [], [], [], []
    z = (np.arange(cells) + 0.5) * col.dz
    while t < t_end - 1e-9:
        stop = save[0] if save else t_end
        before = outlet.moles.copy()
        done, dt = col.step(min(dt, dt_max, max(stop - t, 1e-9)),
                            [inlet, outlet])
        t += done
        ts.append(t)
        ys.append(col.y[:, -1])
        fs.append(-(outlet.moles - before).sum() / done)
        Ts.append(col.T[-1])
        if save and t >= save[0] - 1e-9:
            profiles.append((t, z, col.y, col.q.copy(), col.T.copy(), col.P))
            save.pop(0)
    return Breakthrough(np.array(ts), np.array(ys).T, np.array(fs),
                        np.array(Ts), profiles, col, inlet.moles,
                        -outlet.moles, first)
