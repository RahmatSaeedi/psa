"""Many programs of the book use the simulator, often for the same case.

`once` keeps each finished result in the temporary folder. The key holds
the text of the four program files, the constants they read and every
argument, so a changed equation or number is always calculated again.
A program that replaces a
part of the simulator (a fault study) is never served from the store.
At most PLACES simulations run at one time.
Set PSA_NO_STORE=1 to calculate everything anew.
"""
from __future__ import annotations

import contextlib
import functools
import hashlib
import inspect
import os
import pickle
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STORE = os.path.join(tempfile.gettempdir(), "psa-runs")
PLACES = 20
FILES = ("column.py", "cycle.py", "physics.py", "parameters.py",
         "start.npz")
# _constants() on 2026-12-25; other values get a key of their own
USUAL = ("24c61beed722968d3d17a3a0dc2b6295"
         "c71e3b887886b6e903238bda3dab5e81")
TOOLS = os.path.join(HERE, "..", "..", "tools")


def _source():
    h = hashlib.sha256()
    for name in FILES:
        path = os.path.join(HERE, name)
        if os.path.exists(path):
            with open(path, "rb") as fh:
                h.update(fh.read())
    return h.digest()


def _parts():
    """Every function, class member and constant the simulator uses."""
    out = {}
    for name in ("column", "cycle", "physics", "parameters"):
        mod = sys.modules.get(f"{__package__}.{name}")
        for key, val in vars(mod).items() if mod else ():
            if key.startswith("__"):
                continue
            out[name, key] = (val.tobytes() if isinstance(val, np.ndarray)
                              else val)
            if inspect.isclass(val):
                out.update({(name, key, k): v
                            for k, v in vars(val).items()
                            if not k.startswith("__")
                            or inspect.isfunction(v)})
    return out


def _constants():
    """Numbers that the modules read from data/constants.yml at import."""
    p, f = (sys.modules[f"{__package__}.{m}"]
            for m in ("parameters", "physics"))
    rows = [p.R, *p.CP, *p.MOLAR_MASS, *p.AIR, f.MU, f.DIFF]
    text = " ".join(repr(float(x)) for x in rows)
    return hashlib.sha256(text.encode()).hexdigest()


def _same(a, b):
    return a.keys() == b.keys() and all(
        a[k] == b[k] if isinstance(a[k], bytes) else a[k] is b[k]
        for k in a)


@contextlib.contextmanager
def _place():
    if not os.path.exists(os.path.join(TOOLS, "slots.py")) \
            or os.environ.get("PSA_FIRST"):
        yield
        return
    if TOOLS not in sys.path:
        sys.path.append(TOOLS)
    import slots
    with slots.slot("simulation", PLACES, 7200):
        yield


def once(function):
    first = {}

    @functools.wraps(function)
    def run(*args, **kw):
        plain = (not os.environ.get("PSA_NO_STORE")
                 and _same(first["parts"], _parts())
                 and first["source"] == _source()
                 and not kw.get("verbose"))
        path = None
        if plain:
            with contextlib.suppress(Exception):
                bound = inspect.signature(function).bind(*args, **kw)
                bound.apply_defaults()
                key = hashlib.sha256(
                    first["source"] + first["constants"] + pickle.dumps(
                        sorted(bound.arguments.items()))).hexdigest()
                path = os.path.join(STORE, key[:32] + ".pkl")
        if path and os.path.exists(path):
            with contextlib.suppress(Exception):
                with open(path, "rb") as fh:
                    return pickle.load(fh)
        with _place():
            result = function(*args, **kw)
        if path and first["source"] == _source():
            with contextlib.suppress(Exception):
                os.makedirs(STORE, exist_ok=True)
                tmp = f"{path}.{os.getpid()}"
                with open(tmp, "wb") as fh:
                    pickle.dump(result, fh)
                os.replace(tmp, path)
        return result

    def freeze():
        """Remember the simulator as it was imported."""
        now = _constants()
        first.update(parts=_parts(), source=_source(),
                     constants=b"" if now == USUAL else now.encode())

    run.freeze = freeze
    return run
