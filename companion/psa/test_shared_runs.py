"""Can the store of finished runs return a wrong result? No simulation here."""
import shutil

import pytest

from psa import physics as ph
from psa import shared_runs as sr


@pytest.fixture
def store(tmp_path, monkeypatch):
    """`once` around a function that counts its calls, in an empty store."""
    home = tmp_path / "psa"
    home.mkdir()
    for name in sr.FILES:
        shutil.copy(f"{sr.HERE}/{name}", home)
    monkeypatch.setattr(sr, "HERE", str(home))
    monkeypatch.setattr(sr, "STORE", str(tmp_path / "store"))
    monkeypatch.delenv("PSA_NO_STORE", raising=False)
    monkeypatch.setenv("PSA_FIRST", "1")
    calls = []

    @sr.once
    def run(x, y=1):
        calls.append(x)
        return x, y

    run.freeze()
    return run, calls, home


def test_the_same_case_is_calculated_once(store):
    run, calls, _ = store
    assert run(1.0) == run(x=1.0, y=1) == (1.0, 1)
    assert len(calls) == 1
    assert run(1.0, 2) == (1.0, 2) and run(2.0) == (2.0, 1)
    assert len(calls) == 3


def test_a_changed_file_is_calculated_again(store):
    run, calls, home = store
    run(1.0)
    with open(home / "column.py", "a", encoding="utf-8") as fh:
        fh.write("# changed\n")
    run.freeze()                              # as in a new program
    run(1.0)
    assert len(calls) == 2


def test_a_replaced_part_is_never_served_or_stored(store, monkeypatch):
    run, calls, _ = store
    run(1.0)
    monkeypatch.setattr(ph, "viscosity", lambda T: 0 * T)
    run(1.0)
    run(3.0)
    monkeypatch.undo()
    assert calls == [1.0, 1.0, 3.0]


def test_a_damaged_file_is_calculated_again(store):
    run, calls, home = store
    run(1.0)
    for f in (home.parent / "store").iterdir():
        f.write_bytes(b"half a file")
    assert run(1.0) == (1.0, 1) and len(calls) == 2


def test_a_changed_constant_is_calculated_again(store, monkeypatch):
    run, calls, _ = store
    run(1.0)
    monkeypatch.setattr(ph, "DIFF", 2 * ph.DIFF)
    run.freeze()                    # a new program after constants.yml changed
    run(1.0)
    assert len(calls) == 2


def test_old_code_does_not_store_under_the_new_key(store):
    run, calls, home = store
    with open(home / "physics.py", "a", encoding="utf-8") as fh:
        fh.write("# edited while this program runs\n")
    run(1.0)                                  # old code, new file
    run.freeze()                              # a new program, new code
    run(1.0)
    assert len(calls) == 2


def test_an_array_changed_in_place_is_noticed(store):
    from psa import parameters as pa
    run, calls, _ = store
    run(1.0)
    pa.CP[:] *= 1.5
    try:
        run(1.0)
    finally:
        pa.CP[:] /= 1.5
    assert len(calls) == 2


def test_a_replaced_init_is_noticed(store, monkeypatch):
    from psa import column
    run, calls, _ = store
    run(1.0)
    monkeypatch.setattr(column.Column, "__init__", lambda *a: None)
    run(1.0)
    assert len(calls) == 2
