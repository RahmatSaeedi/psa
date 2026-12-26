"""Collect the numbers of the running project and publish them.

    python companion/design/publish.py

Every module in MODULES that exists has records() -> {key: record} with
the six fields of bookdata. The merged set goes to
companion/design/expected/handover.json, where a chapter reads it by name
with bookdata.read, and README.md is written again.

For the README a module may also have
    chapter(key) -> number of the owner chapter  (default: OWNER below)
and the note of a computed record begins with its formula. The reasons
at the end of the README are in notes.md, with {key} for a value.
"""
from __future__ import annotations

import importlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import bookdata  # noqa: E402

MODULES = ("demand", "outdoor", "rules", "process", "equipment", "hospital",
           "vessel", "cost")
OWNER = {"demand": 20, "outdoor": 21, "rules": 21, "process": 22,
         "equipment": 24, "hospital": 30, "vessel": 31, "cost": 43}

HEAD = """# Numbers of the running project

Written by `companion/design/publish.py`; do not edit here.
Read a value by its key with `bookdata.read` (chapter "design").
The plant is a textbook example: nothing here is approved or ready for
patients. `assumed` = chosen for teaching. Nm3: dry, 0 C, 101.325 kPa.
Pressures of the process are absolute.
"""


def existing(folder=HERE):
    return [m for m in MODULES
            if os.path.exists(os.path.join(folder, m + ".py"))]


def merge(parts):
    """{module: records} -> one dictionary; a key found twice is an error."""
    out, home = {}, {}
    for module, records in parts.items():
        for key, record in records.items():
            if key in out:
                raise ValueError(f"key '{key}' is in {home[key]} and in "
                                 f"{module}")
            out[key], home[key] = record, module
    return out


def cell(value):
    """A value as text for the table (a list is only counted)."""
    if isinstance(value, (list, tuple)):
        return f"{len(value)} values"
    return f"{value:.10g}" if isinstance(value, float) else str(value)


def readme(parts, chapters):
    lines = [HEAD]
    for module, records in parts.items():
        lines += [f"## `{module}.py`", "",
                  "| Key | Value | Unit | Formula or meaning | Tag "
                  "| Chapter |", "|---|---|---|---|---|---|"]
        for key, r in records.items():
            note = r["note"].replace("|", "/")
            lines.append(f"| `{key}` | {cell(r['value'])} | "
                         f"{r['unit'] or '-'} | {note} | {r['tag']} | "
                         f"{chapters[key]} |")
        lines.append("")
    return "\n".join(lines)


def notes(merged):
    """notes.md with every {key} replaced by its published value; a key
    that does not exist is an error."""
    with open(os.path.join(HERE, "notes.md"), encoding="utf-8") as fh:
        return fh.read().format(**{k: cell(r["value"])
                                   for k, r in merged.items()})


def main():
    loaded = {m: importlib.import_module("design." + m) for m in existing()}
    parts = {m: mod.records() for m, mod in loaded.items()}
    merged = merge(parts)
    chapters = {}
    for m, mod in loaded.items():
        owner = getattr(mod, "chapter", lambda key, n=OWNER[m]: n)
        chapters.update({key: owner(key) for key in parts[m]})
    bookdata.publish("design", merged)
    with open(os.path.join(HERE, "README.md"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write(readme(parts, chapters) + "\n" + notes(merged))
    print(f"{len(merged)} numbers from {', '.join(parts)}")


if __name__ == "__main__":
    main()
