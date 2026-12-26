#!/usr/bin/env python3
"""Every check for ONE chapter, so that other writers' unfinished chapters do not disturb it.

    python tools/check_chapter.py 6        # chapter 6
    python tools/check_chapter.py G        # appendix G (lint and printed page only)
"""
from __future__ import annotations

import glob
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import booklib
from check_book import run

T = os.path.join(booklib.ROOT, "tools")


def main():
    booklib.utf8_console()
    key = sys.argv[1]
    num = key.isdigit()
    tag = f"ch{int(key):02d}" if num else key
    py = lambda s, *a: [sys.executable, os.path.join(T, s), *a]          # noqa: E731
    jobs = [("lint_chapter", py("lint_chapter.py", *([key] if num else [])))]
    if num:
        jobs += [(n, py(n + ".py", str(int(key)))) for n in
                 ("check_coverage", "check_terms", "check_readability", "check_claims", "check_numbers")]
        jobs += [("check_handover", py("check_handover.py")), ("check_ledger", py("check_ledger.py")),
                 ("check_figures", py("check_figures.py", tag))]
        if glob.glob(os.path.join(booklib.ROOT, "companion", tag, "test_*.py")):
            jobs.append(("pytest", [sys.executable, "-m", "pytest", "-q", "-x", f"companion/{tag}"]))
    pdf = os.path.join(booklib.ROOT, "_drafts", tag + ".pdf")
    if os.path.exists(pdf):
        jobs.append(("check_overflow", py("check_overflow.py", pdf, "--block", "83,529")))
        log = pdf[:-4] + ".log"
        if os.path.exists(log):
            jobs.append(("check_glyphs", py("check_glyphs.py", log)))
        home, n = ("chapters", tag[2:]) if num else ("appendices", key)
        fig = tag if num else f"app-{key.lower()}"
        old = [os.path.relpath(f, booklib.ROOT)
               for pat in (f"{home}/{n}/*.qmd", f"{home}/{n}-*.qmd", f"diagrams/{fig}-*.pdf")
               for f in glob.glob(os.path.join(booklib.ROOT, pat)) if os.path.getmtime(f) > os.path.getmtime(pdf)]
    else:
        print(f"NOTE  no _drafts/{tag}.pdf yet")
        old = []
    whole = {"check_handover", "check_ledger"} | (set() if num else {"lint_chapter"})
    mine = (tag, f"chapters/{tag[2:]}", f"chapters\\{tag[2:]}") if num else (f"appendices/{key}", f"appendices\\{key}")
    bad = 0
    if old:            # a render that failed leaves the PDF of an earlier text: the page checks would pass on it
        bad = 1
        print(f"FAIL  old PDF: newer than _drafts/{tag}.pdf are {', '.join(old[:6])}; render again")
    with ThreadPoolExecutor(6) as pool:
        for (name, _), (code, out) in zip(jobs, pool.map(run, [c for _, c in jobs])):
            lines = out.splitlines()
            if name in whole:
                lines = [s for s in lines if "ERROR" in s and any(m in s for m in mine)]
                code = 1 if lines else 0
            print(f"{'FAIL' if code else ' ok '}  {name}")
            print("\n".join("      " + s for s in lines[-60:]))
            bad += bool(code) and name != "check_numbers"
    print(f"\ncheck_chapter {key}: {len(jobs)} checks, {bad} failed")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
