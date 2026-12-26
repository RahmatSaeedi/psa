"""Writes the printed lists of appendix I from glossary/terms-fa-en.csv. Run again whenever the glossary changes:

    python companion/app_i/glossary_i.py                  # writes appendices/I/_I-t-*.qmd
    python companion/app_i/glossary_i.py --check          # writes nothing; exit 1 if a printed list is out of date
    python companion/app_i/glossary_i.py --audit          # also writes outline/plans/glossary-audit.md
    python companion/app_i/glossary_i.py --write-csv F    # corrected copy of the glossary (list `apply` of corrections.yml)

Hand-written inputs, all in this folder: corrections.yml, symbols.yml, abbreviations.yml, dari.yml.
"""
from __future__ import annotations

import csv
import glob
import io
import os
import re
import sys
from collections import defaultdict

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
CSV = os.path.join(ROOT, "glossary", "terms-fa-en.csv")
OUT = os.path.join(ROOT, "appendices", "I")
AUDIT = os.path.join(ROOT, "outline", "plans", "glossary-audit.md")
FIELDS = ["en", "fa", "abbr", "notes", "first_chapter"]
DIGITS = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
MARK = "<!-- Written by companion/app_i/glossary_i.py; do not edit. -->\n\n"


def read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def load(name):
    return yaml.safe_load(read(os.path.join(HERE, name)))


def rows():
    out = list(csv.DictReader(io.StringIO(read(CSV))))
    for r in out:
        for k in FIELDS:
            r[k] = (r.get(k) or "").strip()
    return out


ALPHABET = "آابپتثجچحخدذرزژسشصضطظعغفقکگلمنوهی"
SAME = str.maketrans({"أ": "ا", "إ": "ا", "ؤ": "و", "ئ": "ی", "ي": "ی", "ك": "ک", "ة": "ه", "ۀ": "ه"})


# [start: order]
def fa_key(text):
    """Word by word: a space comes before every letter; ZWNJ, hamza and vowel marks do not count."""
    text = re.sub("[\u200c\u200d\u0640\u064b-\u0655\u0670\u0621]", "", text.translate(SAME)).lower()
    return [(0, 0) if c == " " else (1, ALPHABET.index(c)) if c in ALPHABET else (2, ord(c))
            for c in re.sub(r"[^\w ]", " ", text)]
# [end: order]


def en_key(text):
    return re.sub(r"[^a-z0-9 ]", " ", text.lower()).split()


def corrected(table, fixes):
    """The table with the clear corrections. An entry whose row is gone or already right does nothing."""
    out = [dict(r) for r in table]
    for f in fixes:
        for r in out:
            if r["en"].lower() == f["en"].lower():
                if f["do"] == "drop":
                    if any(k["en"].lower() == f["keep"].lower() for k in out):
                        r["en"] = ""
                elif f["do"] == "chapter":
                    r["first_chapter"] = r["first_chapter"] or str(f["new"])
                else:
                    r[f["do"]] = str(f["new"])
        out = [r for r in out if r["en"]]
    return out


def ltr(text):
    text = re.sub(r"([|\\`*_<>^~$\[\]@])", r"\\\1", text)
    return f"[{text}]{{.ltr}}"


def fa_cell(text):
    """Latin inside a Persian name goes into its own left-to-right span."""
    return re.sub(r"[A-Za-z][A-Za-z0-9/&]*", lambda m: ltr(m[0]), text)


def chapter(c):
    return c.translate(DIGITS) if c.isdigit() else ltr(c) if c else "—"


def table(head, dashes, body):
    lines = ["| " + " | ".join(head) + " |", "|" + "|".join(dashes) + "|"]
    return "\n".join(lines + ["| " + " | ".join(c for c in r) + " |" for r in body]) + "\n"


def by_letter(items, letter, title, slug, head, dashes):
    groups = defaultdict(list)
    for key, row in items:
        groups[letter(key)].append(row)
    parts = [f"### {title(k)} {{#sec-app-i-{slug}-{i:02d} .unnumbered .unlisted}}\n\n" + table(head, dashes, g)
             for i, (k, g) in enumerate(groups.items(), 1)]
    return MARK + "\n".join(parts)


def persian(table_):
    items = [(r["fa"], [fa_cell(r["fa"]), ltr(r["en"]), ltr(r["abbr"]) if r["abbr"] else "", chapter(r["first_chapter"])])
             for r in sorted(table_, key=lambda r: (fa_key(r["fa"]), en_key(r["en"])))]
    return by_letter(items, lambda t: t.translate(SAME)[0], lambda k: k, "fa",
                     ["فارسی", "انگلیسی", "کوته‌نوشت", "فصل"], [":" + "-" * 30, "-" * 34 + ":", ":" + "-" * 9 + ":", ":" + "-" * 6 + ":"])


def english(table_):
    items = [(r["en"], [ltr(r["en"]), fa_cell(r["fa"]), chapter(r["first_chapter"])])
             for r in sorted(table_, key=lambda r: en_key(r["en"]))]
    return by_letter(items, lambda t: t[0].upper(), ltr, "en",
                     ["انگلیسی", "فارسی", "فصل"], ["-" * 38 + ":", ":" + "-" * 34, ":" + "-" * 6 + ":"])


def abbreviations(table_):
    items = [(r["abbr"], r["en"], fa_cell(r["fa"]), chapter(r["first_chapter"])) for r in table_ if r["abbr"]]
    items += [(x["a"], x["en"], fa_cell(x["fa"]), "—") for x in load("abbreviations.yml")]
    items.sort(key=lambda x: (en_key(x[0]), en_key(x[1])))
    return MARK + table(["کوته‌نوشت", "انگلیسی", "فارسی", "فصل"],
                        ["-" * 10 + ":", "-" * 34 + ":", ":" + "-" * 30, ":" + "-" * 6 + ":"],
                        [[ltr(a), ltr(e), f, c] for a, e, f, c in items]) + "\n: کوته‌نوشت‌ها به ترتیب الفبای لاتین {#tbl-app-i-abbr}\n"


def symbols():
    data, parts = load("symbols.yml"), [MARK]
    for i, g in enumerate(data["groups"], 1):
        body = [[f"${r['s']}$", r["fa"], f"${r['u']}$" if r["u"] else "بدون یکا" if r["s"] != "s" and r["s"] != "u_c" else "یکای همان کمیت",
                 chapter(str(r["c"]))] for r in g["rows"]]
        parts.append(table(["نماد", "معنا", "یکا", "فصل"],
                           [":" + "-" * 10 + ":", ":" + "-" * 44, ":" + "-" * 18 + ":", ":" + "-" * 6 + ":"], body)
                     + f"\n: نمادها: {g['title']} {{#tbl-app-i-symbols-{i}}}\n\n")
    parts.append(table(["زیرنویس", "معنا"], [":" + "-" * 24 + ":", ":" + "-" * 44],
                       [[f"${r['s']}$", r["fa"]] for r in data["subscripts"]])
                 + "\n: زیرنویس‌ها، به ترتیب {#tbl-app-i-subscripts}\n\n")
    parts.append(table(["نماد", "یک معنا", "معنای دیگر"], [":" + "-" * 8 + ":", ":" + "-" * 34, ":" + "-" * 34],
                       [[f"${r['s']}$", f"{r['a']} (فصل {chapter(str(r['ca']))})", f"{r['b']} (فصل {chapter(str(r['cb']))})"]
                        for r in data["second"]])
                 + "\n: حرف‌هایی که در دو فصل دو معنا دارند {#tbl-app-i-second}\n")
    return "".join(parts)


def source(r, keys):
    if "src" not in r:
        return "«وارسی نشده»"
    return f"{keys[r['src']]['short']}، ص\u00a0{str(r['p']).translate(DIGITS)}"


def dari():
    d = load("dari.yml")
    parts = [MARK]
    for g in d["groups"]:
        body = [[fa_cell(r["ir"]), r["da"], ltr(r["en"]), source(r, d["sources"])]
                for r in sorted(g["rows"], key=lambda r: fa_key(r["ir"]))]
        parts.append(table(["فارسی ایران", "دری", "انگلیسی", "سند"],
                           [":" + "-" * 22, ":" + "-" * 22, "-" * 24 + ":", ":" + "-" * 20], body)
                     + f"\n: واژه‌های دری: {g['title']} {{#tbl-app-i-dari-{g['slug']}}}\n\n")
    return "".join(parts).rstrip("\n") + "\n"


def sources():
    body = [[s["short"], f"{s['full']} [@{s['key']}]"] for s in load("dari.yml")["sources"].values()]
    return MARK + table(["نام در جدول‌ها", "سند"], [":" + "-" * 14, ":" + "-" * 60], body) \
        + "\n: سندهای دری و نام کوتاه آن‌ها در این پیوست {#tbl-app-i-sources}\n"


def traps():
    d = load("dari.yml")
    body = [[f"**{r['w']}**", r["ir"], r["da"], source(r, d["sources"])] for r in sorted(d["traps"], key=lambda r: fa_key(r["w"]))]
    return MARK + table(["واژه", "معنای آشنا در ایران", "معنا در سند دری", "سند"],
                        [":" + "-" * 10, ":" + "-" * 26, ":" + "-" * 30, ":" + "-" * 16], body) \
        + "\n: یک واژه با دو معنا؛ پیش از خواندن سند افغانستانی، این جدول را ببینید {#tbl-app-i-traps}\n"


def counts(table_):
    d = load("dari.yml")
    pairs = [r for g in d["groups"] for r in g["rows"]] + d["traps"]
    seen = sum("src" in r for r in pairs)
    n = lambda v: str(v).translate(DIGITS)                                      # noqa: E731
    return MARK + (f"این چاپ {n(len(table_))} اصطلاح دارد. {n(sum(bool(r['abbr']) for r in table_))} اصطلاح کوته‌نوشت دارند. "
                   f"در بخش دری {n(len(pairs))} ردیف آمده است: {n(seen)} ردیف با سند خوانده‌شده و {n(len(pairs) - seen)} ردیف "
                   "«وارسی نشده».\n")


def fragments():
    t = corrected(rows(), load("corrections.yml")["apply"])
    return {"_I-t-persian.qmd": persian(t), "_I-t-english.qmd": english(t), "_I-t-abbreviations.qmd": abbreviations(t),
            "_I-t-symbols.qmd": symbols(), "_I-t-dari.qmd": dari(), "_I-t-traps.qmd": traps(), "_I-t-sources.qmd": sources(), "_I-t-counts.qmd": counts(t)}


# --- audit --------------------------------------------------------------------

def flat(text):
    return re.sub(r"[\s\u200c]+", "", text)


def automatic(table_):
    """What a program can see: the same word twice, an empty chapter, a chapter that never teaches the term."""
    fa, abbr = defaultdict(list), defaultdict(list)
    for r in table_:
        fa[flat(r["fa"])].append(r)
        if r["abbr"]:
            abbr[r["abbr"]].append(r)
    say = lambda g: "; ".join(f"{r['en']} ({r['first_chapter'] or '-'})" for r in g)       # noqa: E731
    out = [f"- same Persian «{g[0]['fa']}»: {say(g)}" for g in fa.values() if len(g) > 1]
    out += [f"- same abbreviation {a}: {say(g)}" for a, g in abbr.items() if len(g) > 1]
    out += [f"- no chapter: {r['en']} «{r['fa']}»" for r in table_ if not r["first_chapter"]]
    text = {}
    for r in table_:
        c = r["first_chapter"]
        if not c:
            continue
        if c not in text:
            folder = os.path.join(ROOT, "chapters", c.zfill(2)) if c.isdigit() else os.path.join(ROOT, "appendices", c)
            files = glob.glob(os.path.join(folder, "*.qmd")) + glob.glob(folder + "-*.qmd")
            bold = re.findall(r"\*\*([^*\n]{2,90})\*\*", "\n".join(read(f) for f in files))
            text[c] = [flat(re.sub(r"\[[^\]]*\]\{\.ltr\}", "", b)) for b in bold]
        if not any(flat(r["fa"]) in b for b in text[c]):
            out.append(f"- never bold in chapter {c}: {r['en']} «{r['fa']}»")
    return out or ["- nothing"]


def audit():
    raw, fix = rows(), load("corrections.yml")
    lines = ["# Audit of glossary/terms-fa-en.csv", "",
             "Written by `python companion/app_i/glossary_i.py --audit`; the proposals are typed in `companion/app_i/corrections.yml`.",
             f"All {len(raw)} rows were read by a person or an agent once, on 2026-12-25; rows added later were seen only by the program.", "",
             "## A. Clear corrections (appendix I is already printed with them)", "",
             "Apply: `python companion/app_i/glossary_i.py --write-csv FILE`, compare, replace the glossary, then change the",
             "chapters in the last column. State `open` means that the glossary still has the old row.", "",
             "| State | Row | Now | Do | Why | Chapters that must follow |", "|---|---|---|---|---|---|"]
    by = {r["en"].lower(): r for r in raw}
    for f in fix["apply"]:
        r = by.get(f["en"].lower())
        now = f"«{r['fa']}», {r['first_chapter'] or 'no chapter'}" if r else "-"
        what = {"drop": f"delete; stays: {f.get('keep')}", "chapter": f"first_chapter {f.get('new')}",
                "fa": f"Persian «{f.get('new')}»", "en": f"English: {f.get('new')}"}[f["do"]]
        done = r is None or (f["do"] == "chapter" and r["first_chapter"]) or (f["do"] == "fa" and r["fa"] == f["new"])
        lines.append(f"| {'done' if done else 'open'} | {f['en']} | {now} | {what} | {f['why']} | {f.get('follow', '')} |")
    lines += ["", "## B. The coordinator decides (nothing changed in print)", "", "| Rows | Problem | Proposal |", "|---|---|---|"]
    lines += [f"| {d['rows']} | {d['problem']} | {d['proposal']} |" for d in fix["decide"]]
    lines += ["", "## C. Found by the program after the corrections of A", "",
              "A term that is never bold in its chapter is either not taught there or printed in another form: look, then decide.", ""]
    return "\n".join(lines + automatic(corrected(raw, fix["apply"]))) + "\n"


def write(path, text):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    args = sys.argv[1:]
    if "--write-csv" in args:
        buf = io.StringIO()
        w = csv.DictWriter(buf, FIELDS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(corrected(rows(), load("corrections.yml")["apply"]))
        return write(args[args.index("--write-csv") + 1], buf.getvalue())
    stale = []
    for name, text in fragments().items():
        path = os.path.join(OUT, name)
        if not os.path.exists(path) or read(path) != text:
            stale.append(name)
            if "--check" not in args:
                write(path, text)
    if "--audit" in args:
        write(AUDIT, audit())
        print("audit:", AUDIT)
    if "--check" in args:
        print("out of date: " + ", ".join(stale) if stale else "appendix I is current")
        return 1 if stale else 0
    print(f"{len(rows())} rows of the glossary; written: {', '.join(stale) or 'nothing new'}")


if __name__ == "__main__":
    sys.exit(main())
