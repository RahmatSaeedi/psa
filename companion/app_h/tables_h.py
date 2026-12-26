"""Writes the printed tables of appendix H. Run again whenever a constant, a design value or a
ledger entry has changed, and once at the end of the book:

    python companion/app_h/tables_h.py          # writes appendices/H/_H-t-*.qmd and expected/index.csv
    python companion/app_h/tables_h.py --check  # writes nothing; exit 1 if a printed table is out of date

Values of the constants and design tables come from data/constants.yml and companion/design/. The Persian
texts of the ledger tables are typed in ledger_fa.yml; numbers_not_in_ledger() lists every number of such a
text that its entry in outline/ledger.yml does not contain (a changed number there shows up here).
"""
from __future__ import annotations

import csv
import importlib.util
import io
import json
import os
import re
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from bookdata import load_constants  # noqa: E402

FA = str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")
UNITS = {"C": r"{}^\circ\mathrm{C}", "F": r"{}^\circ\mathrm{F}", "1/C": r"\ {}^\circ\mathrm{C}^{-1}",
         "1/C2": r"\ {}^\circ\mathrm{C}^{-2}", "HV10": r"\mathrm{HV\,10}", "MPa sqrt(m)": r"\mathrm{MPa}\sqrt{\mathrm m}", "h/year": r"\mathrm{h/yr}", "um": r"\mathrm{\mu m}",
         "MWh/year": r"\mathrm{MWh/yr}", "kg/year": r"\mathrm{kg/yr}", "USD/year": r"\mathrm{USD/yr}", "Nm3/year": r"\mathrm{Nm^3/yr}", "% O2": r"\%\,\mathrm{O_2}", "% h": r"\%\,\mathrm{h}", "a": r"\mathrm{yr}",
         "1e-6 cm3/mol": r"\times10^{-6}\ \mathrm{cm^3/mol}", "USD/(Nm3/h)": r"\mathrm{USD/(Nm^3/h)}",
         "m/kg^(1/3)": r"\mathrm{m/kg^{1/3}}", "ohm mm2/m": r"\mathrm{\Omega\,mm^2/m}",
         "atm cm2/(s K^s)": r"\mathrm{atm\,cm^2/(s\,K}^{s}\mathrm{)}", "dBA": r"\mathrm{dB(A)}", "year": r"\mathrm{yr}",
         "1/year": r"\mathrm{yr^{-1}}", "kg/(t/d)": r"\mathrm{kg/(t/d)}"}


WIDE = {"atm cm2/(s K^s)"}          # too wide for the column of values: printed with the name of the quantity


def read(*parts):
    with open(os.path.join(ROOT, *parts), encoding="utf-8") as fh:
        return fh.read()


def fa(x):
    return str(x).translate(FA).replace(".", "٫")


def number(v):
    """All digits of the data file; powers of ten outside 0.001 to 1000000."""
    s = f"{float(v):.12g}"
    if v and not 1e-3 <= abs(v) < 1e6:
        m, e = f"{float(v):.11e}".split("e")
        s = rf"{float(m):.12g}\times10^{{{int(e)}}}"
    return s


def unit(u):
    if u in UNITS:
        return UNITS[u]
    if u.startswith("1/"):
        return rf"\mathrm{{{u[2:]}^{{-1}}}}"
    u = re.sub(r"\^([\d.]+)", r"^{\1}", u)
    u = re.sub(r"([A-Za-z])(\d)", r"\1^\2", u).replace(" ", r"\,").replace("%", r"\%")
    return rf"\mathrm{{{u}}}"


def value(rec, loads=None):
    if loads and rec["note"].startswith("rows: name, electric input"):
        return "؛ ".join(f"{loads.get(row[0]) or ltr(row[0])} {fa(row[1])}" for row in rec["value"])
    if not isinstance(rec["value"], (int, float)):
        v = rec["value"]
        if isinstance(v, list) and v and isinstance(v[0], list):      # a small table: name and first number
            v = "; ".join(f"{row[0]} {row[1]}" for row in v)
        return ltr(v)
    u = unit(rec["unit"]) if rec["unit"] and rec["unit"] not in WIDE else ""
    gap = "" if not u or u.startswith((r"\times", r"{}^\circ", r"\ ")) else r"\ "
    return f"${number(rec['value'])}{gap}{u}$"


def ltr(s):
    """English text that has no Persian row yet; characters with a meaning in Markdown are taken out."""
    return "[" + re.sub(r"[|\[\]{}$*_^<>@`\\]", " ", str(s)).strip() + "]{.ltr}"


def bib_keys():
    return set(re.findall(r"^@\w+\{([^,\s]+)", read("references.bib"), re.M))


LOCATORS = [(r"[Tt]ables? ([A-Z]?[-.]?\w+(?:\.\w+)*)", "جدول"), (r"(?:Appendix) ([A-Z][.\w]*)", "پیوست"),
            (r"\bpp?\. ([\dA-Z][\w-]*)", "ص"), (r"\bpage (\d+)", "ص"), (r"\beq\.? (\w+)", "رابطه"),
            (r"\bpar\. ([\d.]*\d)", "بند"), (r"\bpoints? (\d+)", "بند"), (r"\bsection ([\d.]*\d)", "بخش")]


def locator(source):
    out, seen = [], set()
    for pattern, word in LOCATORS:
        m = re.search(pattern, source)
        if not m or word in seen or m[1] in ("of", "after", "text"):
            continue
        seen.add(word)
        out.append(f"{word} " + (fa(m[1]) if re.fullmatch(r"[\d.]+", m[1]) else ltr(m[1])))
    return "، ".join(out)


def origin(rec, keys):
    src = rec["source"]
    if rec["tag"] == "computed":
        return "حساب‌شده"
    if rec["tag"] == "assumed":
        return "فرض؛ به یاد آورده" if re.search(r"recall|memory", src + rec["note"]) else "فرض"
    cited = [k for k in re.findall(r"[A-Za-z][\w-]+", src) if k in keys]
    if not cited:
        return ltr(src)
    where = locator(src)
    return (where + " " if where else "") + "[" + "; ".join("@" + k for k in dict.fromkeys(cited)) + "]"


def design_values():
    """Typical values of rules.py and, once the design program has run, its published values."""
    spec = importlib.util.spec_from_file_location("app_h_design_rules", os.path.join(ROOT, "companion", "design", "rules.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rules = mod.records()
    path = os.path.join(ROOT, "companion", "design", "expected", "handover.json")
    own = json.loads(read(path)) if os.path.exists(path) else {}
    return rules, {k: r for k, r in own.items() if k not in rules}


HEAD = ("| ردیف | کمیت | مقدار | منشأ |\n"
        "|:-----:|-----------------------------------|:------------------------------|------------------------------:|\n")


def grouped(records, names, warn, keys, start, slug, index, loads=None):
    """One table per group. Returns the text, the next row number and the keys without a Persian name."""
    left, out, n = dict(records), [], start
    todo = [(t, list(g.items())) for t, g in names.items()]
    named = {k for _, g in todo for k, _ in g}
    rest = [k for k in records if k not in named]
    if rest:
        todo.append(("مقدارهای دیگر، با شرح انگلیسی پرونده داده", [(k, None) for k in rest]))
    for i, (title, group) in enumerate(todo, 1):
        rows = []
        for key, name in group:
            rec = left.pop(key, None)
            if rec is None:                       # a name whose key has left the data file
                continue
            text = (name.translate(FA) if name and not re.search("[A-Za-z]", name) else latin(name)) if name else ltr(rec["note"])
            if rec["unit"] in WIDE:
                text += f"؛ یکا: ${unit(rec['unit'])}$"
            if key in warn:
                text += f". **{warn[key]}**"
            rows.append(f"| {fa(n)} | {text} | {value(rec, loads)} | {origin(rec, keys)} |")
            index.append((n, slug, key, rec["value"], rec["unit"], rec["tag"], rec["source"], rec["retrieved"]))
            n += 1
        if rows:
            out.append(HEAD + "\n".join(rows) + f"\n\n: {title} {{#tbl-app-h-{slug}-{i}}}\n")
    return "\n".join(out), n, rest


def latin(text):
    """Latin words of a Persian text go into LTR spans."""
    return re.sub(r"(?<![\d.])\d+-\d+|(?:(?<![\d.])\d+)?[A-Za-z][A-Za-z0-9+.,/-]*(?: (?=[A-Z0-9])[A-Z0-9][A-Za-z0-9+./-]*)*", lambda m: f"[{m.group().rstrip('.,')}]{{.ltr}}"
                  + m.group()[len(m.group().rstrip('.,')):], text)


def ledger(kind, title, slug, fa_text):
    rows, missing = [], []
    for e in yaml.safe_load(read("outline", "ledger.yml"))["entries"]:
        if e["id"][0] != kind:
            continue
        text = fa_text.get(e["id"])
        if not text:
            missing.append(e["id"])
        chapter = str(e["chapter"])
        chapter = fa(chapter) if chapter.isdigit() else ltr(chapter)
        rows.append(f"| [{e['id']}]{{.ltr}} | {chapter} | {latin(text) if text else ltr(e['text'])} |")
    head = ("| شناسه | فصل یا پیوست | متن کوتاه |\n"
            "|:----------:|:----------:|------------------------------------------------------------|\n")
    return head + "\n".join(rows) + f"\n\n: {title} {{#tbl-app-h-{slug}}}\n", missing


# Numbers of a Persian text that the English entry gives in another form: checked by hand.
SAME = {"A-063": {25}, "A-069": {9, 30}, "A-105": {43}, "A-200": {60}, "U-070": {7}}
# 0.25; 303 K; 7+33+3 s; the sum of the steps; oxygen_tank_volume of the design, which closed the question


def numbers_not_in_ledger(entries, fa_text):
    def found(s):
        s = re.sub(r"\b[ADU]-\d+", "", s).translate(str.maketrans("۰۱۲۳۴۵۶۷۸۹٫", "0123456789."))
        return {float(x) for x in re.findall(r"\d+(?:\.\d+)?", re.sub(r"(?<=\d)[ ,٬](?=\d{3}\b)", "", s))}
    out = {}
    for e in entries:
        own = {float(e["chapter"])} if str(e["chapter"]).isdigit() else set()
        text = fa_text.get(e["id"]) or ""
        bad = found(text) - found(e["text"]) - own - SAME.get(e["id"], set())
        if bad:
            out[e["id"]] = sorted(bad)
    return out


def counts(constants, rules, own):
    label = {"data": "پایگاه داده یا اندازه‌گیری", "document": "سند خوانده‌شده", "assumed": "فرض", "computed": "حساب‌شده"}
    recs = list(constants.values()) + list(rules.values()) + list(own.values())
    rows = [f"| {fa_name} | [{tag}]{{.ltr}} | {fa(sum(r['tag'] == tag for r in recs))} |" for tag, fa_name in label.items()]
    bib = re.split(r"(?m)^(?=@\w+\{)", read("references.bib"))[1:]
    doi = sum(bool(re.search(r"(?mi)^\s*doi\s*=|doi\.org/", b)) for b in bib)
    url = sum(bool(re.search(r"(?mi)^\s*url\s*=", b)) and not re.search(r"(?mi)^\s*doi\s*=|doi\.org/", b) for b in bib)
    a = ("| نوع منشأ | برچسب در پرونده داده | تعداد ردیف |\n|----------------------|----------------------|:------------:|\n"
         + "\n".join(rows) + f"\n| **همه** | | {fa(len(recs))} |\n\n: ردیف‌های جدول‌های این پیوست به تفکیک منشأ {{#tbl-app-h-counts}}\n")
    b = ("| منبع‌های کتاب | تعداد |\n|----------------------------------------|:------------:|\n"
         f"| همه منبع‌ها | {fa(len(bib))} |\n| با شناسه پایدار [DOI]{{.ltr}} | {fa(doi)} |\n"
         f"| فقط با نشانی وب | {fa(url)} |\n| بدون شناسه پایدار و بدون نشانی وب | {fa(len(bib) - doi - url)} |\n\n: منبع‌های کتاب و نشانی آن‌ها {{#tbl-app-h-bib}}\n")
    return a, b


def build():
    names = yaml.safe_load(read("companion", "app_h", "names_fa.yml"))
    fa_text = yaml.safe_load(read("companion", "app_h", "ledger_fa.yml"))
    keys, constants = bib_keys(), load_constants()
    rules, own = design_values()
    index, files, missing = [], {}, []
    files["constants"], n, m = grouped(constants, names["constants"], names["warnings"], keys, 1, "constants", index)
    missing += m
    text, n, m = grouped(rules, names["rules"], names["warnings"], keys, n, "rules", index)
    missing += m
    if own:
        shown = {k: r for k, r in own.items() if k not in names["omit"]}
        more, n, m = grouped(shown, names.get("project") or {}, names["warnings"], keys, n, "project", index, names["loads"])
        missing += m
        text += "\n" + more
    files["design"] = text
    for kind, title, slug in (("A", "فرض‌های کتاب", "assumptions"), ("D", "تصمیم‌های ثبت‌شده", "decisions"),
                              ("U", "پرسش‌های باز", "open")):
        files[slug], m = ledger(kind, title, slug, fa_text)
        missing += m
    files["counts"], files["bib"] = counts(constants, rules, shown if own else {})
    note = "<!-- Written by companion/app_h/tables_h.py; do not edit. -->\n\n"
    out = {os.path.join("appendices", "H", f"_H-t-{k}.qmd"): note + v for k, v in files.items()}
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["row", "table", "key", "value", "unit", "tag", "source", "retrieved"])
    w.writerows(index)
    out[os.path.join("companion", "app_h", "expected", "index.csv")] = buf.getvalue()
    return out, missing, index


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    out, missing, index = build()
    old = [p for p, text in out.items() if not os.path.exists(os.path.join(ROOT, p)) or read(p) != text]
    if "--check" in sys.argv:
        print(f"{len(out)} files, {len(index)} rows; out of date: {old or 'none'}")
        return 1 if old else 0
    os.makedirs(os.path.join(HERE, "expected"), exist_ok=True)
    for p in old:
        with open(os.path.join(ROOT, p), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(out[p])
    print(f"{len(index)} rows, {len(old)} file(s) written")
    print("without a Persian text:", ", ".join(missing) or "none")
    print("numbers that the ledger does not contain:", numbers_not_in_ledger(
        yaml.safe_load(read("outline", "ledger.yml"))["entries"], yaml.safe_load(read("companion", "app_h", "ledger_fa.yml"))) or "none")
    return 0


if __name__ == "__main__":
    sys.exit(main())
