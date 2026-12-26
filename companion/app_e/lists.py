"""Appendix E: the lists. One table of data here, every printed list and every cross-check from it.

    python companion/app_e/lists.py       # writes appendices/E/_E-t-*.qmd and expected/k_check.txt
"""
from __future__ import annotations

import glob
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from app_e import plant as pl  # noqa: E402
from bookdata import constant, write_output  # noqa: E402
from ch28 import sequence as seq  # noqa: E402

PRINTED = os.path.join(ROOT, "appendices", "E")
DOT = "$\\bullet$"
FA = str.maketrans("0123456789.", "۰۱۲۳۴۵۶۷۸۹٫")


def fa(x, n=0):
    return f"{x:.{n}f}".translate(FA)


def tg(*t):
    return "، ".join(f"[{x}]{{.ltr}}" for x in t)


# name in chapter 28 -> tag, line, Persian name, position without power (table of the safe states, ch 28)
VALVES = {
    "feed_A": ("XV-201A", "L-102", "خوراک بستر [A]{.ltr}", "closed"),
    "feed_B": ("XV-201B", "L-102", "خوراک بستر [B]{.ltr}", "closed"),
    "vent_A": ("XV-202A", "L-201", "تخلیه بستر [A]{.ltr}", "open"),
    "vent_B": ("XV-202B", "L-201", "تخلیه بستر [B]{.ltr}", "open"),
    "product_A": ("XV-203A", "L-202", "محصول بستر [A]{.ltr}", "closed"),
    "product_B": ("XV-203B", "L-202", "محصول بستر [B]{.ltr}", "closed"),
    "equal": ("XV-204", "", "هم‌فشارسازی", "closed"),
    "purge": ("XV-205", "", "شست‌وشو", "closed"),
    "isolation": ("XV-301", "L-202", "شیر محصول، پیش از مخزن", "closed"),
    "offspec": ("XV-302", "L-202", "تخلیه محصول کم‌خلوص", "closed"),
    "flow": ("FV-301", "L-202", "کنترل دبی محصول", "closed"),
    "backup": ("XV-401", "L-301", "ورود منبع پشتیبان", "open")}
HAND = {"HV-101": "تخلیه آب جداکننده", "HV-102": "تخلیه آب خشک‌کن", "HV-301": "شیر دستی کنار شیر محصول", "NRV-301": "شیر یک‌طرفه محصول",
        "PCV-301": "تنظیم‌کننده فشار تحویل", "PSV-101": "شیر اطمینان مخزن هوا", "PSV-201A": "شیر اطمینان بستر [A]{.ltr}",
        "PSV-201B": "شیر اطمینان بستر [B]{.ltr}", "PSV-301": "شیر اطمینان مخزن محصول"}
CLOSED = {"open": "باز", "closed": "بسته"}

# tag: (what, low, high, unit, alarm or trip, normal value, goes to)
INSTRUMENTS = {
    "TT-101": ("دمای هوای خوراک", 0, 100, "°C", "زیاد: ۵۰", 40, "UC-101"),
    "PDT-101": ("افت فشار فیلتر", 0, 1, "bar", "زیاد: ۰٫۵", 0.2, "UC-101"),
    "PT-101": ("فشار مخزن هوا، نسبی", 0, 10, "bar", "کم: ۶٫۳", 7.0, "UC-101"),
    "AT-101": ("نقطه شبنم هوا، تحت فشار", -20, 20, "°C", "زیاد: ۳", 1, "UC-101"),
    "PT-201A": ("فشار بستر [A]{.ltr}، نسبی", 0, 10, "bar", "زیاد: @sec-ch31", 6.5, "UC-101"),
    "PT-201B": ("فشار بستر [B]{.ltr}، نسبی", 0, 10, "bar", "زیاد: @sec-ch31", 6.5, "UC-101"),
    "FT-301": ("دبی محصول", 0, 60, "Nm³/h", "", 34, "UC-101"),
    "AT-301": ("اکسیژن محصول، کنترل", 0, 100, "%", "تفاوت با [AT-302]{.ltr}: ۱٫۵", 93, "UC-101"),
    "AT-302": ("اکسیژن محصول، ایمنی", 0, 100, "%", "قطع: ۹۱، پیوسته ۵ ثانیه", 93, "LS-301"),
    "AT-303": ("نقطه شبنم محصول، در فشار جو", -100, 0, "°C", "زیاد: $-46$", -70, "UC-101"),
    "PT-301": ("فشار مخزن محصول، نسبی", 0, 10, "bar", "کم: ۴٫۷", 6.0, "UC-101"),
    "PT-302": ("فشار تحویل، نسبی", 0, 10, "bar", "کم: ۳٫۰؛ زیاد: ۶٫۰", 4.2, "UC-101"),
    "AT-401": ("اکسیژن هوای اتاق", 0, 25, "%", "کم: ۱۹٫۵؛ زیاد: ۲۳٫۵", 20.9, "UC-101")}

HAND_SWITCHES = {"HS-101": "توقف اضطراری", "HS-102": "فرمان آغاز", "HS-103": "بازنشانی قفل"}
STATUS = ["C-101 running", "D-101 fault", "LS-301 tripped"]
# digital outputs besides the valves
ORDERS = ["C-101 run", "D-101 run", "alarm high", "alarm medium", "watchdog pulse"]
SPARE, SIZE = 0.20, {"AI": 8, "DI": 16, "DO": 16, "AO": 4}

CYCLIC = tuple(seq.VALVES)
ON_OFF = [v[0] for k, v in VALVES.items() if k != "flow"]


def switches():
    """Two position switches for every on/off valve: XV-204 -> ZSO-204, ZSC-204."""
    return [f"{p}-{t.split('-')[1]}" for t in ON_OFF for p in ("ZSO", "ZSC")]


def points():
    return {"AI": len(INSTRUMENTS), "DI": len(switches()) + len(HAND_SWITCHES) + len(STATUS),
            "DO": len(ON_OFF) + len(ORDERS), "AO": 1}


# ---- cause and effect ---------------------------------------------------------------
EFFECTS = ("cycle", "isolate", "compressor", "lock", "backup")
# [start: matrix]
def from_state_machine(fault):
    """Effects that the logic of chapter 28 gives when the fault appears in the state SUPPLY."""
    inputs = {**dict.fromkeys(seq.INPUTS, True), seq.FAULTS[fault]: False}
    new = seq.next_state("SUPPLY", inputs)
    out = seq.outputs(new)
    e = {"cycle": not out["cycle_runs"], "isolate": not out["product_isolation_open"],
         "lock": new == "LOCKED", "compressor": fault == "power failure"}
    return {**e, "backup": e["isolate"]}      # isolated product: the hospital needs the other source


def effects(causes, matrix):
    """OR logic: an effect happens if at least one present cause asks for it."""
    return {e: any(matrix[c][e] for c in causes) for e in EFFECTS}
# [end: matrix]


def row(*on):
    return {e: e in on for e in EFFECTS}


def matrix():
    """key: (Persian cause, tags that see it, effects, priority)"""
    s = from_state_machine
    return {
        "purity": ("خلوص کم", ["AT-302"], s("purity below limit"), "بالا"),
        "signal": ("سیگنال نامعتبر سنجنده ایمنی", ["AT-302"], s("analyser signal invalid"), "بالا"),
        "deviation": ("تفاوت دو سنجنده", ["AT-301", "AT-302"], row(), "میانی"),
        "bed valve": ("شیر بستر در وضعیت نادرست", ["ZSO-201A تا 205", "ZSC-201A تا 205"],
                      s("valve not in commanded position"), "بالا"),
        "isolation stuck": ("شیر محصول بسته نشد", ["ZSC-301"], row("cycle", "lock", "backup"), "بالا"),
        "air": ("هوای کم‌فشار یا مرطوب", ["PT-101", "AT-101"], s("low air pressure or wet air"), "بالا"),
        "hot": ("دما یا فشار زیاد", ["TT-101", "PT-201A", "PT-201B"],
                row("cycle", "isolate", "compressor", "lock", "backup"), "بالا"),
        "controller": ("ایست کنترل‌کننده", ["LS-301"], row("cycle", "isolate", "compressor", "backup"), "بالا"),
        "receiver": ("فشار کم مخزن محصول", ["PT-301"], row("backup"), "بالا"),
        "delivery low": ("فشار تحویل کم", ["PT-302"], row("backup"), "بالا"),
        "delivery high": ("فشار تحویل زیاد", ["PT-302"], row(), "بالا"),
        "room": ("اکسیژن هوای اتاق بیرون از حد", ["AT-401"], row(), "بالا"),
        "wet product": ("محصول مرطوب", ["AT-303"], row(), "میانی"),
        "filter": ("افت فشار زیاد فیلتر", ["PDT-101"], row(), "میانی"),
        "power": ("قطع برق", ["UC-101"], s("power failure"), "بالا")}


ACTS = {"cycle": ("توقف چرخه", [f"XV-{n}" for n in ("201A", "201B", "202A", "202B", "203A", "203B", "204", "205")]),
        "isolate": ("بستن شیر محصول", ["XV-301"]), "compressor": ("توقف کمپرسور", ["C-101"]),
        "lock": ("قفل", ["LS-301"]), "backup": ("ورود پشتیبان", ["XV-401"])}


# ---- equipment ----------------------------------------------------------------------
def equipment(d):
    n = lambda x, k=0: fa(x, k)                                              # noqa: E731
    return {
        "C-101": ("کمپرسور پیچی", f"حجم ورودی دست‌کم {n(d['C101'])} متر مکعب در ساعت؛ "
                  f"خروجی ۷٫۵ بار نسبی؛ توان ورودی {n(d['power'], 1)} کیلووات", "@eq-app-e-power"),
        "E-101": ("پس‌خنک‌کن", f"هوای خروجی {n(d['t2'])} درجه در روز ۴۲ درجه؛ هوای خنک‌کننده با کانال از بیرون اتاق", "فرض"),
        "S-101": ("جداکننده آب", f"تا {n(d['sep_wet'], 1)} کیلوگرم آب در ساعت (شب مرطوب)", "@eq-app-e-water"),
        "D-101": ("خشک‌کن سرمایشی", f"نقطه شبنم ۳ درجه در فشار خط؛ تا {n(d['dry'], 1)} کیلوگرم آب در ساعت (روز گرم)؛ هوای چگالنده با کانال از بیرون اتاق", "[@inmatec2025]، @eq-app-e-water"),
        "F-101": ("فیلتر", "افت فشار تا ۰٫۵ بار؛ رده پاکیزگی از @sec-ch24", "فرض"),
        "V-101": ("مخزن هوا", f"۲٫۵ متر مکعب (لازم: {n(d['V101'], 1)})", "@eq-app-e-receiver"),
        "V-201A": ("بستر [A]{.ltr}", f"{n(d['zeolite'] / 2)} کیلوگرم زئولیت؛ بستر به قطر {n(d['D_bed'], 2)} و ارتفاع "
                   f"{n(d['L_bed'], 2)} متر", "@eq-app-e-bed"),
        "V-201B": ("بستر [B]{.ltr}", "مانند بستر [A]{.ltr}", "@eq-app-e-bed"),
        "M-201": ("صداگیر", "افت فشار تا ۰٫۱ بار", "فرض"),
        "V-301": ("مخزن محصول", f"۳ متر مکعب (لازم: {n(d['V301'], 1)})؛ ۶ بار نسبی", "@eq-app-e-receiver"),
        "F-301": ("فیلتر محصول", "پاکیزه برای اکسیژن؛ رده از @sec-ch26", "فرض"),
        "UC-101": ("تابلوی کنترل", "کنترل‌کننده و کارت‌های ورودی و خروجی", "@tbl-app-e-io"),
        "LS-301": ("منطق ایمنی جدا", "قطع ایمنی در خلوص کم؛ جدا از [UC-101]{.ltr}", "@sec-ch28"),
        "Z-401": ("منبع پشتیبان", "بیرون از مرز این واحد", "@sec-ch23")}


LINES = {"L-101": "کمپرسور تا خشک‌کن", "L-102": "مخزن هوا تا بسترها", "L-201": "تخلیه تا صداگیر",
         "L-202": "بسترها تا مخزن محصول", "L-301": "مخزن محصول تا شبکه گاز"}


# ---- printed tables -------------------------------------------------------------------
def table(name, head, widths, rows, caption, label):
    out = ["<!-- written by companion/app_e/lists.py: do not edit -->", "", "| " + " | ".join(head) + " |",
           "|" + "|".join(widths) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    out += ["", f": {caption} {{#{label}}}", ""]
    os.makedirs(PRINTED, exist_ok=True)
    with open(os.path.join(PRINTED, f"_E-t-{name}.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out))


def w(*n):
    """Column widths: negative = centred."""
    return [":" + "-" * -k + ":" if k < 0 else "-" * k for k in n]


def write_tables(d):
    a, pct = pl.ASSUMED, lambda x: fa(100 * x, 2)
    air = (constant("air_oxygen"), constant("air_argon"))
    st = [("۱", "هوای بیرون", d["F"], d["amb"], d["hot"], *air, d["w1"]),
          ("۲", "پس از پس‌خنک‌کن", d["F"], d["p2"], d["t2"], *air, d["w1"]),
          ("۳", "خوراک بسترها", d["F"], d["p3"], a["t_feed"], *air, d["w3"]),
          ("۴", "گاز پسماند", d["W"], d["p4"], a["t_waste"], d["y_W"], d["ar_W"], d["w3"]),
          ("۵", "محصول بسترها", d["P"], d["p5"], a["t_product"], d["y_P"], d["ar_P"], 0),
          ("۶", "به شبکه گاز", d["P"], d["p6"], a["t_supply"], d["y_P"], d["ar_P"], 0)]
    table("streams", ["شماره", "جریان", "دبی خشک ($\\mathrm{Nm^3/h}$)", "فشار مطلق (بار)", "دما (درجه سلسیوس)", "اکسیژن (٪)", "آرگون (٪)", "آب ($\\mathrm{kg/h}$)"],
          w(-6, 20, -12, -10, -8, -10, -9, -9),
          [(i, n, fa(q), fa(p, 2), fa(t), pct(o), pct(r), fa(h, 2) if h else "۰") for i, n, q, p, t, o, r, h in st]
          + [("۷", "آب چگالیده", "—", "—", "—", "—", "—", fa(d["cond"], 2))],
          "جریان‌های واحد نمونه در روز گرم هرات. ترکیب بر مبنای خشک است و بقیه گاز نیتروژن است. دبی‌ها میانگین یک چرخه‌اند (@eq-app-e-feed، @eq-app-e-waste و @eq-app-e-water)", "tbl-app-e-streams")
    table("equipment", ["شناسه", "نام", "مشخصه", "منشأ"], w(11, 16, 46, 17),
          [(tg(k), *v) for k, v in equipment(d).items()], "فهرست تجهیزات", "tbl-app-e-equipment")
    table("lines", ["شناسه", "مسیر", "دبی ($\\mathrm{Nm^3/h}$)", "فشار مطلق (بار)", "سرعت مجاز ($\\mathrm{m/s}$)", "قطر لازم ($\\mathrm{mm}$)", "اندازه نامی", "سرعت ($\\mathrm{m/s}$)"],
          w(9, 24, -10, -10, -10, -10, -10, -9),
          [(tg(t), LINES[t], fa(x["q"]), fa(x["p"], 2), fa(x["vmax"], 1), fa(x["bore"], 1), f"[DN {x['dn']}]{{.ltr}}", fa(x["v"], 1))
           for t, x in d["lines"].items()], "فهرست لوله‌ها. قطر لازم از @eq-app-e-diameter است. دبی [L-102]{.ltr}، [L-201]{.ltr} و [L-202]{.ltr} دبی هنگام باز بودن شیر است (@eq-app-e-open)، دبی [L-101]{.ltr} دبی پیوسته کمپرسور و دبی [L-301]{.ltr} اوج کوتاه تقاضا", "tbl-app-e-lines")
    kvs = {"feed": d["kv_feed"], "vent": d["kv_vent"], "product": d["kv_product"]}
    rows = []
    for key, (tag, line, name, safe) in VALVES.items():
        n = pl.openings(key) if key in CYCLIC else None
        k = kvs.get(key.split("_")[0])
        rows.append((tg(tag), name, tg(line) if line else "میان دو بستر", fa(k, 1) if k else "محاسبه چرخه" if key in CYCLIC else "@sec-ch25",
                     CLOSED[safe], fa(n * d["per_year"] / 1e3) if n else "کم"))
    table("valves", ["شناسه", "کار", "لوله", "کمترین $K_v$", "وضعیت بدون برق", "باز شدن در سال (هزار)"], w(12, 26, -14, -14, -13, -14), rows,
          "فهرست شیرهای خودکار. $K_v$ از @eq-app-e-kv و تعداد باز شدن از @eq-app-e-strokes", "tbl-app-e-valves")
    table("hand", ["شناسه", "کار"], w(14, 40), [(tg(k), v) for k, v in HAND.items()],
          "شیرهای دستی، یک‌طرفه، تنظیم‌کننده و اطمینان", "tbl-app-e-hand")
    unit = {"°C": "درجه سلسیوس", "bar": "بار", "%": "درصد", "Nm³/h": "$\\mathrm{Nm^3/h}$"}
    neg = lambda x: f"${x}$" if x < 0 else fa(x)                             # noqa: E731
    table("instruments", ["شناسه", "کمیت", "بازه", "مقدار عادی", "حد", "مقصد"], w(12, 28, 20, -10, 22, 11),
          [(tg(k), n, f"{neg(lo)} تا {neg(hi)} {unit[u]}", neg(x) if x < 0 else fa(x, 0 if x == int(x) else 1), lim or "—", tg(to))
           for k, (n, lo, hi, u, lim, x, to) in INSTRUMENTS.items()],
          "فهرست فرستنده‌ها. سیگنال همه آن‌ها ۴ تا ۲۰ میلی‌آمپر است", "tbl-app-e-instruments")
    names = {"AI": "ورودی پیوسته", "DI": "ورودی دوحالته", "DO": "خروجی دوحالته", "AO": "خروجی پیوسته"}
    table("io", ["نوع", "تعداد نقطه", "با ۲۰ درصد ذخیره", "نقطه در هر کارت", "تعداد کارت"], w(24, -12, -16, -16, -12),
          [(names[k], fa(n), fa(n * (1 + SPARE), 1), fa(SIZE[k]), fa(pl.modules(n, SPARE, SIZE[k]))) for k, n in points().items()],
          "کارت‌های ورودی و خروجی [UC-101]{.ltr} از @eq-app-e-modules", "tbl-app-e-io")
    fan = {"C-101": "کمپرسور با پنکه خود", "D-101": "خشک‌کن", "FN-101": "پنکه اتاق", "UC-101": "تابلوی کنترل و ابزارها",
           "H-101": "گرم‌کن خط آب، فقط زمستان", "LT-101": "روشنایی اتاق"}
    q = lambda p, c: p * math.tan(math.acos(c))                              # noqa: E731
    table("loads", ["شناسه", "مصرف‌کننده", "بار نصب‌شده (کیلووات)", "بار کار در روز گرم (کیلووات)", "$\\cos\\varphi$", "توان واکنشی (کیلووار)"],
          w(11, 28, -14, -14, -9, -14),
          [(tg(k), fan[k], fa(c, 1), fa(r, 1), fa(f, 2), fa(q(r, f), 1)) for k, (_, c, r, f) in d["loads"].items()]
          + [("**جمع**", "", fa(d["connected"], 1), fa(d["P_el"], 1), fa(d["P_el"] / d["S_el"], 2), fa(d["Q_el"], 1))],
          "فهرست بارهای برقی. ردیف جمع از @eq-app-e-sums است", "tbl-app-e-loads")
    order = [VALVES[k][0] for k in CYCLIC]
    rows, t = [], 0
    for i, (dt, open_) in enumerate(seq.STEPS, 1):
        rows.append((fa(i), f"{fa(t)} تا {fa(t + dt)}", *(DOT if k in open_ else "" for k in CYCLIC)))
        t += dt
    table("sequence", ["مرحله", "زمان (ثانیه)"] + [f"[{o.split('-')[1]}]{{.ltr}}" for o in order], w(-7, 12, *[-8] * 8), rows,
          "ترتیب شیرهای چرخه؛ نقطه یعنی شیر باز است. سرستون‌ها شماره شیرهای [XV]{.ltr} هستند. مرحله ۱: تولید در بستر [A]{.ltr} و تخلیه فشار بستر [B]{.ltr}؛ ۲: تولید در [A]{.ltr} و شست‌وشوی [B]{.ltr}؛ ۳: هم‌فشارسازی؛ ۴ تا ۶: همین سه مرحله با جابه‌جایی دو بستر", "tbl-app-e-sequence")
    rows = [(n, tg(*(s.replace(" تا ", " … ") for s in tags)), *(DOT if e[x] else "" for x in EFFECTS), p)
            for n, tags, e, p in matrix().values()]
    table("matrix", ["علت", "آشکارکننده"] + [ACTS[e][0] for e in EFFECTS] + ["اولویت هشدار"], w(24, 19, *[-9] * 5, -8), rows,
          "ماتریس علت و اثر واحد نمونه در حالت تحویل", "tbl-app-e-matrix")


def write_book_table(d):
    """This plant beside the design of the book; every number of the last column is read by name."""
    b = pl.design
    swing = pl.fatigue(d)[0]
    cool = lambda x: fa(b(x), 1)                                            # noqa: E731
    rows = [("تعداد خط تولید در کل واحد", "۱", fa(b("train_count")), 23),
            ("بازیابی", fa(d["psi"], 2), fa(b("recovery_design"), 2), 22),
            ("دبی خوراک ($\\mathrm{Nm^3/h}$)", fa(d["F"]), fa(b("feed_flow")), 22),
            ("زمان چرخه (ثانیه)", fa(d["cycle"]), fa(b("cycle_time")), 22),
            ("زئولیت هر بستر (کیلوگرم)", fa(d["zeolite"] / 2), fa(b("bed_zeolite_mass")), 22),
            ("ارتفاع زئولیت (متر)", fa(d["L_bed"], 2), fa(b("bed_height"), 2), 22),
            ("بیشترین دامنه فشار بستر در هرات (بار)", fa(swing, 2), fa(b("vessel_pressure_range_herat"), 2), 31),
            ("تعداد چرخه در سال (هزار)", fa(d["per_year"] / 1e3), fa(b("cycles_per_year") / 1e3), 22),
            ("شیرهای خودکار چرخه", fa(len(CYCLIC)), fa(b("valve_count_train")), 25),
            ("بیشترین دبی کمپرسور، روز سرد ($\\mathrm{Nm^3/h}$)", fa(d["cold_flow"]), fa(b("compressor_delivery_cold")), 24),
            ("پلاک خشک‌کن ($\\mathrm{m^3/h}$)", "تعیین نشده", f"{fa(b('dryer_plate'))}، مشروط", 24),
            ("مخزن هوا (متر مکعب)", "۲٫۵", fa(b("air_receiver_volume")), 24),
            ("مخزنی که شبکه گاز را تغذیه می‌کند (متر مکعب)", "۳، مخزن محصول",
             f"{fa(b('oxygen_tank_count'))} مخزن تحویل {fa(b('oxygen_tank_volume_each'), 1)}، مشترک", 26),
            ("فشار مطلق همان مخزن (بار)", fa(d["p_rec"], 1), f"{fa(b('oxygen_tank_start'))} تا {fa(b('oxygen_tank_stop'))}", 26),
            ("زمان تغذیه شبکه گاز از آن در اوج تقاضا (دقیقه)", fa(3 / d["V301"] * pl.ASSUMED["hold_minutes"]),
             f"{cool('oxygen_tank_time_peak')}؛ با سرد شدن گاز {cool('oxygen_tank_time_cooling')}", 26),
            ("$K_v$ شیر تخلیه", fa(d["kv_vent"], 1), fa(b("valve_waste_kv")), 25),
            ("جریان برق (آمپر)", fa(d["I_el"]), fa(b("load_current")), 29),
            ("مولد دیزلی برای یک خط ([kVA]{.ltr})", "تعیین نشده", fa(b("generator_size")), 29)]
    table("book", ["کمیت", "واحد نمونه این پیوست", "طرح کتاب، هر خط تولید", "فصل"], w(34, -16, -22, -10),
          [(n, x, y, f"@sec-ch{c}") for n, x, y, c in rows], "واحد نمونه با طرح کتاب یکی نیست", "tbl-app-e-book")


# ---- do the drawings and the lists agree? ------------------------------------------------
def drawn(name):
    """Tags in a figure source, the bed letter of a loop filled in."""
    with open(os.path.join(ROOT, "diagrams", name + ".tex"), encoding="utf-8") as fh:
        s = fh.read()
    tags = [t.strip() for g in re.findall(r"\\tg\{([^}]*)\}", s) for t in g.split(",")]
    tags += [f"{a}-{b}" for a, b in re.findall(r"\\itag\{(\w+)\}\{([\w\\]+)\}", s)]
    return {x for t in tags for x in ([t.replace("\\b", b) for b in "AB"] if "\\b" in t else [t])}


SHEETS = ("app-e-air", "app-e-beds", "app-e-product")


def registry(d):
    """Every tag that has a row in a list."""
    return (set(equipment(d)) | set(LINES) | {v[0] for v in VALVES.values()} | set(HAND) | set(INSTRUMENTS))


def documents(d):
    """Tags printed in each document: what somebody would have to type by hand."""
    m = matrix().values()
    causes = {t for _, tags, _, _ in m for t in tags if " " not in t}
    return {"process flow diagram": drawn("app-e-pfd"), **{s: drawn(s) for s in SHEETS}, "equipment": set(equipment(d)),
            "lines": set(LINES), "valves": {v[0] for v in VALVES.values()} | {v[1] for v in VALVES.values() if v[1]},
            "hand valves": set(HAND), "instruments": set(INSTRUMENTS) | {"UC-101", "LS-301"}, "loads": set(d["loads"]),
            "sequence": {VALVES[k][0] for k in CYCLIC}, "matrix": causes | {t for _, ts in ACTS.values() for t in ts}}


def main():
    d = pl.plant()
    write_tables(d)
    write_book_table(d)
    docs, reg = documents(d), registry(d)
    on = set().union(*(docs[s] for s in SHEETS))
    mentions = sum(map(len, docs.values()))
    p = 0.01
    write_output(__file__, "k_check", [
        *(f"{k:24s} {len(v):3d} tags" for k, v in docs.items()),
        f"documents {len(docs)}, tag mentions {mentions}, different tags {len(set().union(*docs.values()))}",
        f"pairs of documents {math.comb(len(docs), 2)}, comparisons with one register {len(docs)}",
        f"chance of at least one wrong mention at 1 % each {1 - (1 - p) ** mentions:.3f}",
        f"XV-301 stands in {sum('XV-301' in v for v in docs.values())} documents",
        f"on the sheets but in no list: {sorted(on - reg) or 'none'}",
        f"in the lists but on no sheet: {sorted(reg - on) or 'none'}",
        "points: " + ", ".join(f"{k} {n}" for k, n in points().items()),
        f"matrix {len(matrix())} causes; combinations {2 ** len(matrix())}"])


if __name__ == "__main__":
    main()
