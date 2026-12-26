"""Cut the small tables of this folder out of the ISO Open Data file (80 MB, not kept here).

    python companion/app_g/extract_open_data.py iso_deliverables_metadata.jsonl

Source: ISO Open Data, "ISO deliverables metadata", licence ODC-By 1.0, file run of 2026-12-09.
Writes iso_records.csv (the ISO rows of the register, their published amendments and corrigenda, and their
predecessors, without the text of a standard), iso_lives.csv (one line per edition of four committees,
published from 2000, with the dates of its amendments) and iso_left_out.csv (withdrawn, no usable date).
"""
import csv
import json
import os
import re
import sys
from datetime import date

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = date(2026, 12, 9)
COMMITTEES = ("ISO/TC 121", "ISO/TC 44", "ISO/TC 58", "ISO/TC 118")
KEEP = {18055, 32061, 25795, 40440, 60061, 72456, 87169, 44250, 26186, 46418, 67451, 59953, 68680, 67190, 86102,
        66690, 72704, 59752, 87164, 75946, 59978, 51792, 75553, 86026, 54936, 78315, 80209, 75614, 78319, 75556,
        50826, 70107, 41079, 66912, 88464, 44769, 3659, 70377, 69937, 84344, 75561, 52967, 81651}


def day(text):
    return date.fromisoformat(text)


def main(path):
    with open(path, encoding="utf-8") as fh:
        rows = [json.loads(line) for line in fh]
    by = {r["id"]: r for r in rows}

    def successor_date(r):
        """Publication date of the earliest full standard that replaced this one."""
        found = [by[i]["publicationDate"] for i in r["replacedBy"] or [] if i in by and by[i]["publicationDate"]
                 and by[i]["deliverableType"] == "IS" and not by[i]["supplementType"]]
        return min(found) if found else ""

    with open(os.path.join(HERE, "iso_records.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow("id,reference,edition,published,stage,committee,replaced_by,title".split(","))
        with open(os.path.join(HERE, "register.csv"), encoding="utf-8") as reg:
            named = {x["designation"] for x in csv.DictReader(reg) if x["source"] == "isoopen"}
        for r in rows:
            # a published amendment (Amd) or corrigendum (Cor) of a register row is kept without being asked for
            extra = r["publicationDate"] and re.sub(r"/(Amd|Cor) .*", "", r["reference"]) in named
            if r["id"] in KEEP or extra:
                w.writerow([r["id"], r["reference"], r["edition"], r["publicationDate"] or "", r["currentStage"],
                            r["ownerCommittee"], " ".join(map(str, r["replacedBy"] or [])), r["title"]["en"]])

    amended = {}
    for r in rows:
        if "/Amd " in r["reference"] and r["publicationDate"]:
            amended.setdefault(r["reference"].split("/Amd ")[0], []).append(r["publicationDate"])

    lost = []
    with open(os.path.join(HERE, "iso_lives.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow("committee,reference,published,ended,amended".split(","))
        for r in rows:
            c = r["ownerCommittee"].split("/SC")[0]
            if (r["deliverableType"] != "IS" or r["supplementType"] or c not in COMMITTEES
                    or not re.match(r"ISO(/IEC)? \d", r["reference"]) or not r["publicationDate"]
                    or not "2000-01-01" <= r["publicationDate"] <= RUN.isoformat()):
                continue
            end = successor_date(r) if r["currentStage"] >= 9500 else ""
            if r["currentStage"] >= 9500 and not (end and day(end) > day(r["publicationDate"])):
                lost.append([c, r["reference"], r["publicationDate"]])      # withdrawn, but the file gives no date for it
                continue
            w.writerow([c, r["reference"], r["publicationDate"], end,
                        " ".join(sorted(amended.get(r["reference"], [])))])
    with open(os.path.join(HERE, "iso_left_out.csv"), "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow("committee,reference,published".split(","))
        w.writerows(lost)
    print("withdrawn without a usable date, left out:", len(lost))


if __name__ == "__main__":
    main(sys.argv[1])
