"""Appendix H: every formula against a hand value or a second route, and the printed tables against the data."""
import importlib.util
import math
import os
import random
import re

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    spec = importlib.util.spec_from_file_location("app_h_" + name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


S, T = load("sources_h"), load("tables_h")


def test_density_and_bases():
    assert S.RHO_O2 == pytest.approx(1.4276, abs=1e-4)
    assert S.per_volume(2972) == pytest.approx(1.18, abs=.002)
    assert S.per_oxygen(1.2, .93) == pytest.approx(1.290, abs=.001)


def test_printed_factor_is_wrong_in_every_row():
    for _, _, _, em, ev in S.TABLE5:
        assert ev / em == pytest.approx(S.PRINTED_FACTOR, rel=2e-3)
        assert S.per_volume(em) / ev == pytest.approx(1.90, abs=.01)


def test_mass_column_agrees_with_equation_8():
    w = S.air_work(293.15, S.P0, 650, .76)
    for pur, af, _, em, _ in S.TABLE5:
        assert w * af / (pur / 100) / 3600 == pytest.approx(S.per_volume(em), rel=5e-3)


def test_compression_work_by_small_steps():
    """Second route: sum v dp along the isentrope instead of the closed form."""
    n, p1, p2 = 20000, 101.325, 650.0
    h = (p2 - p1) / n
    v1 = S.P0 / p1 * 293.15 / 273.15
    w = sum(v1 * (p1 / (p1 + (i + .5) * h)) ** (1 / 1.4) * h for i in range(n))
    assert w / .76 == pytest.approx(S.air_work(293.15, p1, p2, .76), rel=1e-6)


def test_weights_are_the_best():
    rng = random.Random(1)
    mean, u, chi2, nu = S.weighted_mean(S.ARGON)
    assert (round(mean, 1), round(u, 2), round(chi2, 2), nu) == (9334.2, .65, .84, 2)
    for _ in range(20000):
        h = [rng.random() for _ in S.ARGON]
        t = sum(h)
        assert sum((hi / t * ui) ** 2 for hi, (_, ui) in zip(h, S.ARGON)) >= u ** 2 - 1e-12


def test_mean_chi_squared_is_n_minus_1():
    rng = random.Random(2)
    us = [3.0, 2.1, .7, 1.5]
    c = [S.weighted_mean([(rng.gauss(5, u), u) for u in us])[2] for _ in range(20000)]
    assert sum(c) / len(c) == pytest.approx(3, abs=.07)


def test_oxygen_fall():
    (_, a, u), (_, b, v) = S.OXYGEN
    assert S.gap(a, u, b, v) == pytest.approx(16.6, abs=.1)
    x, d = a / 1e6, 15 * S.LOSS
    after = [1e6 * x * (1 - d), 1e6 * x * (1 - d) / (1 - x * d)]     # replaced by CO2, not replaced
    assert after[0] < b < after[1]


def test_shares_without_derivatives():
    b, total = S.budget()
    part = {}
    for k, half in S.HALF.items():
        s = 1e-3 * half / math.sqrt(3)
        up, down = ({**S.BASE, k: S.BASE[k] + t} for t in (s, -s))
        part[k] = ((S.compression_energy(**up) - S.compression_energy(**down)) / 2e-3 / S.compression_energy(**S.BASE)) ** 2
    assert math.sqrt(sum(part.values())) == pytest.approx(total, rel=1e-4)
    for k in part:
        assert part[k] / sum(part.values()) == pytest.approx(b[k][3], abs=1e-4)


def test_causes_of_the_one_percent():
    """One input at a time; the air fraction explains more than the rounded recovery."""
    e = S.compression_energy(**S.BASE)
    air = S.compression_energy(**S.BASE, y_o=.2109)
    rec = S.compression_energy(**{**S.BASE, "recovery": .9329 / 11.3 / .2109})
    both = S.compression_energy(**{**S.BASE, "recovery": .9329 / 11.3 / .2109}, y_o=.2109)
    assert 1 - air / e == pytest.approx(.0066, abs=2e-4) and 1 - rec / e == pytest.approx(.0037, abs=2e-4)
    assert both == pytest.approx(S.per_volume(2972), rel=3e-3)


def test_pressure_sensitivity_is_1_at_ratio_3_25():
    r = 1.4 ** 3.5
    for ratio, sign in ((r * .95, 1), (r * 1.05, -1)):
        assert (S.exponents({"p1": 1, "p2": ratio})["p2"] - 1) * sign > 0


def test_project_value_in_the_closing_section():
    """The text prints 1.401; a new design value must be written there by hand."""
    assert S.read("design", "energy_specific_full") == 1.401


def test_ledger_texts_have_no_other_numbers():
    entries = T.yaml.safe_load(T.read("outline", "ledger.yml"))["entries"]
    texts = T.yaml.safe_load(T.read("companion", "app_h", "ledger_fa.yml"))
    assert not T.numbers_not_in_ledger(entries, texts)
    assert T.numbers_not_in_ledger([{"id": "A-1", "chapter": 3, "text": "0.8 bar"}], {"A-1": "۰٫۷ بار"}) == {"A-1": [.7]}


def test_links():
    assert S.link_rate(10, .38) == pytest.approx(.0478, abs=1e-4)
    assert 1 - math.exp(-2 * S.link_rate(10, .38)) < .5 * .20


def test_number_and_unit():
    assert T.number(6.6988e-7) == r"6.6988\times10^{-7}"
    assert T.number(101325.0) == "101325"
    assert T.number(-46) == "-46"
    assert T.unit("J/(mol K)") == r"\mathrm{J/(mol\,K)}"
    assert T.unit("1/C2") == r"\ {}^\circ\mathrm{C}^{-2}"          # a bare ^ after 10^{-7} stops LaTeX
    assert T.unit("1/kPa") == r"\mathrm{kPa^{-1}}"


def test_latin_words_keep_their_digits():
    assert T.latin("فولاد 34CrMo4 و 5A و 7396-1 و ISO 13485، 9001") == \
        "فولاد [34CrMo4]{.ltr} و [5A]{.ltr} و [7396-1]{.ltr} و [ISO 13485]{.ltr}، 9001"


def test_printed_values_equal_the_data():
    """Reads the numbers back from the built text."""
    out, _, index = T.build()
    text = "\n".join(v for k, v in out.items() if k.endswith(("constants.qmd", "design.qmd")))
    rows = {}
    for line in re.findall(r"(?m)^\| [۰-۹]+ \|.*$", text):
        cells = line.split(" | ")
        n = int(cells[0].strip("| ").translate(str.maketrans("۰۱۲۳۴۵۶۷۸۹", "0123456789")))
        m = re.match(r"\$(-?[\d.]+)(?:\\times10\^\{(-?\d+)\})?", cells[-2])
        rows[n] = float(m[1]) * 10 ** int(m[2] or 0) if m else None
    assert len(rows) == len(index) > 300
    for n, _, key, value, unit, *_ in index:
        if isinstance(value, (int, float)):
            scale = 1e-6 if unit == "1e-6 cm3/mol" else 1
            assert rows[n] == pytest.approx(value * scale, rel=1e-9), key


def test_every_document_row_names_its_source():
    """Each data or document row names a source key; keys missing from references.bib are listed by tables_h.py."""
    _, _, index = T.build()
    bad = [r[2] for r in index if r[5] in ("data", "document") and not re.search(r"\([a-z][\w; -]*\d{0,4}[a-z]?\)", str(r[6]))]
    assert not bad, bad
