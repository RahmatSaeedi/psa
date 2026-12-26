"""Appendix I: the printed lists against the glossary, the contract and the bibliography."""
import importlib.util
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("app_i_glossary", os.path.join(HERE, "glossary_i.py"))
G = importlib.util.module_from_spec(spec)
spec.loader.exec_module(G)

FIX = G.load("corrections.yml")["apply"]
TABLE = G.corrected(G.rows(), FIX)


def test_order_of_the_alphabet():
    right = ["آب", "آهن", "ابر", "بستر", "بستر پرشده", "بسته", "پمپ", "چرخه", "دسترس‌پذیری", "ژرفا", "کار", "گاز", "وزن", "هوا", "یاخته"]
    assert sorted(reversed(right), key=G.fa_key) == right
    assert G.fa_key("می‌رود") == G.fa_key("میرود")
    assert G.fa_key("مؤثر") == G.fa_key("موثر")


def test_every_term_is_in_both_lists():
    fa, en = G.persian(TABLE), G.english(TABLE)
    assert fa.count("\n| ") - fa.count("\n| فارسی") == len(TABLE)
    assert en.count("\n| ") - en.count("\n| انگلیسی") == len(TABLE)
    for r in TABLE:
        assert G.ltr(r["en"]) in fa and G.ltr(r["en"]) in en


def test_letters_come_once():
    for text in (G.persian(TABLE), G.english(TABLE)):
        heads = re.findall(r"^### (.+?) \{", text, re.M)
        assert len(heads) == len(set(heads)) > 20


def test_corrections_can_be_applied_twice():
    assert G.corrected(TABLE, FIX) == TABLE


def test_every_dropped_row_leaves_its_partner():
    names = {r["en"].lower() for r in TABLE}
    for f in FIX:
        if f["do"] == "drop":
            assert f["keep"].lower() in names and f["en"].lower() not in names


def test_every_row_has_a_chapter():
    assert [r["en"] for r in TABLE if not r["first_chapter"]] == []


def test_symbols_of_the_contract():
    have = {r["s"] for g in G.load("symbols.yml")["groups"] for r in g["rows"]}
    want = r"""P p_i y_i q_i q_i^* c_i c q_{\max} b n \dot~n \dot~m \dot~V Q \dot~Q R T \alpha t t_w z L D A u v \varepsilon_b
        \varepsilon_p \rho_b \rho_p \rho d_p \mu f K k_i D_{ax} D_m D_e \gamma \eta \psi \Pi e A_v P_d S E c_a \sigma s u_c \phi
        c_p C_p p_s t_p n_G n_E"""
    missing = {w.replace("~", " ") for w in want.split()} - have
    assert not missing


def test_dari_pairs_have_a_source_or_say_so():
    d, bib = G.load("dari.yml"), G.read(os.path.join(G.ROOT, "references.bib"))
    for s in d["sources"].values():
        assert "{" + s["key"] + "," in bib
    for r in [r for g in d["groups"] for r in g["rows"]] + d["traps"]:
        assert ("src" in r) == ("p" in r)
        assert "src" not in r or r["src"] in d["sources"]
        assert "src" in r or G.source(r, d["sources"]) == "«وارسی نشده»"
