"""Formulas and equations: reading, balancing, and drawing."""

from __future__ import annotations

import io
import re
from fractions import Fraction

import pytest
from pypdf import PdfReader

import chemglyph
from chemglyph.errors import ChemGlyphParseError, ChemGlyphRenderError, ChemGlyphStyleError
from chemglyph.formula import LIGANDS, Run, parse_equation, text_runs
from chemglyph.typeset import arrow_paths, text_box

# formula, Hill formula, charge, molar mass (CIAAW conventional weights)
FORMULAS = [
    ("H2SO4", "H2O4S", 0, 98.08),
    ("H₂SO₄", "H2O4S", 0, 98.08),
    ("CuSO4.5H2O", "CuH10O9S", 0, 249.68),
    ("CuSO4 · 5 H2O", "CuH10O9S", 0, 249.68),
    ("K4[Fe(CN)6]*3H2O", "C6H6FeK4N6O3", 0, 422.39),
    ("SO4^2-", "O4S", -2, 96.06),
    ("SO₄²⁻", "O4S", -2, 96.06),
    ("NH4+", "H4N", 1, 18.04),
    ("[Cu(NH3)4]^2+", "CuH12N4", 2, 131.67),
    ("[Co(en)3]^3+", "C6H24CoN6", 3, 239.23),
    ("AcOH", "C2H4O2", 0, 60.05),
    ("TsOH", "C7H8O3S", 0, 172.20),
    ("PhMgBr", "C6H5BrMg", 0, 181.31),
    ("Boc2O", "C10H18O5", 0, 218.25),
    ("Fe(III)Cl3", "Cl3Fe", 0, 162.20),
    ("Fe^{III}2O3", "Fe2O3", 0, 159.69),
    ("Ca3(PO4)2", "Ca3O8P2", 0, 310.18),
    ("D2O", "D2O", 0, 20.03),
    ("^13CH4", "CH4", 0, 17.04),
    ("CH2=CH2", "C2H4", 0, 28.05),
    ("HO•", "HO", 0, 17.01),
    ("O2^{.-}", "O2", -1, 32.00),
    ("Co", "Co", 0, 58.93),
    ("CO", "CO", 0, 28.01),
    ("Ac", "Ac", 0, 227.0),
]


@pytest.mark.parametrize(("text", "hill", "charge", "weight"), FORMULAS)
def test_formula(text: str, hill: str, charge: int, weight: float) -> None:
    formula = chemglyph.parse_formula(text)
    assert (formula.hill, formula.charge) == (hill, charge)
    assert formula.weight == pytest.approx(weight, abs=0.02)


# as typed without coefficients, and the balanced equation
EQUATIONS = [
    ("H2 + O2 -> H2O", "2 H2 + O2 -> 2 H2O"),
    ("H2+O2=H2O", "2 H2 + O2 = 2 H2O"),
    ("Fe + O2 -> Fe2O3", "4 Fe + 3 O2 -> 2 Fe2O3"),
    ("C6H12O6 + O2 -> CO2 + H2O", "C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O"),
    ("C8H18 + O2 -> CO2 + H2O", "2 C8H18 + 25 O2 -> 16 CO2 + 18 H2O"),
    ("NH3 + O2 -> NO + H2O", "4 NH3 + 5 O2 -> 4 NO + 6 H2O"),
    ("P4O10 + H2O -> H3PO4", "P4O10 + 6 H2O -> 4 H3PO4"),
    ("KMnO4 =[Δ] K2MnO4 + MnO2 + O2 ^", "2 KMnO4 =[Δ] K2MnO4 + MnO2 + O2 ^"),
    (
        "K2Cr2O7 + HCl -> KCl + CrCl3 + Cl2 + H2O",
        "K2Cr2O7 + 14 HCl -> 2 KCl + 2 CrCl3 + 3 Cl2 + 7 H2O",
    ),
    (
        "KMnO4 + HCl -> KCl + MnCl2 + Cl2 + H2O",
        "2 KMnO4 + 16 HCl -> 2 KCl + 2 MnCl2 + 5 Cl2 + 8 H2O",
    ),
    ("Cu + HNO3 -> Cu(NO3)2 + NO + H2O", "3 Cu + 8 HNO3 -> 3 Cu(NO3)2 + 2 NO + 4 H2O"),
    (
        "MnO4- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O",
        "MnO4^- + 5 Fe^2+ + 8 H^+ -> Mn^2+ + 5 Fe^3+ + 4 H2O",
    ),
    (
        "Cr2O7^2- + H+ + e- -> Cr^3+ + H2O",
        "Cr2O7^2- + 14 H^+ + 6 e^- -> 2 Cr^3+ + 7 H2O",
    ),
    ("Al + OH- + H2O -> [Al(OH)4]- + H2", "2 Al + 2 OH^- + 6 H2O -> 2 [Al(OH)4]^- + 3 H2"),
    ("CuSO4.5H2O -> CuSO4 + H2O", "CuSO4*5H2O -> CuSO4 + 5 H2O"),
    ("Ca(OH)2 + H3PO4 -> Ca3(PO4)2 v + H2O", "3 Ca(OH)2 + 2 H3PO4 -> Ca3(PO4)2 v + 6 H2O"),
    ("CO2 + H2O ->[hv] C6H12O6 + O2", "6 CO2 + 6 H2O ->[hv] C6H12O6 + 6 O2"),
    ("RCH2OH + O2 -> RCHO + H2O", "2 RCH2OH + O2 -> 2 RCHO + 2 H2O"),
    ("1/3 N2 + H2 -> NH3", "N2 + 3 H2 -> 2 NH3"),
]


@pytest.mark.parametrize(("typed", "balanced"), EQUATIONS)
def test_suggested_coefficients(typed: str, balanced: str) -> None:
    report = chemglyph.check_equation(typed)
    assert (report.status, report.suggestion) == ("unbalanced", balanced)
    assert report.difference
    assert chemglyph.check_equation(balanced).status == "balanced"


@pytest.mark.parametrize(
    "equation",
    [
        "Ag++Cl-=AgCl↓",
        "SO₄²⁻ + Ba²⁺ → BaSO₄↓",
        "1/2 O2 + H2 -> H2O",
        "4 H2 + 2 O2 -> 4 H2O",
        "Zn -> Zn^2+ + 2e-",
        "H2O(l) <=> H+(aq) + OH-(aq)",
        "•OH + CH4 -> H2O + •CH3",
        "CH2=CH2 + H2 -> CH3-CH3",
        "RCl + OH- -> ROH + Cl-",
        "AcOH + EtOH <=> AcOEt + H2O",
        "^{235}_{92}U + ^1_0n -> ^{141}_{56}Ba + ^{92}_{36}Kr + 3 ^1_0n",
        "^{14}_6C -> ^{14}_7N + ^0_{-1}e",
        "S + O2 -> SO2 -> SO2",
    ],
)
def test_balanced(equation: str) -> None:
    report = chemglyph.check_equation(equation)
    assert report.status == "balanced", report


@pytest.mark.parametrize(
    ("equation", "reason"),
    [
        ("H2O -> H2 + Cl2", "Cl, O are on one side only"),
        ("Fe + Cl2 + H2O -> FeCl3", "H, O are on one side only"),
        ("KMnO4 + H2O2 + H2SO4 -> MnSO4 + K2SO4 + O2 + H2O", "do not fix the coefficients"),
        ("H2 + O2 + N2 -> H2O + N2", "do not fix the coefficients"),
        ("Fe^2+ + Cl2 -> Fe^3+ + Cl2", "no coefficients balance it|only without"),
        ("2 ^1_0n -> ^3_1H", "."),
        ("CO2 -> CO + H2O + H2", "other side|one side"),
        ("A2 -> B", None),
    ],
)
def test_no_suggestion(equation: str, reason: str | None) -> None:
    if reason is None:
        with pytest.raises(ChemGlyphParseError):
            chemglyph.check_equation(equation)
        return
    report = chemglyph.check_equation(equation)
    assert (report.status, report.suggestion) == ("unbalanced", None)
    assert re.search(reason, report.detail), report.detail
    with pytest.raises(ChemGlyphParseError, match="Cannot balance"):
        chemglyph.render_equation(equation, balance=True)


def test_difference_names_elements_and_charge() -> None:
    report = chemglyph.check_equation("2 Fe^2+ + Cl2 -> Fe^3+ + Cl-")
    assert report.difference == {"Cl": 1, "Fe": 1, "charge": 2}
    assert report.suggestion == "2 Fe^2+ + Cl2 -> 2 Fe^3+ + 2 Cl^-"


def test_variables_are_not_checked() -> None:
    assert chemglyph.check_equation("n CH2=CH2 -> [CH2-CH2]_n").status == "unchecked"
    assert chemglyph.check_equation("H2SO4").status == "unchecked"
    assert chemglyph.parse_formula("C_nH_{2n+2}").composition is None


@pytest.mark.parametrize(
    ("typed", "advice"),
    [("Ca2+", "Ca^2+"), ("Fe3+", "Fe^3+"), ("SO42-", "SO4^2-"), ("PO43-", "PO4^3-")],
)
def test_doubtful_ions_give_a_warning(typed: str, advice: str) -> None:
    (warning,) = chemglyph.render_equation(typed).warnings
    assert advice in warning


@pytest.mark.parametrize(
    "typed", ["NH4+", "H3O+", "NO3-", "HCO3-", "MnO4-", "I3-", "Na+", "C60-", "Ca^2+", "Hg2^2+"]
)
def test_ordinary_ions_give_none(typed: str) -> None:
    assert chemglyph.render_equation(typed).warnings == []


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "empty"),
        ("NaCL", "'L' does not start with an element symbol at position 4"),
        ("2H2 O2", "expected '\\+' or an arrow"),
        ("H2 -> ", "Nothing on one side"),
        ("Ca(OH2", "missing '\\)'"),
        ("H2 + -> H2O", "nothing after"),
        ("aspirin -> water", "element symbol|not an element"),
        ("H0", "subscript of zero"),
        ("0 H2 + O2 -> O2", "coefficient of zero"),
        ("H2 ->[heat O2", "Unclosed"),
        ("SO4^abc", "charge|not"),
        ("1/0 H2", "zero"),
        ("H2)", "not"),
    ],
)
def test_errors_say_what_is_wrong(text: str, message: str) -> None:
    with pytest.raises(ChemGlyphParseError, match=message):
        chemglyph.parse_equation(text)


SAMPLES = [text for text, *_ in FORMULAS] + [e for pair in EQUATIONS for e in pair]
SAMPLES += [
    "N2 + 3 H2 <=>[高温、高压][催化剂] 2 NH3",
    "CH3COOH + EtOH <=>[H2SO4 (cat.)] CH3COOEt + H2O",
    "O3 <-> O3",
    "HC#CH",
    "H2^{18}O",
    "[Ag(NH3)2]+ + Cl- <- AgCl + 2 NH3",
]


@pytest.mark.parametrize("text", SAMPLES)
def test_source_reads_back_the_same(text: str) -> None:
    first = parse_equation(text)
    again = parse_equation(first.source)
    assert again.source == first.source
    assert [f.runs for f in again.species] == [f.runs for f in first.species]
    assert [f.composition for f in again.species] == [f.composition for f in first.species]
    assert [f.charge for f in again.species] == [f.charge for f in first.species]
    assert again.arrows == first.arrows


def test_text_and_latex() -> None:
    result = chemglyph.render_equation("CaCO3 =[高温] CaO + CO2^")
    assert result.text == "CaCO₃ =[高温] CaO + CO₂↑"
    assert result.latex == r"\ce{CaCO3 $\overset{\ce{{高温}}}{=\!=\!=}$ CaO + CO2 ^}"
    result = chemglyph.render_equation("SO4^2- + Ba^2+ ->[H2O] BaSO4 v")
    assert result.text == "SO₄²⁻ + Ba²⁺ →[H₂O] BaSO₄↓"
    assert result.latex == r"\ce{SO4^2- + Ba^2+ ->[H2O] BaSO4 v}"
    assert chemglyph.render_equation("H2SO4", fmt="text").data == "H₂SO₄"


def _marked(text: str) -> str:
    marks = {"sub": "_", "sup": "^"}
    return "".join(f"{marks.get(r.role, '')}{r.text}" for r in text_runs(text))


@pytest.mark.parametrize(
    ("line", "marked"),
    [
        ("H2SO4 (cat.), 60 °C", "H_2SO_4 (cat.), 60 °C"),
        ("Pd2(dba)3, K2CO3, i-Pr2NEt", "Pd_2(dba)_3, K_2CO_3, i-Pr_2NEt"),
        ("Pd(PPh3)4 (5 mol%)", "Pd(PPh_3)_4 (5 mol%)"),
        ("10% Pd/C, H2 (1 atm)", "10% Pd/C, H_2 (1 atm)"),
        ("Boc2O, Et3N, CH2Cl2, rt", "Boc_2O, Et_3N, CH_2Cl_2, rt"),
        ("1) NaBH4; 2) H3O+", "1) NaBH_4; 2) H_3O^+"),
        ("浓H2SO4, 170 °C", "浓H_2SO_4, 170 °C"),
        ("H₂SO₄", "H_2SO_4"),
        ("2 h, B2pin2", "2 h, B_2pin_2"),
        ("NaBH4 (2 equiv), THF, −78 °C", "NaBH_4 (2 equiv), THF, −78 °C"),
        # not formulas
        ("18-crown-6, C18, T3P, B12, Fe3+", "18-crown-6, C18, T3P, B12, Fe3+"),
        ("MeOH/THF 1:1, pH7, 0.1 M HCl, n-BuLi", "MeOH/THF 1:1, pH7, 0.1 M HCl, n-BuLi"),
    ],
)
def test_conditions(line: str, marked: str) -> None:
    assert _marked(line) == marked
    assert "".join(run.text for run in text_runs(line)) == marked.replace("_", "").replace("^", "")


@pytest.mark.parametrize("style", ["screen", "acs1996", "textbook"])
def test_letters_match_the_profile(style: str) -> None:
    from chemglyph.profiles import PROFILES

    profile = PROFILES[style]
    capital = text_box("H", profile.font_size_pt)
    assert -capital.top == pytest.approx(0.688 * profile.font_size_pt, abs=0.1)  # cap height
    result = chemglyph.render_equation("H", style=style)
    margins = 2 * profile.canvas_margin_pt
    assert result.height_pt - margins == pytest.approx(-capital.top, abs=0.05)


def test_every_character_of_common_conditions_is_in_the_fonts() -> None:
    line = "高温高压催化剂点燃加热通电光照浓硫酸稀盐酸过量少量煅烧电解紫外光引发剂回流搅拌室温"
    line += "Δ °C μ α β λ ν → ≥ ≤ ± × · ′ % ħ"
    assert text_box(line, 10.0).width > 0
    with pytest.raises(ChemGlyphRenderError, match="no '龘'"):
        chemglyph.render_equation("H2 ->[龘] H2")


def test_svg_png_and_pdf() -> None:
    text = "N2 + 3 H2 <=>[高温][Fe] 2 NH3"
    svg = chemglyph.render_equation(text, fmt="svg", style="acs1996")
    assert isinstance(svg.data, str) and "<text" not in svg.data
    assert f'width="{svg.width_pt:.2f}pt"' in svg.data
    assert 'source="N2 + 3 H2 &lt;=&gt;[高温][Fe] 2 NH3"' in svg.data
    assert svg.data == chemglyph.render_equation(text, fmt="svg", style="acs1996").data
    png = chemglyph.render_equation(text, fmt="png").data
    assert isinstance(png, bytes) and png.startswith(b"\x89PNG")
    pdf = chemglyph.render_equation(text, fmt="pdf", style="acs1996").data
    page = PdfReader(io.BytesIO(pdf)).pages[0]
    assert float(page.mediabox.width) == pytest.approx(svg.width_pt, abs=0.02)


def test_wrapping() -> None:
    text = "PhBr + PhB(OH)2 ->[Pd(PPh3)4, K2CO3][THF/H2O, 80 °C] Ph-Ph + HOB(OH)2 + HBr"
    wide = chemglyph.render_equation(text, style="acs1996")
    narrow = chemglyph.render_equation(text, style="acs1996", max_width_pt=170)
    assert narrow.width_pt <= 170 + 2 * 2.0 + 0.1 < wide.width_pt
    assert narrow.height_pt > 1.5 * wide.height_pt


@pytest.mark.parametrize(
    "kind", ["forward", "reverse", "equilibrium", "resonance", "equals", "retro"]
)
def test_arrows_span_their_length(kind: str) -> None:
    points = [
        tuple(map(float, pair.split(",")))
        for path in arrow_paths(kind, 24.0, 0.6, 10.0)
        for pair in re.findall(r"-?[\d.]+(?:e-\d+)?,-?[\d.]+(?:e-\d+)?", path)
    ]
    xs, ys = zip(*points, strict=True)
    assert (min(xs), max(xs)) == (pytest.approx(0.0, abs=0.05), pytest.approx(24.0, abs=0.05))
    if kind == "equilibrium":  # upper arrow points right with its barb on top
        assert max(points, key=lambda p: p[0] - p[1])[0] > 12
    assert max(ys) == pytest.approx(-min(ys), abs=0.01)


def test_unknown_options() -> None:
    with pytest.raises(ChemGlyphStyleError):
        chemglyph.render_equation("H2", style="nope")
    with pytest.raises(ChemGlyphRenderError):
        chemglyph.render_equation("H2", fmt="gif")
    with pytest.raises(ChemGlyphRenderError):
        chemglyph.render_equation("H2", max_width_pt=0)


def test_ligand_table_matches_the_structures() -> None:
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula

    structures = {
        "acac": "CC(=O)[CH-]C(C)=O",
        "bpy": "c1ccnc(c1)-c1ccccn1",
        "cod": "C1=CCCC=CCC1",
        "dba": "O=C(C=Cc1ccccc1)C=Cc1ccccc1",
        "dppe": "C(CP(c1ccccc1)c1ccccc1)P(c1ccccc1)c1ccccc1",
        "dppp": "C(CP(c1ccccc1)c1ccccc1)CP(c1ccccc1)c1ccccc1",
        "edta": "C(CN(CC(=O)[O-])CC(=O)[O-])N(CC(=O)[O-])CC(=O)[O-]",
        "en": "NCCN",
        "ox": "[O-]C(=O)C(=O)[O-]",
        "phen": "c1cnc2c(c1)ccc1cccnc12",
        "pin": "CC(C)([O-])C(C)(C)[O-]",
        "py": "c1ccncc1",
    }
    for name, smiles in structures.items():
        expected = re.sub(r"[+-]\d*$", "", CalcMolFormula(Chem.MolFromSmiles(smiles)))
        assert chemglyph.parse_formula(expected).composition == {
            k: Fraction(v) for k, v in LIGANDS[name].items()
        }, name
    # dppf: 1,1'-bis(diphenylphosphino)ferrocene, C34H28FeP2
    assert chemglyph.parse_formula("Fe(C5H4PPh2)2").composition == {
        k: Fraction(v) for k, v in LIGANDS["dppf"].items()
    }


def test_run_is_plain_text_by_default() -> None:
    assert text_runs("rt, overnight") == [Run("rt, overnight")]
