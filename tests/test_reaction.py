"""Reaction schemes: scale, layout, routes, checks, and CDXML."""

from __future__ import annotations

import io
import re
from xml.etree import ElementTree as ET

import pytest
from pypdf import PdfReader
from rdkit.Chem import AllChem

import chemglyph
from chemglyph.errors import (
    ChemGlyphParseError,
    ChemGlyphReactionError,
    ChemGlyphRenderError,
    ChemGlyphStyleError,
)

ASPIRIN = {
    "steps": [
        {
            "reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"],
            "products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "1"}],
            "conditions": {"above": "H2SO4 (cat.)", "below": "rt, 15 min"},
            "yield": "89%",
        }
    ],
    "style": "acs1996",
}
PROLINE = "O=C(O)[C@@H]1CCCN1"
BOC_PROLINE = "CC(C)(C)OC(=O)N1CCC[C@H]1C(=O)O"
BOC_PROLINOL = "CC(C)(C)OC(=O)N1CCC[C@H]1CO"
DHEA = "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CCC2=O"
DIONE = "C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@]34C)[C@@H]1CCC2=O"


def _step(*sides: list, **more) -> dict:
    return {"reactants": sides[0], "products": sides[1], **more}


def _group_count(svg: str, kind: str) -> int:
    return svg.count(f'<g class="chemglyph-{kind}">')


def _bond_lengths(svg: str) -> list[float]:
    """Lengths in points of the single, unlabelled ring bonds of every structure."""
    found = re.findall(r'class="bond-\d+ [^"]*"[^>]*d="M (\S+),(\S+) L (\S+),(\S+)"', svg)
    found += re.findall(r'd="M (\S+),(\S+) L (\S+),(\S+)"[^>]*class="bond-\d+', svg)
    return [
        ((float(a) - float(c)) ** 2 + (float(b) - float(d)) ** 2) ** 0.5 / 10
        for a, b, c, d in found
    ]


def test_one_step() -> None:
    result = chemglyph.render_scheme(ASPIRIN)
    svg = result.data
    assert (_group_count(svg, "species"), _group_count(svg, "plus")) == (3, 1)
    assert svg.count("chemglyph-arrow-forward") == 2  # shaft and head
    assert svg.count("chemglyph-condition") > 20  # one outline per letter
    assert "<text" not in svg and "transform" not in svg
    assert result.report["verified"] and not result.warnings
    assert chemglyph.render_reaction(ASPIRIN) == svg


def test_every_structure_has_the_same_scale() -> None:
    # a large and a small molecule; the 0.1 renderer fitted each to a canvas
    spec = {"steps": [_step([DHEA], ["C1CCCCC1"])], "style": "acs1996"}
    lengths = _bond_lengths(chemglyph.render_reaction(spec))
    assert max(lengths) == pytest.approx(14.4, abs=0.6)
    assert sum(1 for length in lengths if abs(length - 14.4) < 0.3) > 10


def test_png_and_pdf() -> None:
    png = chemglyph.render_scheme(ASPIRIN, "png", dpi=100)
    assert png.data.startswith(b"\x89PNG")
    pdf = chemglyph.render_scheme(ASPIRIN, "pdf")
    page = PdfReader(io.BytesIO(pdf.data)).pages[0]
    assert float(page.mediabox.width) == pytest.approx(pdf.width_pt, abs=0.02)


def test_missing_atoms_are_reported() -> None:
    (step,) = chemglyph.render_scheme(ASPIRIN).report["steps"]
    assert step["only_in_reactants"] == "C2H4O2"  # acetic acid
    assert step["only_in_products"] == ""
    assert step["balanced"] is False
    spec = {
        "steps": [
            _step(
                [{"structure": "[H][H]", "coefficient": 2}, "O=O"],
                [{"structure": "O", "coefficient": 2}],
            )
        ]
    }
    (step,) = chemglyph.render_scheme(spec).report["steps"]
    assert step["balanced"] is True


def test_route_draws_an_intermediate_once() -> None:
    spec = {"steps": [_step([PROLINE], [BOC_PROLINE]), _step([BOC_PROLINE], [BOC_PROLINOL])]}
    svg = chemglyph.render_reaction(spec)
    assert _group_count(svg, "species") == 3
    assert _group_count(svg, "arrow") == 2


def test_unrelated_step_starts_a_new_row() -> None:
    spec = {"steps": [_step(["CCO"], ["CC=O"]), _step(["CCC"], ["C=CC"])]}
    result = chemglyph.render_scheme(spec)
    assert result.report["rows"] == 2
    assert _group_count(result.data, "species") == 4


def test_rows_break_after_an_arrow_and_fit() -> None:
    steps = [_step([PROLINE], [BOC_PROLINE]), _step([BOC_PROLINE], [BOC_PROLINOL])]
    spec = {"steps": steps, "layout": {"max_width_pt": 240}}
    result = chemglyph.render_scheme(spec)
    assert result.report["rows"] == 2
    assert result.width_pt <= 240 + 5
    assert _group_count(result.data, "species") == 3
    result = chemglyph.render_scheme({"steps": steps, "layout": {"max_width_pt": 50}})
    assert any("wide" in warning for warning in result.warnings)


def test_align_arrows() -> None:
    steps = [_step(["CCO"], ["CC=O"]), _step(["c1ccc2ccccc2c1"], ["C1CCC2CCCCC2C1"])]
    svg = chemglyph.render_reaction({"steps": steps, "layout": {"align": "arrow"}})
    starts = re.findall(r'<path class="chemglyph-arrow [^"]*" d="M (\S+),', svg)
    assert starts[0] == starts[2]  # shafts of the two rows; the heads lie between


def test_skeleton_keeps_its_orientation() -> None:
    from chemglyph.reaction import _draw_structures, _fit, _orient, _parse_steps, _shared_atoms

    steps = _parse_steps([_step([DHEA], [DIONE])])
    options = {"style": "acs1996", "abbreviate": False, "online": False}
    drawn = _draw_structures(steps, options)
    _orient(steps, drawn, options)
    first, second = (result._parts["mol"] for result, _ in drawn.values())
    pairs = _shared_atoms(second, first)
    assert len(pairs) >= 20
    ours = second.GetConformer().GetPositions()[[a for a, _ in pairs], :2]
    theirs = first.GetConformer().GetPositions()[[b for _, b in pairs], :2]
    turn, misfit = _fit(ours, theirs)
    assert misfit < 0.35
    assert turn[0, 0] > 0.97 and turn[1, 1] > 0.97  # no rotation, no mirror


def test_given_coordinates_are_not_turned() -> None:
    from rdkit import Chem

    mol = Chem.MolFromSmiles("OC(=O)c1ccccc1O")
    AllChem.Compute2DCoords(mol)
    block = Chem.MolToMolBlock(mol)
    spec = {"steps": [_step(["OC(=O)c1ccccc1"], [block])], "style": "acs1996"}
    result = chemglyph.render_scheme(spec)
    assert result.report["structures"][1]["layout"]["method"] == "input"


@pytest.mark.parametrize("arrow", ["forward", "equilibrium", "resonance", "retro"])
def test_arrow_kinds(arrow: str) -> None:
    svg = chemglyph.render_reaction({"steps": [_step(["CCO"], ["CC=O"], arrow=arrow)]})
    assert f"chemglyph-arrow-{arrow}" in svg


def test_text_species_and_chinese_conditions() -> None:
    spec = {
        "steps": [
            _step(
                ["CC(=O)O", "CCO"],
                ["CC(=O)OCC", {"text": "H2O"}],
                arrow="equilibrium",
                conditions={"above": "浓H2SO4", "below": "Δ"},
            )
        ]
    }
    result = chemglyph.render_scheme(spec)
    assert _group_count(result.data, "species") == 4
    assert result.report["steps"][0]["balanced"] is None  # H2O is only text here


def test_long_conditions_break_at_commas() -> None:
    conditions = {"above": "Pd(PPh3)4 (5 mol%), K2CO3 (2 equiv), THF, H2O, 80 °C, 12 h"}
    spec = {"steps": [_step(["Brc1ccccc1"], ["c1ccc(cc1)-c1ccccc1"], conditions=conditions)]}
    wide = chemglyph.render_scheme(spec)
    conditions["above"] = "x"
    assert wide.width_pt - chemglyph.render_scheme(spec).width_pt < 110


def test_name_is_checked() -> None:
    spec = {"steps": [_step(["CCO"], [{"structure": "CC=O", "name": "阿司匹林"}])]}
    result = chemglyph.render_scheme(spec)
    assert any(w.startswith("step 1, product 1: structure does not match") for w in result.warnings)


def test_cdxml_is_a_reaction() -> None:
    document = chemglyph.render_scheme(ASPIRIN, "cdxml").data
    (reaction,) = AllChem.ReactionsFromCDXMLBlock(document)
    AllChem.SanitizeRxn(reaction)
    reactants, products = (
        {AllChem.MolToSmiles(AllChem.RemoveHs(m)) for m in side}
        for side in (reaction.GetReactants(), reaction.GetProducts())
    )
    assert reactants == {"O=C(O)c1ccccc1O", "CC(=O)OC(C)=O"}
    assert products == {"CC(=O)Oc1ccccc1C(=O)O"}
    page = ET.fromstring(document).find("page")
    assert page.find("graphic").attrib["ArrowType"] == "FullHead"
    texts = ["".join(s.text for s in t.findall("s")) for t in page.findall("t")]
    assert {"H2SO4 (cat.)", "rt, 15 min\n89%", "1", "+"} <= set(texts)


def test_cdxml_route_shares_the_intermediate() -> None:
    spec = {
        "steps": [_step([PROLINE], [BOC_PROLINE]), _step([BOC_PROLINE], [BOC_PROLINOL])],
        "abbreviate": True,
    }
    page = ET.fromstring(chemglyph.render_scheme(spec, "cdxml").data).find("page")
    first, second = page.iter("step")
    assert first.attrib["ReactionStepProducts"] == second.attrib["ReactionStepReactants"]
    ids = {e.attrib["id"] for e in page.iter() if "id" in e.attrib}
    for step in (first, second):
        for key, value in step.attrib.items():
            if key != "id":
                assert set(value.split()) <= ids


@pytest.mark.parametrize(
    ("spec", "error", "message"),
    [
        ({"steps": []}, ChemGlyphReactionError, "non-empty"),
        ({}, ChemGlyphReactionError, "non-empty"),
        ({"steps": [_step(["O"], ["O"], arrow="wavy")]}, ChemGlyphReactionError, "arrow"),
        ({"steps": [_step(["O"], [])]}, ChemGlyphReactionError, r"steps\[0\]\.products"),
        ({"steps": [_step(["O"], [{}])]}, ChemGlyphReactionError, "structure"),
        ({"steps": [_step(["O"], [{"smiles": "O"}])]}, ChemGlyphReactionError, "smiles"),
        ({"steps": [_step(["O"], ["c1ccc"])]}, ChemGlyphParseError, "step 1, product 1"),
        ({"steps": [_step(["O"], ["O"])], "style": "x"}, ChemGlyphStyleError, "style"),
        (
            {"steps": [_step(["O"], ["O"])], "layout": {"max_width_pt": 0}},
            ChemGlyphReactionError,
            "positive",
        ),
    ],
)
def test_errors(spec: dict, error: type[Exception], message: str) -> None:
    with pytest.raises(error, match=message):
        chemglyph.render_scheme(spec)


def test_unknown_format() -> None:
    with pytest.raises(ChemGlyphRenderError):
        chemglyph.render_scheme(ASPIRIN, "gif")
