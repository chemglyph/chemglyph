"""Mechanisms: the electron count, the comparison with the next frame, and the drawing."""

from __future__ import annotations

import re

import numpy as np
import pytest
from rdkit import Chem

import chemglyph
from chemglyph.errors import ChemGlyphParseError, ChemGlyphReactionError
from chemglyph.mechanism import _compose, _distance, _draw, _orient, _parse_frames, _route
from chemglyph.profiles import PROFILES


def arrows(*pairs) -> list[dict]:
    return [
        {"from": p[0], "to": p[1], **({"electrons": p[2]} if len(p) == 3 else {})} for p in pairs
    ]


# Textbook mechanisms, each as one call. Every step must follow from its arrows.
TEXTBOOK = {
    "SN2": [
        {"species": ["[OH-:1]", "[CH3:2][Br:3]"], "arrows": arrows((1, 2), ([2, 3], 3))},
        {"species": ["CO", "[Br-]"]},
    ],
    "SN1": [
        {"species": ["C[C:1](C)(C)[Br:2]"], "arrows": arrows(([1, 2], 2))},
        {"species": ["C[C+:1](C)C", "[OH2:3]"], "arrows": arrows((3, 1))},
        {
            "species": ["CC(C)(C)[O+:3]([H:4])[H]", "[OH2:5]"],
            "arrows": arrows((5, 4), ([3, 4], 3)),
        },
        {"species": ["CC(C)(C)O", "[OH3+]"]},
    ],
    "E2": [
        {
            "species": ["CC[O-:1]", "[H:2][CH:3](C)[CH2:4][Br:5]"],
            "arrows": arrows((1, 2), ([2, 3], [3, 4]), ([4, 5], 5)),
        },
        {"species": ["CCO", "CC=C", "[Br-]"]},
    ],
    "HBr addition": [
        {
            "species": ["C[CH:1]=[CH2:2]", "[H:3][Br:4]"],
            "arrows": arrows(([1, 2], 3), ([3, 4], 4)),
        },
        {"species": ["C[CH+:1]C", "[Br-:4]"], "arrows": arrows((4, 1))},
        {"species": ["CC(Br)C"]},
    ],
    "nitration": [
        {
            "species": ["[cH:1]1[cH:2]cccc1", "[O:4]=[N+:3]=O"],
            "arrows": arrows(([1, 2], 3), ([3, 4], 4)),
        },
        {
            "species": ["[CH+:1]1[C:2]([H:5])([N+](=O)[O-])C=CC=C1", "[OH2:6]"],
            "arrows": arrows((6, 5), ([2, 5], [1, 2])),
        },
        {"species": ["O=[N+]([O-])c1ccccc1", "[OH3+]"]},
    ],
    "saponification": [
        {"species": ["[OH-:1]", "C[C:2](=[O:3])OCC"], "arrows": arrows((1, 2), ([2, 3], 3))},
        {"species": ["C[C:2]([O-:3])(O)[O:4]CC"], "arrows": arrows((3, [2, 3]), ([2, 4], 4))},
        {"species": ["CC(=O)[O:1][H:5]", "CC[O-:4]"], "arrows": arrows((4, 5), ([1, 5], 1))},
        {"species": ["CC(=O)[O-]", "CCO"]},
    ],
    "aldol": [
        {
            "species": ["[OH-:1]", "[H:2][CH2:3][CH:4]=[O:5]"],
            "arrows": arrows((1, 2), ([2, 3], [3, 4]), ([4, 5], 5)),
        },
        {
            "species": ["[CH2:3]=[CH:4][O-:5]", "C[CH:6]=[O:7]"],
            "arrows": arrows((5, [4, 5]), ([3, 4], 6), ([6, 7], 7)),
        },
        {"species": ["CC([O-:7])CC=O", "[H:9][OH:8]"], "arrows": arrows((7, 9), ([8, 9], 8))},
        {"species": ["CC(O)CC=O", "[OH-]"]},
    ],
    "Diels-Alder": [
        {
            "species": ["[CH2:1]=[CH:2][CH:3]=[CH2:4]", "[CH2:5]=[CH:6]C=O"],
            "arrows": arrows(([1, 2], [2, 3]), ([3, 4], [4, 5]), ([5, 6], [1, 6])),
        },
        {"species": ["C1C=CCC(C=O)C1"]},
    ],
    "Claisen rearrangement": [
        {
            "species": ["[CH2:1]=[CH:2][O:3][CH2:4][CH:5]=[CH2:6]"],
            "arrows": arrows(([1, 2], [1, 6]), ([5, 6], [4, 5]), ([3, 4], [2, 3])),
        },
        {"species": ["O=CCCC=C"]},
    ],
    "radical chlorination": [
        {"species": ["[Cl:1][Cl:2]"], "arrows": arrows(([1, 2], 1, 1), ([1, 2], 2, 1))},
        {
            "species": ["[Cl:1]", "[H:3][CH3:4]"],
            "arrows": arrows((1, [1, 3], 1), ([3, 4], [1, 3], 1), ([3, 4], 4, 1)),
        },
        {
            "species": ["[CH3:4]", "[Cl:5][Cl:6]"],
            "arrows": arrows((4, [4, 5], 1), ([5, 6], [4, 5], 1), ([5, 6], 6, 1)),
        },
        {"species": ["CCl", "[Cl]"]},
    ],
    "hydride reduction": [
        {
            "species": ["[BH3-:1][H:2]", "C[C:3](=[O:4])C"],
            "arrows": arrows(([1, 2], 3), ([3, 4], 4)),
        },
        {"species": ["CC([O-])C", "B"]},
    ],
    "Baeyer-Villiger": [
        {
            "species": ["[CH3:1][C:2](c1ccccc1)([O:3][H:7])[O:4][O:5]C(C)=O"],
            "arrows": arrows((3, [2, 3]), ([2, 1], 4), ([4, 5], 5)),
        },
        {"species": ["C[O]C(=[OH+])c1ccccc1", "CC(=O)[O-]"]},
    ],
}


@pytest.mark.parametrize("name", TEXTBOOK)
def test_textbook_mechanism_follows_from_its_arrows(name: str) -> None:
    result = chemglyph.render_mechanism({"frames": TEXTBOOK[name], "style": "acs1996"})
    statuses = [step["status"] for step in result.report["steps"]]
    assert statuses == ["agrees"] * (len(statuses) - 1) + ["last"]
    assert result.report["verified"]
    drawn = len(re.findall('class="chemglyph-curved"', result.data))
    assert drawn == sum(len(frame.get("arrows", [])) for frame in TEXTBOOK[name])


def _composed(raw: dict, style: str = "acs1996"):
    frame = _parse_frames([raw])[0]
    _orient(frame, [])
    for species in frame.species:
        _draw(species, PROFILES[style], "x")
    _compose(frame, PROFILES[style], True)
    return frame


@pytest.mark.parametrize("name", TEXTBOOK)
def test_curved_arrows_keep_clear_of_labels(name: str) -> None:
    from chemglyph.engine import UNITS_PER_PT, _flatten
    from chemglyph.mechanism import _bezier

    for raw in TEXTBOOK[name]:
        if not raw.get("arrows"):
            continue
        frame = _composed(raw)
        labels = re.findall(r'<path class="atom-\d+" d="([^"]+)"', frame.item.shapes)
        edges = np.array([s for d in labels for s in _flatten(d)]) / UNITS_PER_PT
        for curve in frame.curves:
            path = _bezier(curve.points[None], np.linspace(0.0, 1.0, 60))[0]
            if len(edges):
                assert _distance(path, edges).min() > 0.6, name


def test_missing_leaving_group_arrow_is_caught() -> None:
    frames = [
        {"species": ["[OH-:1]", "[CH3:2][Br:3]"], "arrows": arrows((1, 2))},
        {"species": ["CO", "[Br-]"]},
    ]
    result = chemglyph.render_mechanism({"frames": frames})
    assert result.report["steps"][0]["status"] == "impossible"
    assert any("C:2 would have 10 electrons" in warning for warning in result.warnings)


@pytest.mark.parametrize(
    ("species", "arrow", "message"),
    [
        (["[NH4+:1]", "[OH-:2]"], (1, 2), "no lone pair"),
        (["[CH3:1][CH3:2]", "[H+:3]"], ([1, 3], 3), "no bond"),
        (["[CH3:1][Cl:2]"], ([1, 2], 2, 1), "missing its partner"),
        (["C[N+:1](C)(C)C", "[OH-:2]"], (2, 1), "10 electrons"),
    ],
)
def test_impossible_arrows_are_explained(species: list[str], arrow: tuple, message: str) -> None:
    result = chemglyph.render_mechanism({"frames": [{"species": species, "arrows": arrows(arrow)}]})
    step = result.report["steps"][0]
    assert step["status"] == "impossible" and message in step["detail"]


def test_wrong_product_is_reported_with_what_the_arrows_give() -> None:
    frames = [
        {"species": ["[OH-:1]", "[CH3:2][Br:3]"], "arrows": arrows((1, 2), ([2, 3], 3))},
        {"species": ["CBr", "[OH-]"]},
    ]
    result = chemglyph.render_mechanism({"frames": frames})
    step = result.report["steps"][0]
    assert step["status"] == "differs" and "give CO + [Br-]" in step["detail"]


def test_left_out_byproduct_and_new_reagent_are_only_notes() -> None:
    result = chemglyph.render_mechanism({"frames": TEXTBOOK["SN1"]})
    step = result.report["steps"][0]
    assert step["status"] == "agrees"
    assert "not shown in the next frame: [Br-]" in step["detail"]
    assert "new in the next frame: O" in step["detail"]
    assert not any("[Br-]" in warning for warning in result.warnings)


def test_metals_are_drawn_but_not_counted() -> None:
    frames = [{"species": ["[Pd:1]", "[Br:2]c1ccccc1"], "arrows": arrows((1, 2))}]
    result = chemglyph.render_mechanism({"frames": frames})
    assert result.report["steps"][0]["status"] == "unchecked"


def test_diene_and_dienophile_face_each_other() -> None:
    frame = _composed(TEXTBOOK["Diels-Alder"][0])
    from chemglyph.mechanism import _centre

    # The new bonds are sides of a hexagon, pulled apart: the diene is s-cis.
    slopes = []
    for a, b in ((4, 5), (1, 6)):
        gap = _centre(frame, [b]) - _centre(frame, [a])
        slopes.append(gap[1])
        assert 14.0 < gap[0] < 32.0
    assert abs(sum(slopes)) < 0.5 and abs(slopes[0]) < 7.5


def test_elimination_is_drawn_anti() -> None:
    from chemglyph.mechanism import _centre

    frame = _composed(TEXTBOOK["E2"][0])
    h, c1, c2, br = (_centre(frame, [n]) for n in (2, 3, 4, 5))
    axis = c2 - c1
    side = [axis[0] * (p - c1)[1] - axis[1] * (p - c1)[0] for p in (h, br)]
    assert side[0] * side[1] < 0


def test_aromatic_double_bond_is_where_the_arrow_starts() -> None:
    for pair in ([1, 2], [2, 1]):
        frame = _parse_frames(
            [{"species": ["c1c[cH:1][cH:2]cc1", "[Br+:3]"], "arrows": arrows((pair, 3))}]
        )[0]
        _orient(frame, [])
        species = frame.species[0]
        bond = species.mol.GetBondBetweenAtoms(species.maps[1], species.maps[2])
        assert bond.GetBondType() == Chem.BondType.DOUBLE


def test_drawing_is_reproducible_and_every_format_works() -> None:
    spec = {"frames": TEXTBOOK["aldol"], "style": "screen"}
    assert chemglyph.render_mechanism(spec).data == chemglyph.render_mechanism(spec).data
    assert chemglyph.render_mechanism(spec, "png").data[:4] == b"\x89PNG"
    assert chemglyph.render_mechanism(spec, "pdf").data[:5] == b"%PDF-"


def test_cdxml_has_structures_and_editable_curves() -> None:
    result = chemglyph.render_mechanism({"frames": TEXTBOOK["saponification"]}, "cdxml")
    curves = re.findall(r"<curve [^>]*CurvePoints=\"([^\"]+)\"", result.data)
    assert len(curves) == 6 and all(len(points.split()) == 12 for points in curves)
    assert result.data.count('SymbolType="Electron"') == 6
    found = {Chem.MolToSmiles(Chem.RemoveHs(m)) for m in Chem.MolsFromCDXML(result.data)}
    assert {"[OH-]", "CCOC(C)=O", "CCOC(C)([O-])O", "CC(=O)O", "CC[O-]"} <= found


def test_fishhooks_have_half_heads() -> None:
    result = chemglyph.render_mechanism({"frames": TEXTBOOK["radical chlorination"]}, "cdxml")
    heads = re.findall(r'ArrowheadHead="(\w+)"', result.data)
    assert len(heads) == 8 and set(heads) <= {"HalfLeft", "HalfRight"}


def test_labels_brackets_and_text_species() -> None:
    frames = [
        {
            "species": ["C[C:1](=[O:2])[O-:3]", {"text": "Na+"}],
            "arrows": arrows((3, [1, 3]), ([1, 2], 2)),
            "arrow": "resonance",
            "brackets": True,
            "label": "carboxylate",
        },
        {"species": ["CC([O-])=O"], "superscript": "‡"},
    ]
    data = chemglyph.render_mechanism({"frames": frames}).data
    assert data.count("chemglyph-bracket") == 4
    assert "chemglyph-label" in data and "chemglyph-superscript" in data


@pytest.mark.parametrize(
    ("frame", "message"),
    [
        ({"species": ["[OH-:1]"], "arrows": [{"from": 1, "to": 7}]}, "no atom of this frame"),
        ({"species": ["[OH-:1]", "[CH3:1]Br"]}, "more than once"),
        ({"species": ["[OH-:1]"], "arrows": [{"from": 1, "to": 1}]}, "starts where it ends"),
        ({"species": ["[OH-:1]"], "arrows": [{"from": "O", "to": 1}]}, "atom-map number"),
        ({"species": []}, "non-empty"),
        ({"species": ["C"], "arrow": "sideways"}, "arrow must be one of"),
        ({"species": ["C"], "curly": []}, "unknown fields"),
    ],
)
def test_bad_specs_say_where_and_why(frame: dict, message: str) -> None:
    with pytest.raises(ChemGlyphReactionError, match=message):
        chemglyph.render_mechanism({"frames": [frame]})


def test_unreadable_structure_names_its_place() -> None:
    with pytest.raises(ChemGlyphParseError, match=r"frames\[0\].species\[1\]"):
        chemglyph.render_mechanism({"frames": [{"species": ["C", "c1cc"]}]})


def test_routing_without_arrows() -> None:
    frame = _parse_frames([{"species": ["CCO"]}])[0]
    assert _route(frame, np.zeros((1, 4)), PROFILES["screen"], True) == []


def test_white_background_reaches_every_edge() -> None:
    from io import BytesIO

    image = pytest.importorskip("PIL.Image")
    scheme = {"steps": [{"reactants": ["CCO"], "products": ["CC=O"]}]}
    white = {"fmt": "png", "transparent": False}
    for data in (
        chemglyph.render_molecule("CC(=O)Oc1ccccc1C(=O)O", style="textbook", **white).data,
        chemglyph.render_equation("N2 + 3 H2 <=> 2 NH3", **white).data,
        chemglyph.render_scheme(scheme, **white).data,
        chemglyph.render_mechanism({"frames": TEXTBOOK["aldol"]}, **white).data,
    ):
        alpha = np.array(image.open(BytesIO(data)).convert("RGBA"))[..., 3]
        assert alpha.min() == 255
