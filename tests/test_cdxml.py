"""CDXML output, read back with RDKit and with Indigo's independent reader."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from xml.etree import ElementTree as ET

import pytest
from rdkit import Chem

import chemglyph
from chemglyph.metadata import identity

CORPUS = Path(__file__).parent.parent / "benchmarks" / "corpus.csv"
STRUCTURES = {row["name"]: row["smiles"] for row in csv.DictReader(CORPUS.open())}
SAMPLE = sorted(STRUCTURES)[::7] + ["hemin", "porphine", "azobenzene", "chlorophyll a", "morphine"]
# Indigo takes a labelled carbon (CH3-, 13CH4) for a nickname, ignores the wavy
# bond beside a double bond, and gives ring double bonds a geometry.
INDIGO_LIMITS = {"azobenzene", "beta-damascone", "chlorophyll a", "hemin", "porphine"}


def _cdxml(smiles: str, **options) -> str:
    result = chemglyph.render_molecule(smiles, style="acs1996", fmt="cdxml", **options)
    assert result.report["checks"]["cdxml_reads_back"], result.warnings
    assert isinstance(result.data, str)
    return result.data


@pytest.mark.parametrize("name", SAMPLE)
def test_reads_back(name: str) -> None:
    indigo = pytest.importorskip("indigo").Indigo()
    inchi = pytest.importorskip("indigo.inchi").IndigoInchi(indigo)
    document = _cdxml(STRUCTURES[name], number="1a")
    if name in INDIGO_LIMITS or re.search(r"\[(?!C@|C\])\d*C[H\d+@-]*[+-]?\]", STRUCTURES[name]):
        return
    read = inchi.getInchiKey(inchi.getInchi(indigo.loadMolecule(document)))
    assert read == identity(Chem.MolFromSmiles(STRUCTURES[name]))["inchikey"]


def test_document_has_the_acs_settings() -> None:
    root = ET.fromstring(_cdxml("CCO"))
    wanted = {
        "BondLength": "14.4",
        "LineWidth": "0.6",
        "BoldWidth": "2",
        "HashSpacing": "2.5",
        "MarginWidth": "1.6",
        "BondSpacing": "18",
        "LabelSize": "10",
        "LabelFace": "96",
    }
    assert {key: root.attrib[key] for key in wanted} == wanted
    assert root.find("fonttable/font").attrib["name"] == "Arial"


def test_bonds_have_the_profile_length() -> None:
    root = ET.fromstring(_cdxml("CCO"))
    at = {n.attrib["id"]: tuple(map(float, n.attrib["p"].split())) for n in root.iter("n")}
    for bond in root.iter("b"):
        (x1, y1), (x2, y2) = at[bond.attrib["B"]], at[bond.attrib["E"]]
        assert ((x1 - x2) ** 2 + (y1 - y2) ** 2) ** 0.5 == pytest.approx(14.4, abs=0.02)


def _labels(document: str) -> list[tuple[str, str]]:
    root = ET.fromstring(document)
    return [
        (t.find("s").text, t.attrib.get("LabelJustification", ""))
        for n in root.iter("n")
        for t in n.findall("t")
    ]


def test_labels_turn_away_from_their_bond() -> None:
    assert sorted(_labels(_cdxml("OCCO"))) == [("HO", "Right"), ("OH", "Left")]
    assert ("NH2", "Left") in _labels(_cdxml("NCCN")) and ("H2N", "Right") in _labels(
        _cdxml("NCCN")
    )
    assert sorted(_labels(_cdxml("[NH4+].[Cl-]"))) == [("Cl-", "Left"), ("NH4+", "Left")]


def test_wedges_begin_at_the_stereocentre() -> None:
    root = ET.fromstring(_cdxml("C[C@H](N)C(=O)O"))
    shown = [b for b in root.iter("b") if "Display" in b.attrib]
    assert [b.attrib["Display"] for b in shown][0] in ("WedgeBegin", "WedgedHashBegin")
    degree = [b for b in root.iter("b") if shown[0].attrib["B"] in (b.attrib["B"], b.attrib["E"])]
    assert len(degree) == 3


def test_abbreviation_expands() -> None:
    document = _cdxml("CC(C)(C)OC(=O)N1CCCC1", abbreviate=True)
    assert "Boc" in [text for text, _ in _labels(document)]
    root = ET.fromstring(document)
    (nickname,) = [n for n in root.iter("n") if n.attrib.get("NodeType") == "Fragment"]
    inside = nickname.find("fragment")
    assert len([n for n in inside.findall("n") if "NodeType" not in n.attrib]) == 7
    assert [n.attrib.get("NodeType") for n in inside.findall("n")].count(
        "ExternalConnectionPoint"
    ) == 1


def test_number_colours_and_isotopes() -> None:
    root = ET.fromstring(_cdxml("OCC", number="12a"))
    (caption,) = root.findall("page/t")
    assert (caption.find("s").text, caption.find("s").attrib["face"]) == ("12a", "1")
    screen = chemglyph.render_molecule("OCC", style="screen", fmt="cdxml").data
    assert '<color r="1" g="0.05098" b="0.05098"/>' in screen
    assert _labels(_cdxml("[2H]C([2H])([2H])O"))
    assert 'Isotope="13"' in _cdxml("[13CH4]")


def test_ids_are_unique() -> None:
    document = _cdxml(STRUCTURES["morphine"], number="1")
    page = ET.fromstring(document).find("page")
    ids = [e.attrib["id"] for e in page.iter() if "id" in e.attrib]
    assert len(ids) == len(set(ids)) > 40
