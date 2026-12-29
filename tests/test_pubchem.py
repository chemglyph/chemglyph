"""Online name lookup, with recorded answers. CHEMGLYPH_LIVE=1 asks PubChem itself."""

from __future__ import annotations

import io
import json
import os
import urllib.error
import urllib.parse
from typing import Any

import pytest
from rdkit import Chem

import chemglyph
from chemglyph import name_table, naming, pubchem
from chemglyph.errors import ChemGlyphLookupError, ChemGlyphParseError

MENTHOL = "C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C"
ISOMENTHOL = "C[C@@H]1CC[C@@H]([C@H](C1)O)C(C)C"
GEOSMIN = "C[C@H]1CCC[C@@]2([C@@]1(CCCC2)O)C"
RECORDS = {
    "geosmin": [(29746, GEOSMIN, "Geosmin")],
    "(-)-menthol": [(16666, MENTHOL, "Levomenthol")],
    "two things": [(702, "CCO", "Ethanol"), (887, "CO", "Methanol")],
    "六甲基苯": [(6908, "Cc1c(C)c(C)c(C)c(C)c1C", "Hexamethylbenzene")],
    # a deposited name that belongs to another compound
    "butan-2-ol": [(702, "CCO", "Ethanol")],
}


@pytest.fixture
def asked(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Answer lookups from RECORDS and list the names that would have been sent."""
    names: list[str] = []

    def urlopen(request: Any, timeout: float) -> io.BytesIO:
        assert request.full_url == pubchem.URL
        name = urllib.parse.parse_qs(request.data.decode())["name"][0]
        names.append(name)
        if name not in RECORDS:
            raise urllib.error.HTTPError(request.full_url, 404, "not found", {}, None)  # type: ignore[arg-type]
        rows = [
            {
                "CID": cid,
                "SMILES": smiles,
                "InChIKey": Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)),
                "Title": title,
            }
            for cid, smiles, title in RECORDS[name]
        ]
        return io.BytesIO(json.dumps({"PropertyTable": {"Properties": rows}}).encode())

    monkeypatch.setattr("urllib.request.urlopen", urlopen)
    monkeypatch.setattr(name_table, "lookup", lambda name: None)  # else nothing is asked
    monkeypatch.setattr(pubchem, "_INTERVAL", 0.0)
    monkeypatch.delenv("CHEMGLYPH_ONLINE", raising=False)
    pubchem.lookup.cache_clear()
    yield names
    pubchem.lookup.cache_clear()


@pytest.fixture
def opsin(monkeypatch: pytest.MonkeyPatch) -> dict[str, str]:
    """Stand in for OPSIN, so these tests need no Java."""
    known = {"(-)-menthol": "CC1CCC(C(C)C)C(O)C1", "butan-2-ol": "CCC(C)O", "ethanol": "CCO"}

    def resolve(text: str) -> str:
        if text not in known:
            raise ChemGlyphParseError(f"unknown {text}")
        return known[text]

    monkeypatch.setattr(naming, "_resolve_english", resolve)
    return known


def test_nothing_is_sent_unless_turned_on(asked: list[str], opsin: dict[str, str]) -> None:
    with pytest.raises(ChemGlyphParseError):
        chemglyph.parse_name("geosmin")
    chemglyph.render_molecule(MENTHOL, name="(-)-menthol")
    chemglyph.render_molecule(GEOSMIN, name="geosmin")
    assert asked == []


def test_names_resolved_offline_are_not_sent(asked: list[str], opsin: dict[str, str]) -> None:
    assert chemglyph.resolve_name("ethanol", online=True).source == "opsin"
    assert chemglyph.resolve_name("阿司匹林", online=True).source == "dictionary"
    assert asked == []


def test_names_in_the_table_are_not_sent(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("urllib.request.urlopen", lambda *a, **k: pytest.fail("asked PubChem"))
    assert chemglyph.resolve_name("geosmin", online=True).source == "table"


def test_trivial_name(asked: list[str], opsin: dict[str, str]) -> None:
    found = chemglyph.resolve_name("geosmin", online=True)
    assert (found.source, found.cid, found.origin) == ("pubchem", 29746, "PubChem CID 29746")
    assert Chem.CanonSmiles(found.smiles) == Chem.CanonSmiles(GEOSMIN)
    chemglyph.resolve_name("geosmin", online=True)
    assert asked == ["geosmin"]  # the second answer is remembered


def test_environment_variable(
    asked: list[str], opsin: dict[str, str], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("CHEMGLYPH_ONLINE", "1")
    assert chemglyph.parse_name("geosmin")
    with pytest.raises(ChemGlyphParseError):
        chemglyph.parse_name("geosmin", online=False)
    monkeypatch.setenv("CHEMGLYPH_ONLINE", "0")
    with pytest.raises(ChemGlyphParseError):
        chemglyph.parse_name("geosmin")


def test_chinese_name_without_translator(asked: list[str]) -> None:
    assert chemglyph.resolve_name("六甲基苯", online=True).cid == 6908


@pytest.mark.parametrize(("smiles", "status"), [(MENTHOL, "match"), (ISOMENTHOL, "stereo_differs")])
def test_configuration_of_a_trivial_name(
    asked: list[str], opsin: dict[str, str], smiles: str, status: str
) -> None:
    check = chemglyph.render_molecule(smiles, name="(-)-menthol", online=True).report["name_check"]
    assert (check["status"], check["source"]) == (status, "pubchem")
    assert "CID 16666" in check["detail"]


def test_a_record_of_another_compound_does_not_override_opsin(
    asked: list[str], opsin: dict[str, str]
) -> None:
    found = chemglyph.resolve_name("butan-2-ol", online=True)
    assert (found.smiles, found.source) == ("CCC(C)O", "opsin")
    assert asked == ["butan-2-ol"]


def test_ambiguous_name_lists_the_candidates(asked: list[str], opsin: dict[str, str]) -> None:
    with pytest.raises(ChemGlyphParseError, match="CID 702 Ethanol CCO; CID 887 Methanol CO"):
        chemglyph.parse_name("two things", online=True)


def test_unknown_name(asked: list[str], opsin: dict[str, str]) -> None:
    with pytest.raises(ChemGlyphParseError, match="PubChem has no compound"):
        chemglyph.parse_name("not a chemical", online=True)


@pytest.mark.parametrize(
    "failure",
    [
        urllib.error.HTTPError(pubchem.URL, 503, "busy", {}, None),  # type: ignore[arg-type]
        urllib.error.URLError("no route"),
        TimeoutError("timed out"),
    ],
)
def test_failed_lookup_is_not_reported_as_an_unknown_name(
    asked: list[str], opsin: dict[str, str], monkeypatch: pytest.MonkeyPatch, failure: Exception
) -> None:
    def fail(*args: Any, **kwargs: Any) -> None:
        raise failure

    monkeypatch.setattr("urllib.request.urlopen", fail)
    with pytest.raises(ChemGlyphLookupError):
        chemglyph.parse_name("geosmin", online=True)
    # OPSIN's answer still stands when only the configuration was asked for
    assert chemglyph.resolve_name("(-)-menthol", online=True).source == "opsin"
    result = chemglyph.render_molecule(GEOSMIN, name="geosmin", online=True)
    assert result.report["name_check"]["status"] == "unchecked"


def test_garbled_answer(
    asked: list[str], opsin: dict[str, str], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("urllib.request.urlopen", lambda *a, **k: io.BytesIO(b"<html>"))
    with pytest.raises(ChemGlyphLookupError, match="unexpected answer"):
        chemglyph.parse_name("geosmin", online=True)


@pytest.mark.skipif(not os.environ.get("CHEMGLYPH_LIVE"), reason="asks PubChem over the network")
@pytest.mark.parametrize(
    ("name", "smiles"), [("geosmin", GEOSMIN), ("(-)-menthol", MENTHOL), ("aspirin", None)]
)
def test_live(name: str, smiles: str | None) -> None:
    pubchem.lookup.cache_clear()
    found = chemglyph.resolve_name(name, online=True)
    expected = smiles or "CC(=O)Oc1ccccc1C(=O)O"
    assert Chem.CanonSmiles(found.smiles) == Chem.CanonSmiles(expected)
