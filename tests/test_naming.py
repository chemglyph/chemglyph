"""Name-to-structure conversion tests (see §8 of the specification)."""

from __future__ import annotations

import os
import shutil

import pytest
from rdkit import Chem

import chemglyph
from chemglyph import name_table
from chemglyph.errors import ChemGlyphDependencyError, ChemGlyphParseError
from chemglyph.zh_dict import ZH_NAMES


def _opsin_available() -> bool:
    try:
        import py2opsin  # noqa: F401
    except ImportError:
        return False
    return shutil.which("java") is not None


needs_opsin = pytest.mark.skipif(not _opsin_available(), reason="needs py2opsin and Java")


@pytest.mark.skipif("CI" not in os.environ, reason="only CI must have OPSIN")
def test_ci_has_opsin() -> None:
    # The name tests were skipped everywhere for months while the call into
    # py2opsin was wrong. CI must run them.
    assert _opsin_available()


def test_chinese_name_in_builtin_dictionary() -> None:
    assert chemglyph.parse_name("阿司匹林") == "CC(=O)Oc1ccccc1C(=O)O"


def test_chinese_name_not_in_dictionary_raises_notimplemented() -> None:
    with pytest.raises(NotImplementedError, match="built-in name table"):
        chemglyph.parse_name("某未知化合物")


@needs_opsin
def test_translator_hook_resolves_chinese_name() -> None:
    smiles = chemglyph.parse_name("某未知化合物", translator=lambda _: "hexamethylbenzene")
    assert smiles == "Cc1c(C)c(C)c(C)c(C)c1C"


def test_translator_returning_chinese_is_rejected() -> None:
    with pytest.raises(ChemGlyphParseError, match="another Chinese"):
        chemglyph.parse_name("某未知化合物", translator=lambda _: "另一未知物")


def test_dictionary_entries_are_valid() -> None:
    for zh, stored in ZH_NAMES.items():
        mol = Chem.MolFromSmiles(stored)
        assert mol is not None, zh
        assert chemglyph.parse_name(zh) == Chem.MolToSmiles(mol)


def test_hydrochloric_acid_is_hcl_not_chloride() -> None:
    assert chemglyph.parse_name("盐酸") == "Cl"


def test_empty_name_rejected() -> None:
    with pytest.raises(ChemGlyphParseError):
        chemglyph.parse_name("   ")


def test_dependency_error_without_java(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("chemglyph.naming.shutil.which", lambda _: None)
    with pytest.raises(ChemGlyphDependencyError, match="Java"):
        chemglyph.parse_name("4-ethyl-3-nitrobenzoic acid")


@needs_opsin
def test_english_name_resolution(tmp_path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    assert chemglyph.parse_name("2-acetoxybenzoic acid") == "CC(=O)Oc1ccccc1C(=O)O"
    assert not list(tmp_path.iterdir())  # nothing left in the working directory


@needs_opsin
def test_unknown_english_name_is_a_parse_error() -> None:
    with pytest.raises(ChemGlyphParseError, match="Could not resolve"):
        chemglyph.parse_name("definitely not a chemical")


MENTHOL = "C[C@@H]1CC[C@H]([C@@H](C1)O)C(C)C"
ISOMENTHOL = "C[C@@H]1CC[C@@H]([C@H](C1)O)C(C)C"
MENTHOL_NAME = "(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexan-1-ol"


@needs_opsin
@pytest.mark.parametrize(
    ("smiles", "name", "status"),
    [
        (MENTHOL, MENTHOL_NAME, "match"),
        (ISOMENTHOL, MENTHOL_NAME, "stereo_differs"),
        (MENTHOL, "(-)-menthol", "match"),
        (ISOMENTHOL, "(-)-menthol", "stereo_differs"),
        # "menthol" says no configuration: neither isomer may be called a
        # match, and the right one may not be called wrong.
        (MENTHOL, "menthol", "stereo_unchecked"),
        (MENTHOL, "5-methyl-2-(propan-2-yl)cyclohexan-1-ol", "stereo_unchecked"),
        ("CC(C)CC(C)O", "menthol", "mismatch"),
        ("CC(=O)[O-]", "acetic acid", "stereo_differs"),  # charge state
        ("Cn1c(=O)c2c(ncn2C)n(C)c1=O", "caffeine", "match"),
    ],
)
def test_name_check_against_english_names(smiles: str, name: str, status: str) -> None:
    result = chemglyph.render_molecule(smiles, name=name)
    assert result.report["name_check"]["status"] == status
    assert bool(result.warnings) == (status != "match")


@pytest.mark.parametrize(
    ("name", "smiles"),
    [
        ("aspirin", "CC(=O)Oc1ccccc1C(=O)O"),
        ("Geosmin", "C[C@H]1CCC[C@@]2([C@@]1(CCCC2)O)C"),
        ("(\u2212)-Menthol", MENTHOL),
        ("ammonia", "N"),
        ("water", "O"),
        ("limonene", "CC1=CCC(CC1)C(C)=C"),
        ("(R)-limonene", "CC1=CC[C@@H](CC1)C(C)=C"),
        ("Iso E Super", "CC(=O)[C@@]1(C)CC2=C(CCCC2(C)C)C[C@@H]1C"),
        ("柠檬烯", "CC1=CCC(CC1)C(C)=C"),
        ("石竹烯", None),
        ("水楊酸", "OC(=O)c1ccccc1O"),
        ("水杨酸", "OC(=O)c1ccccc1O"),
    ],
)
def test_table_knows_common_names(name: str, smiles: str | None) -> None:
    found = chemglyph.resolve_name(name)
    assert found.source == "table" and found.record in found.origin.replace(
        "Wikidata ", ""
    ).replace("PubChem CID ", "CID")
    if smiles:
        assert found.smiles == Chem.CanonSmiles(smiles)


def test_table_is_well_formed() -> None:
    table = name_table._table()
    assert len(table) > 100_000
    for name, (smiles, record) in list(table.items())[::97]:
        assert name == name_table.normalize(name)
        assert Chem.MolFromSmiles(smiles) is not None and record.startswith(("Q", "CID"))


@pytest.mark.parametrize(
    ("structure", "name", "match", "status"),
    [
        ("CC(=O)Oc1ccccc1C(=O)O", "阿司匹林", True, "match"),
        ("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "ethanol", True, "match"),
        ("CCO", "methanol", False, "mismatch"),
        ("C[C@@H]1CC[C@@H]([C@H](C1)O)C(C)C", "(-)-menthol", False, "stereo_differs"),
        ("CC(=O)[O-]", "acetic acid", False, "stereo_differs"),
        ("CCO", "no such compound", None, "unchecked"),
    ],
)
def test_check_name(structure: str, name: str, match: bool | None, status: str) -> None:
    result = chemglyph.check_name(structure, name)
    assert (result["match"], result["status"]) == (match, status)
    assert (result["named"] is None) == (status == "unchecked")
    assert (result["given"]["inchikey"] == (result["named"] or {}).get("inchikey")) == bool(match)


def test_damascones_have_their_double_bond_in_place() -> None:
    enone = Chem.MolFromSmarts("C/C=C/C(=O)C1C(C)=CCCC1(C)C")
    alpha = Chem.MolFromSmiles(chemglyph.parse_name("α-突厥酮"))
    assert alpha.HasSubstructMatch(enone, useChirality=True)
    assert "/C=C/" in chemglyph.parse_name("beta-damascone")


@pytest.mark.parametrize(
    ("smiles", "apart"),
    [
        ("CC(=O)O.CC1CCC2CC1C2(C)C", True),
        ("CCO", False),
        ("Cl.c1ccncc1", False),
        ("CC(=O)[O-].[Na+]", False),
        ("CN1CCCC1c1cccnc1.O=C(O)C(O)C(O)C(=O)O", False),
        ("O.OC(=O)CC(O)(CC(=O)O)C(=O)O", False),
    ],
)
def test_names_that_fall_apart_are_refused(smiles: str, apart: bool) -> None:
    from chemglyph.naming import _falls_apart

    assert _falls_apart(Chem.MolFromSmiles(smiles)) == apart
