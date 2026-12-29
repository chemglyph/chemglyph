"""The drawing page of the hosted server: what its fields turn into."""

from __future__ import annotations

import pytest

import chemglyph
from chemglyph import page


def _draw(kind: str, **fields) -> dict:
    return page.draw({"kind": kind, "style": "acs1996", **fields})


def test_molecule_by_name_and_by_smiles() -> None:
    named = _draw("molecule", structure=" 香豆素 ", number="1a")
    assert named["read"][0]["formula"] == "C9H6O2" and named["read"][0]["source"] == "table"
    assert named["arguments"]["number"] == "1a" and named["width"] > 20
    typed = _draw("molecule", structure="CO")
    assert typed["read"][0] == {"input": "CO", "smiles": "CO", "formula": "CH4O", "source": ""}
    inchi = _draw("molecule", structure="InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
    assert inchi["read"][0]["smiles"] == "CCO"
    assert _draw("molecule", structure="CC(O)CC")["notes"] == [{"code": "open_stereo", "count": 1}]


def test_equation_says_whether_it_balances() -> None:
    note = {"code": "unbalanced", "suggestion": "4 Fe + 3 O2 -> 2 Fe2O3"}
    assert _draw("equation", equation="Fe + O2 -> Fe2O3")["notes"] == [note]
    balanced = _draw("equation", equation="Fe + O2 -> Fe2O3", balance=True)
    assert balanced["notes"] == [{"code": "balanced"}]


def test_reaction_reads_names_and_goes_on_from_the_last_product() -> None:
    first = {"reactants": "水杨酸 + acetic anhydride", "products": "阿司匹林", "above": "H2SO4"}
    second = {"products": "CC(=O)Oc1ccccc1C(=O)[O-]", "above": "NaOH", "yield": "95%"}
    answer = _draw("reaction", steps=[first, second])
    steps = answer["arguments"]["spec"]["steps"]
    assert len(steps[0]["reactants"]) == 2 and steps[1]["reactants"] == steps[0]["products"]
    assert steps[1]["yield"] == "95%" and len(answer["read"]) == 4


@pytest.mark.parametrize(
    ("kind", "fields", "error"),
    [
        ("molecule", {"structure": " "}, "empty"),
        ("molecule", {"structure": "no such compound"}, "unknown"),
        ("molecule", {"structure": "C" * 2001}, "long"),
        ("equation", {"equation": "xx ->"}, "failed"),
        ("reaction", {"steps": [{"reactants": "CCO"}]}, "sides"),
        ("reaction", {"steps": [{"products": "CCO"}]}, "sides"),
        ("reaction", {"steps": [{}] * 5}, "long"),
        ("reaction", {"steps": "x"}, "empty"),
        ("reaction", {"steps": [1]}, "empty"),
        ("mechanism", {"example": "x"}, "empty"),
        ("nothing", {}, "failed"),
    ],
)
def test_mistakes_have_a_code(kind: str, fields: dict, error: str) -> None:
    assert _draw(kind, **fields)["error"] == error


@pytest.mark.parametrize("example", page.mechanisms(), ids=lambda m: m["id"])
def test_example_mechanisms_follow_from_their_arrows(example: dict) -> None:
    assert example["zh"] and example["en"]
    report = chemglyph.render_mechanism({"frames": example["frames"]}).report
    assert {step["status"] for step in report["steps"][:-1]} == {"agrees"}
    assert "error" not in _draw("mechanism", example=example["id"])
