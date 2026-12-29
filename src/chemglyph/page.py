"""What the drawing page of the hosted server asks for (``/draw``).

People type names or SMILES into plain fields. This module turns the fields
into the arguments of a render function, draws once to check them, and
returns facts and notes that the page words in the reader's language.
"""

from __future__ import annotations

import json
import re
from importlib import resources
from typing import Any

from rdkit import Chem

from . import name_table
from .equation import render_equation
from .errors import ChemGlyphError
from .mechanism import render_mechanism
from .metadata import quiet
from .molecule import describe_smiles, render_molecule
from .naming import resolve_name
from .reaction import render_scheme

STYLES = ("acs1996", "screen", "textbook")
MAX_STEPS = 4
MAX_FIELD = 2_000
MAX_KNOWN = 20
CAS = re.compile(r"(\d{2,7})-(\d{2})-(\d)")
_BETWEEN = re.compile(r"\s+[+＋]\s+|\s*\n\s*")
_WIDTH = re.compile(r'<svg [^>]*?width="([\d.]+)pt"')
_OPEN_STEREO = re.compile(r"stereo centers without defined configuration: (\d+)")


class PageError(Exception):
    """Something the reader can correct; ``code`` picks the words."""

    def __init__(self, code: str, **values: Any) -> None:
        super().__init__(code)
        self.answer = {"error": code, **values}


def mechanisms() -> list[dict[str, Any]]:
    """The mechanisms the page offers."""
    file = resources.files("chemglyph") / "pages" / "mechanisms.json"
    return json.loads(file.read_text(encoding="utf-8"))


def is_cas_number(text: str) -> bool | None:
    """Whether ``text`` is a CAS number; ``None`` if its check digit is wrong."""
    found = CAS.fullmatch(text)
    if found is None:
        return False
    digits = (found[1] + found[2])[::-1]
    total = sum(i * int(digit) for i, digit in enumerate(digits, start=1))
    return True if total % 10 == int(found[3]) else None


def similar(name: str) -> list[str]:
    """Names in the table that say which isomer is meant (alpha-, beta-, ...)."""
    letters = "αβγδ" if re.search(r"[\u4e00-\u9fff]", name) else ("alpha", "beta", "gamma", "delta")
    names = [f"{letter}-{name}" for letter in letters]
    return [n for n in names if name_table.lookup(n) is not None]


def read(text: str, known: dict[str, Any] | None = None) -> dict[str, Any]:
    """The structure that a SMILES, an InChI, a name, or a CAS number stands for.

    ``known`` holds what the page found in PubChem for entries that this
    server does not know: ``{entry: {"smiles": ..., "cid": ...}}``. The
    browser asks PubChem, so that this server calls no other service and
    keeps no list of CAS numbers.
    """
    if known and isinstance(known.get(text), dict):
        smiles = str(known[text].get("smiles"))[:MAX_FIELD]
        with quiet():
            mol = Chem.MolFromSmiles(smiles)
        if mol is None or not mol.GetNumAtoms():
            raise PageError("unknown", input=text, similar=[])
        smiles = Chem.MolToSmiles(mol)
        cid = re.sub(r"\D", "", str(known[text].get("cid")))[:12]
        formula = describe_smiles(smiles)["formula"]
        record = f"PubChem CID {cid}"
        return {
            "input": text,
            "smiles": smiles,
            "formula": formula,
            "source": "pubchem",
            "record": record,
        }
    cas = is_cas_number(text)
    if cas is None:
        raise PageError("cas_digit", input=text)
    if cas:
        raise PageError("unknown", input=text, similar=[], ask=True)
    with quiet():
        mol = Chem.MolFromInchi(text) if text.startswith("InChI=") else Chem.MolFromSmiles(text)
    if mol is not None and mol.GetNumAtoms():
        smiles = Chem.MolToSmiles(mol) if text.startswith("InChI=") else text
        formula = describe_smiles(Chem.MolToSmiles(mol))["formula"]
        return {"input": text, "smiles": smiles, "formula": formula, "source": ""}
    try:
        found = resolve_name(text)
    except (NotImplementedError, ChemGlyphError):
        raise PageError("unknown", input=text, similar=similar(text), ask=True) from None
    facts = describe_smiles(found.smiles)
    return {
        "input": text,
        "smiles": found.smiles,
        "formula": facts["formula"],
        "source": found.source,
        "record": (found.record or "").replace("CID", "PubChem CID ").replace("Q", "Wikidata Q"),
    }


def draw(fields: dict[str, Any]) -> dict[str, Any]:
    """Check one request of the page.

    Returns ``tool`` and ``arguments`` for the download links, the width in
    points, ``read`` (how each entry was understood), and ``notes``; or
    ``error`` with a code.
    """
    try:
        style = fields.get("style")
        if style not in STYLES:
            raise PageError("failed", detail="unknown style")
        kind = _KINDS.get(str(fields.get("kind")))
        if kind is None:
            raise PageError("failed", detail="unknown kind")
        return kind(fields, style)
    except PageError as exc:
        return exc.answer
    except ChemGlyphError as exc:
        return {"error": "failed", "detail": str(exc)}


def _field(fields: dict[str, Any], key: str) -> str:
    text = str(fields.get(key) or "").strip()
    if len(text) > MAX_FIELD:
        raise PageError("long")
    return text


def _known(fields: dict[str, Any]) -> dict[str, Any]:
    known = fields.get("known")
    return known if isinstance(known, dict) and len(known) <= MAX_KNOWN else {}


def _molecule(fields: dict[str, Any], style: str) -> dict[str, Any]:
    text = _field(fields, "structure")
    if not text:
        raise PageError("empty")
    found = read(text, _known(fields))
    arguments = {"structure": found["smiles"], "style": style}
    if _field(fields, "number"):
        arguments["number"] = _field(fields, "number")
    result = render_molecule(fmt="svg", **arguments)
    return {**_answer("molecule", arguments, result), "read": [found]}


def _equation(fields: dict[str, Any], style: str) -> dict[str, Any]:
    text = _field(fields, "equation")
    if not text:
        raise PageError("empty")
    arguments: dict[str, Any] = {"equation": text, "style": style}
    if fields.get("balance"):
        arguments["balance"] = True
    result = render_equation(fmt="svg", **arguments)
    answer = _answer("equation", arguments, result, warnings=False)
    if result.balance.status == "unbalanced":
        answer["notes"].append({"code": "unbalanced", "suggestion": result.balance.suggestion})
    elif result.balance.status == "balanced":
        answer["notes"].append({"code": "balanced"})
    return answer


def _reaction(fields: dict[str, Any], style: str) -> dict[str, Any]:
    raw_steps = fields.get("steps")
    if not isinstance(raw_steps, list) or not raw_steps:
        raise PageError("empty")
    if len(raw_steps) > MAX_STEPS:
        raise PageError("long")
    known = _known(fields)
    seen: dict[str, dict[str, Any]] = {}
    steps: list[dict[str, Any]] = []
    for raw in raw_steps:
        if not isinstance(raw, dict):
            raise PageError("empty")
        sides = {}
        for side in ("reactants", "products"):
            entries = [e for e in _BETWEEN.split(_field(raw, side)) if e]
            for entry in entries:
                if entry not in seen:
                    seen[entry] = read(entry, known)
            sides[side] = [seen[entry]["smiles"] for entry in entries]
        if not sides["reactants"] and steps:
            sides["reactants"] = steps[-1]["products"]  # the route goes on
        if not sides["reactants"] or not sides["products"]:
            raise PageError("sides")
        step: dict[str, Any] = dict(sides)
        above, below = _field(raw, "above"), _field(raw, "below")
        if above or below:
            step["conditions"] = {"above": above, "below": below}
        if _field(raw, "yield"):
            step["yield"] = _field(raw, "yield")
        steps.append(step)
    spec = {"steps": steps, "style": style}
    return {**_answer("reaction", {"spec": spec}, render_scheme(spec)), "read": list(seen.values())}


def _mechanism(fields: dict[str, Any], style: str) -> dict[str, Any]:
    chosen = [m for m in mechanisms() if m["id"] == fields.get("example")]
    if not chosen:
        raise PageError("empty")
    spec = {"frames": chosen[0]["frames"], "style": style}
    return _answer("mechanism", {"spec": spec}, render_mechanism(spec), warnings=False)


def _answer(
    tool: str, arguments: dict[str, Any], result: Any, warnings: bool = True
) -> dict[str, Any]:
    notes = []
    for warning in result.warnings if warnings else []:
        found = _OPEN_STEREO.search(warning)
        notes.append(
            {"code": "open_stereo", "count": int(found[1])}
            if found
            else {"code": "other", "detail": warning}
        )
    return {
        "tool": tool,
        "arguments": arguments,
        "width": float(_WIDTH.search(result.data)[1]),
        "read": [],
        "notes": notes,
    }


_KINDS = {
    "molecule": _molecule,
    "equation": _equation,
    "reaction": _reaction,
    "mechanism": _mechanism,
}
