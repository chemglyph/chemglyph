"""Name-to-structure conversion (see §8 and v0.2 of the specification).

Common English and Chinese names resolve offline through a built-in table,
systematic English names through OPSIN (optional ``py2opsin``). For other
Chinese names a caller can provide a ``translator`` to English. PubChem is
asked only when the caller turns that on.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
import warnings
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem

from . import name_table
from .errors import ChemGlyphDependencyError, ChemGlyphError, ChemGlyphParseError
from .zh_dict import ZH_NAMES

_CJK_RE = re.compile(r"[\u3400-\u4dbf\u4e00-\u9fff\uf900-\ufaff]")
ONLINE_HINT = "off unless you pass online=True or set CHEMGLYPH_ONLINE=1"


@dataclass(frozen=True)
class ResolvedName:
    """A structure found for a name, and where it came from.

    ``source`` is ``"dictionary"``, ``"table"``, ``"opsin"``, or
    ``"pubchem"``; ``cid`` is the PubChem record for the last one, and
    ``record`` the Wikidata or PubChem record behind a table entry.
    """

    smiles: str
    source: str
    cid: int | None = None
    record: str | None = None

    @property
    def origin(self) -> str:
        """The source in words, for messages."""
        if self.source == "pubchem":
            return f"PubChem CID {self.cid}"
        if self.source == "table":
            record = (self.record or "").replace("CID", "PubChem CID ")
            return f"the built-in name table ({record.replace('Q', 'Wikidata Q')})"
        return {"opsin": "OPSIN", "dictionary": "the built-in dictionary"}[self.source]


def online_default() -> bool:
    """Whether ``CHEMGLYPH_ONLINE`` turns online lookups on (off unless set)."""
    value = os.environ.get("CHEMGLYPH_ONLINE", "").strip().lower()
    return value not in ("", "0", "false", "no", "off")


def parse_name(
    name: str,
    translator: Callable[[str], str] | None = None,
    online: bool | None = None,
) -> str:
    """Parse an IUPAC/common name into canonical SMILES.

    See :func:`resolve_name`, which also says where the structure came from.
    """
    return resolve_name(name, translator=translator, online=online).smiles


def resolve_name(
    name: str,
    translator: Callable[[str], str] | None = None,
    online: bool | None = None,
) -> ResolvedName:
    """Find the structure a name stands for.

    The built-in dictionary and name table come first (English and Chinese
    names, and short forms such as "DMSO"), then OPSIN, then PubChem if
    ``online`` allows it. PubChem is asked for names the others do not know,
    and for names OPSIN reads without their configuration; there its answer
    counts only if the connectivity agrees.

    Args:
        name: an English or Chinese chemical name.
        translator: optional callable converting a Chinese name to English;
            used only when the name is not in the built-in table.
            ChemGlyph itself never translates online.
        online: allow sending the name to PubChem. ``None`` follows the
            ``CHEMGLYPH_ONLINE`` environment variable, which is off unless set.

    Raises:
        NotImplementedError: the Chinese name is unknown and no translator
            was provided.
        ChemGlyphDependencyError: OPSIN/py2opsin or Java is unavailable.
        ChemGlyphParseError: the name could not be resolved.
        ChemGlyphLookupError: PubChem was needed and could not be reached.
    """
    text = name.strip()
    if not text:
        raise ChemGlyphParseError("Name is empty.")
    if online is None:
        online = online_default()
    if text in ZH_NAMES:
        return ResolvedName(_canonicalize_dict_entry(text), "dictionary")
    entry = name_table.lookup(text)
    if entry is not None:
        return ResolvedName(entry[0], "table", record=entry[1])
    if _CJK_RE.search(text):
        if translator is None and online:
            return _resolve_online(text)
        text = _translate(text, translator)
    if not online:
        return ResolvedName(_resolve_english(text), "opsin")
    try:
        found = ResolvedName(_resolve_english(text), "opsin")
    except (ChemGlyphParseError, ChemGlyphDependencyError):
        return _resolve_online(text)
    if has_open_stereo(Chem.MolFromSmiles(found.smiles)):
        try:
            record = _resolve_online(text)
        except ChemGlyphError:
            return found
        if _connectivity(record.smiles) == _connectivity(found.smiles):
            return record
    return found


def has_open_stereo(mol: Chem.Mol) -> bool:
    """True if a stereocentre or double bond has no configuration."""
    return any(
        info.specified == Chem.StereoSpecified.Unspecified for info in Chem.FindPotentialStereo(mol)
    )


def _connectivity(smiles: str) -> str:
    return str(Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)))[:14]


def _resolve_online(text: str) -> ResolvedName:
    from .pubchem import lookup

    record = lookup(text)
    mol = Chem.MolFromSmiles(record.smiles)
    if mol is None:
        raise ChemGlyphParseError(f"PubChem CID {record.cid} has a structure RDKit cannot read")
    return ResolvedName(Chem.MolToSmiles(mol), "pubchem", record.cid)


def _canonicalize_dict_entry(text: str) -> str:
    mol = Chem.MolFromSmiles(ZH_NAMES[text])
    if mol is None:
        raise ChemGlyphParseError(f"Built-in dictionary entry for {text!r} is invalid")
    return Chem.MolToSmiles(mol)


def _translate(text: str, translator: Callable[[str], str] | None) -> str:
    if translator is None:
        raise NotImplementedError(
            f"Chinese name {text!r} is not in ChemGlyph's built-in name table. "
            "Provide the English name, or pass a "
            "`translator` callable that converts it to English. Online lookup "
            f"in PubChem is {ONLINE_HINT}."
        )
    translated = translator(text)
    if not isinstance(translated, str) or not translated.strip():
        raise ChemGlyphParseError(f"The translator returned no usable English name for {text!r}.")
    if _CJK_RE.search(translated):
        raise ChemGlyphParseError(
            f"The translator returned another Chinese name for {text!r}; "
            "provide an English translation."
        )
    return translated.strip()


def _resolve_english(text: str) -> str:
    if shutil.which("java") is None:
        raise ChemGlyphDependencyError(
            "Name parsing requires a Java runtime for OPSIN. Install Java "
            "(e.g. `brew install openjdk` or your system package manager) and "
            "ensure `java` is on PATH. Online lookup in PubChem, which needs no Java, is "
            f"{ONLINE_HINT}."
        )
    try:
        from py2opsin import py2opsin
    except ImportError as exc:
        raise ChemGlyphDependencyError(
            "Name parsing needs the optional OPSIN binding. Install with "
            "`pip install 'chemglyph[opsin]'` (a Java runtime is also required). Online "
            f"lookup in PubChem, which needs neither, is {ONLINE_HINT} (in the Claude Desktop "
            "extension: turn on 'Look up names in PubChem' in its settings)."
        ) from exc
    try:
        # py2opsin hands the name to OPSIN through a file, by default a fixed
        # name in the working directory: not writable for an MCP server
        # started from /, and shared between concurrent calls.
        with tempfile.TemporaryDirectory() as folder, warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # "name not understood"
            smiles = py2opsin(text, tmp_fpath=str(Path(folder) / "name.txt"))
    except Exception as exc:
        raise ChemGlyphDependencyError(f"OPSIN failed to run for {text!r}: {exc}") from exc
    if not smiles:
        raise ChemGlyphParseError(
            f"Could not resolve name to a structure: {text!r} (OPSIN reads systematic "
            f"names and some common ones; online lookup in PubChem is {ONLINE_HINT})"
        )
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ChemGlyphParseError(f"OPSIN returned an unparseable SMILES for {text!r}: {smiles!r}")
    if _falls_apart(mol):
        raise ChemGlyphParseError(
            f"Could not resolve name to a structure: OPSIN reads {text!r} as separate "
            f"molecules ({smiles}), which is not what such a name means"
        )
    return Chem.MolToSmiles(mol)


def _falls_apart(mol: Chem.Mol) -> bool:
    """True for several neutral organic pieces that are no salt.

    OPSIN reads "terpinyl acetate" as acetic acid next to three pinane units
    ("ter-pinyl"). Salts and solvates have a charge, a base with nitrogen, or
    a piece without carbon.
    """
    pieces = Chem.GetMolFrags(mol, asMols=True)
    symbols = [{atom.GetSymbol() for atom in piece.GetAtoms()} for piece in pieces]
    return (
        len(pieces) > 1
        and all("C" in s for s in symbols)
        and not any("N" in s for s in symbols)
        and all(atom.GetFormalCharge() == 0 for atom in mol.GetAtoms())
    )
