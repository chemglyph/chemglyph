"""Single-molecule rendering on top of RDKit (see §5 of the specification)."""

from __future__ import annotations

import itertools
import math
import re
import warnings as _warnings
from dataclasses import dataclass, field
from typing import Any

from rdkit import Chem, Geometry
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

from .abbreviations import abbreviate as abbreviate_groups
from .abbreviations import select as select_abbreviations
from .errors import ChemGlyphParseError, ChemGlyphRenderError, ChemGlyphStyleError
from .layout import (
    LayoutReport,
    add_stereo_hydrogens,
    best_layout,
    check_layout,
    other_layouts,
    space_fragments,
)
from .metadata import identity, quiet
from .naming import ResolvedName, has_open_stereo, resolve_name
from .profiles import PROFILES, RENAMED, Profile
from .styles import STYLES, StyleSpec, get_style
from .svg_utils import apply_post, parse_hex_color

_MOLBLOCK_RE = re.compile(r"\bV(2000|3000)\b")
_SPECIAL_OPTION_KEYS = {"acs1996_mode", "use_bw_atom_palette"}
_FIRST_RECT_ELEMENT = re.compile(r"<rect\b[^>]*(?:/>|>.*?</rect>)", re.DOTALL)


@dataclass
class RenderResult:
    """Output of :func:`render_molecule`."""

    data: str | bytes
    fmt: str
    canonical_smiles: str
    mol_formula: str
    mol_weight: float
    warnings: list[str] = field(default_factory=list)
    report: dict = field(default_factory=dict)  # measurements (fixed-scale profiles)
    # What a reaction scheme needs to place the drawing; not part of the API.
    _parts: dict = field(default_factory=dict, repr=False, compare=False)


def render_molecule(
    structure: str,
    style: str = "screen",
    size: tuple[int, int] | None = None,
    fmt: str = "svg",
    transparent: bool = True,
    show_atom_indices: bool = False,
    highlight_atoms: list[int] | None = None,
    dpi: int = 300,
    name: str | None = None,
    abbreviate: bool | list[str] = False,
    number: str | None = None,
    online: bool | None = None,
) -> RenderResult:
    """Render a molecule from SMILES, InChI, or molblock.

    Args:
        structure: SMILES, an InChI string (``InChI=`` prefix), or a molblock
            (auto-detected via a ``V2000``/``V3000`` line).
        style: a drawing profile, every size fixed in points (docs/SPEC.md):
            ``screen`` (default; ACS geometry with heteroatom colours),
            ``acs1996`` (the ACS Document 1996 settings, black), or
            ``textbook`` (heavier lines, larger labels). The names used
            before 0.2 (``modern``, ``acs``, ``textbook-cn``) still work and
            give a deprecation warning.
        size: ignored, with a warning; profiles draw at a fixed scale. Kept
            so older calls do not break.
        fmt: ``"svg"``, ``"png"``, ``"pdf"`` (vector, sized in points), or
            ``"mol"`` (molfile with the drawn 2D coordinates, for editing in
            a structure editor), or ``"cdxml"`` (ChemDraw's XML format: the
            drawing as an editable structure with the profile's settings).
        transparent: emit a transparent background instead of the style background.
        show_atom_indices: draw atom indices next to each atom.
        highlight_atoms: atom indices to highlight with RDKit circles.
        dpi: PNG resolution (a 14.4 pt bond is 60 px at 300 dpi).
        name: optional name the structure is supposed to have (for example
            "cholesterol" or "胆固醇"). It is resolved with
            :func:`chemglyph.resolve_name`, and a warning is given when it is
            a different structure, or the same one with different stereo.
        abbreviate: ``True`` draws protecting and activating groups as
            labels (Boc, Ts, TBS, OAc, NHBoc), as in J. Org. Chem.; a list of
            labels picks groups, including common substituents such as
            ``["Ph", "t-Bu", "CO2Me"]``. See :mod:`chemglyph.abbreviations`.
            Only the drawing changes: the embedded structure, the identity,
            and the molfile output keep every atom. ``highlight_atoms`` and
            atom indices still refer to the full molecule.
        number: compound number, such as ``"1"`` or ``"12a"``, set in bold
            under the structure at the label size (the ACS convention). It is
            also stored with the embedded structure, as the molfile title.
        online: allow the ``name`` check to ask PubChem for names it cannot
            resolve offline; only the name is sent. ``None`` follows the
            ``CHEMGLYPH_ONLINE`` environment variable, off unless set.

    Raises:
        ChemGlyphParseError: the structure could not be parsed.
        ChemGlyphStyleError: unknown ``style`` or abbreviation.
        ChemGlyphRenderError: invalid ``fmt`` or a missing PNG backend.
    """
    renamed = []
    if style in RENAMED:
        renamed.append(f"style {style!r} is now called {RENAMED[style]!r}")
        _warnings.warn(
            f"style {style!r} is now called {RENAMED[style]!r}; the old name goes in 1.0",
            DeprecationWarning,
            stacklevel=2,
        )
        style = RENAMED[style]
    if style not in PROFILES:
        choices = ", ".join(PROFILES)
        raise ChemGlyphStyleError(f"Unknown style {style!r}; choose one of: {choices}")
    groups = select_abbreviations(abbreviate)
    if number is not None:
        number = str(number).strip()
        if "<" in number or ">" in number or "\n" in number:
            raise ChemGlyphRenderError("number must be plain text on one line, e.g. '12a'")
    mol, layout = _prepare_for_drawing(_parse_structure(structure))

    def render(mol: Chem.Mol, layout: tuple[str, LayoutReport]) -> RenderResult:
        return _render_with_profile(
            mol,
            PROFILES[style],
            _normalize_fmt(fmt),
            layout=layout,
            size=size,
            transparent=transparent,
            show_atom_indices=show_atom_indices,
            highlight_atoms=highlight_atoms,
            dpi=dpi,
            name=name,
            abbreviations=groups,
            number=number or None,
            online=online,
        )

    result = render(mol, layout)
    if layout[0] != "input" and result.report["layout"]["problems"].get("label_overlaps"):
        better = _layout_without_overlaps(mol, layout, PROFILES[style])
        if better is not None:
            again = render(*better)
            if again.report["verified"] and (
                again.report["layout"]["severe"] < result.report["layout"]["severe"]
            ):
                result = again
    result.warnings[:0] = renamed
    return result


def _render_legacy(
    structure: str,
    style: str = "modern",
    size: tuple[int, int] | None = None,
    fmt: str = "svg",
    transparent: bool = True,
    show_atom_indices: bool = False,
    highlight_atoms: list[int] | None = None,
) -> RenderResult:
    """Canvas-fitted drawing with the styles from before 0.2 (``modern``, ``acs``,
    ``textbook-cn``), sized in pixels. Reaction schemes still use it until
    they move to profiles (docs/SPEC.md, phase 3).
    """
    if style not in STYLES:
        choices = ", ".join(sorted(STYLES))
        raise ChemGlyphStyleError(f"Unknown style {style!r}; choose one of: {choices}")
    mol, _ = _prepare_for_drawing(_parse_structure(structure))
    output_fmt = _normalize_fmt(fmt)
    if output_fmt in {"pdf", "mol"}:
        raise ChemGlyphRenderError(f"fmt={output_fmt!r} is not available for the pre-0.2 styles")
    spec = get_style(style)
    options = _build_options(
        spec, mol=mol, transparent=transparent, show_atom_indices=show_atom_indices
    )
    canvas = size if size is not None else _estimate_canvas(mol)

    if output_fmt == "svg":
        data = _draw_svg(mol, options, canvas, highlight_atoms, transparent=transparent)
        data = apply_post(data, spec.post)
    else:
        data = _draw_png(mol, options, canvas, highlight_atoms)

    warnings = _stereo_warnings(mol)
    return RenderResult(
        data=data,
        fmt=output_fmt,
        canonical_smiles=identity(mol)["smiles"],
        mol_formula=rdMolDescriptors.CalcMolFormula(mol),
        mol_weight=Descriptors.MolWt(mol),
        warnings=warnings,
    )


def _render_with_profile(
    mol: Chem.Mol,
    profile: Profile,
    output_fmt: str,
    *,
    layout: tuple[str, LayoutReport],
    size: tuple[int, int] | None,
    transparent: bool,
    show_atom_indices: bool,
    highlight_atoms: list[int] | None,
    dpi: int,
    name: str | None,
    abbreviations: list | None = None,
    number: str | None = None,
    online: bool | None = None,
) -> RenderResult:
    from . import __version__
    from .engine import draw  # local import keeps numpy-heavy code off the import path
    from .metadata import embed_png, embed_svg, identity, molblock
    from .pdf import svg_to_pdf

    layout_method, layout_report = layout
    warnings = _stereo_warnings(mol)
    abbreviated = abbreviate_groups(mol, abbreviations or [])
    skipped: list[dict] = []
    while True:
        form = _drawn_form(mol, abbreviated, highlight_atoms, show_atom_indices)
        drawing = draw(
            form.mol,
            profile,
            highlight_atoms=form.highlight_atoms,
            show_atom_indices=form.show_atom_indices,
            background=None if transparent else "#ffffff",
            number=number,
        )
        if abbreviated is None:
            break
        # An abbreviation label is wider than the atom the layout placed; if
        # it runs into a label or bond, draw that group in full instead.
        clashing = {
            position
            for position, group in enumerate(abbreviated.groups)
            for overlap in drawing.label_overlaps
            if group["drawn_atom"] in (overlap["atom"], overlap.get("other_atom"))
        }
        if not clashing:
            break
        skipped += [
            {"label": abbreviated.groups[i]["label"], "atoms": abbreviated.groups[i]["atoms"]}
            for i in sorted(clashing)
        ]
        abbreviated = abbreviated.without(clashing)
    record = Chem.Mol(mol if abbreviated is None else abbreviated.labelled)
    if number:
        record.SetProp("_Name", number)  # the molfile title line
    found = (
        []
        if abbreviated is None
        else [{"label": g["label"], "atoms": g["atoms"]} for g in abbreviated.groups]
    )
    if abbreviated is not None or form.layout is not None:
        layout_report = form.layout or layout_report
    _add_label_overlaps(layout_report, drawing.label_overlaps, form.original_index)

    if layout_report.severe:
        warnings.append(
            f"layout check: {layout_report.severe} problem(s) that can make the drawing "
            f"misleading, e.g. {layout_report.examples[0]}; pass a molfile with your own "
            "coordinates to control the layout"
        )
    if size is not None:
        warnings.append(f"size is ignored: the {profile.name} profile draws at a fixed scale")
    warnings.extend(drawing.notes)
    svg = embed_svg(drawing.svg, record, profile=profile.name, version=__version__, number=number)
    checks, problems = _verify_drawing(
        form.mol, svg, expected=mol, wedges_match=drawing.wedges_match_stereo
    )
    warnings.extend(problems)
    name_check = _check_name(mol, name, online) if name is not None else None
    if name_check is not None and name_check["status"] != "match":
        warnings.append(name_check["detail"])
    if output_fmt == "svg":
        data: str | bytes = svg
    elif output_fmt == "png":
        data = embed_png(_rasterize_pt_svg(drawing.svg, dpi), record)
    elif output_fmt == "pdf":
        ident = identity(mol)
        data = svg_to_pdf(
            drawing.svg,
            info={
                "ChemGlyphProfile": profile.name,
                "ChemGlyphSMILES": ident["smiles"],
                "ChemGlyphInChI": ident["inchi"],
                "ChemGlyphInChIKey": ident["inchikey"],
                "ChemGlyphFormula": ident["formula"],
                "ChemGlyphMolfile": molblock(record),
                **({"ChemGlyphNumber": number} if number else {}),
            },
        )
    elif output_fmt == "cdxml":
        data = _cdxml(drawing, record, abbreviated, profile, number)
        checks["cdxml_reads_back"] = _cdxml_matches(data, mol)
        if not checks["cdxml_reads_back"]:
            warnings.append("verification: the CDXML does not read back as the input")
    else:  # mol: every atom, the drawn coordinates, abbreviations as SUP groups
        data = molblock(record)
    return RenderResult(
        data=data,
        fmt=output_fmt,
        canonical_smiles=identity(mol)["smiles"],
        mol_formula=rdMolDescriptors.CalcMolFormula(mol),
        mol_weight=Descriptors.MolWt(mol),
        warnings=warnings,
        report={
            "profile": profile.name,
            "width_pt": round(drawing.width_pt, 2),
            "height_pt": round(drawing.height_pt, 2),
            "bond_length_pt": [round(v, 3) for v in drawing.bond_length_pt],
            "label_clearance_pt": (
                None if drawing.label_clearance_pt is None else round(drawing.label_clearance_pt, 3)
            ),
            "shortest_labelled_bond_pt": (
                None
                if drawing.shortest_labelled_bond_pt is None
                else round(drawing.shortest_labelled_bond_pt, 3)
            ),
            "layout": {
                "method": layout_method,
                "severe": layout_report.severe,
                "problems": {k: v for k, v in layout_report.counts.items() if v},
                "examples": layout_report.examples,
                "added_hydrogens": layout_report.added_hydrogens,
            },
            "number": number,
            "abbreviations": found,
            "abbreviations_drawn_in_full": skipped,
            "identity": identity(mol),
            "checks": checks,
            "verified": all(checks.values()),
            "name_check": name_check,
        },
        _parts={"drawing": drawing, "record": record, "abbreviated": abbreviated, "mol": mol},
    )


def _cdxml(drawing, record: Chem.Mol, abbreviated, profile: Profile, number: str | None) -> str:
    from .cdxml import to_cdxml

    return to_cdxml(cdxml_structure(drawing, record, abbreviated, number), profile)


def cdxml_structure(drawing, record: Chem.Mol, abbreviated, number: str | None):
    """What the CDXML writer needs to know about one drawn structure."""
    from .cdxml import Structure
    from .engine import in_points

    full = in_points(record, drawing.points_per_unit)
    Chem.Kekulize(full, clearAromaticFlags=True)
    groups = []
    for group in abbreviated.groups if abbreviated is not None else []:
        east, west = (re.sub("</?sub>", "", text) for text in abbreviated.shown[group["label"]])
        groups.append({**group, "east": east, "west": west})
    return Structure(drawing.mol, full, groups, number)


def _cdxml_matches(document: str, mol: Chem.Mol) -> bool:
    """Whether RDKit reads the structure back from a CDXML document.

    CDXML cannot say that a double bond in a ring has no stated geometry, so
    those the input leaves open are not compared.
    """
    with quiet():
        found = [part for part in Chem.MolsFromCDXML(document) if part is not None]
    if not found:
        return False
    read = found[0]
    for part in found[1:]:
        read = Chem.CombineMols(read, part)
    if identity(read)["inchikey"] == identity(mol)["inchikey"]:
        return True
    open_rings = any(
        info.type == Chem.StereoType.Bond_Double
        and info.specified != Chem.StereoSpecified.Specified
        and mol.GetBondWithIdx(info.centeredOn).IsInRing()
        for info in Chem.FindPotentialStereo(mol)
    )
    return open_rings and _without_ring_geometry(read) == _without_ring_geometry(mol)


def _without_ring_geometry(mol: Chem.Mol) -> str:
    copy = Chem.RemoveHs(mol)
    copy.RemoveAllConformers()
    for bond in copy.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and bond.IsInRing():
            bond.SetStereo(Chem.BondStereo.STEREONONE)
    return identity(copy)["inchikey"]


@dataclass
class _DrawnForm:
    """The molecule handed to the engine, and how its atoms map back."""

    mol: Chem.Mol
    original_index: list[int]  # drawn atom -> full-molecule atom
    highlight_atoms: list[int] | None
    show_atom_indices: bool
    layout: LayoutReport | None  # re-checked layout when it differs from the input's


def _layout_without_overlaps(
    mol: Chem.Mol, layout: tuple[str, LayoutReport], profile: Profile
) -> tuple[Chem.Mol, tuple[str, LayoutReport]] | None:
    """The first other layout whose labels do not collide, or the one with fewest collisions.

    Collisions are only known after drawing, from the label outlines, so each
    candidate is drawn; the number of tries falls with size.
    """
    from .engine import draw

    method, report = layout
    best: tuple[int, Chem.Mol, str] | None = None
    tries = 36 if mol.GetNumHeavyAtoms() <= 60 else 8
    for name, candidate in itertools.islice(
        other_layouts(mol, repair=_repair_ring_embeddings), tries
    ):
        if len(Chem.GetMolFrags(candidate)) > 1:
            space_fragments(candidate)
        overlaps = len(draw(candidate, profile).label_overlaps)
        if best is None or overlaps < best[0]:
            label = f"{method}, {name}" if name.startswith("turned") else name
            best = (overlaps, candidate, label)
        if overlaps == 0:
            break
    if best is None:
        return None
    checked = check_layout(best[1])
    checked.added_hydrogens = report.added_hydrogens
    return best[1], (best[2], checked)


def _drawn_form(mol, abbreviated, highlight_atoms, show_atom_indices) -> _DrawnForm:
    if abbreviated is None:
        return _DrawnForm(
            mol, list(range(mol.GetNumAtoms())), highlight_atoms, show_atom_indices, None
        )
    drawn = Chem.Mol(abbreviated.drawn)
    to_drawn = {original: position for position, original in enumerate(abbreviated.original_index)}
    for group in abbreviated.groups:
        for atom in group["atoms"]:
            to_drawn[atom] = group["drawn_atom"]
    if highlight_atoms:
        highlight_atoms = sorted({to_drawn[a] for a in highlight_atoms if a in to_drawn})
    if show_atom_indices:  # RDKit would number the drawn atoms; show the full molecule's
        for position, original in enumerate(abbreviated.original_index):
            drawn.GetAtomWithIdx(position).SetProp("atomNote", str(original))
        show_atom_indices = False
    report = check_layout(drawn)  # what is drawn, labels as atoms
    if report.counts.get("stereo_lost"):
        repaired = add_stereo_hydrogens(drawn)
        if repaired is not None:
            drawn, report = repaired, check_layout(repaired)
    return _DrawnForm(
        drawn, list(abbreviated.original_index), highlight_atoms, show_atom_indices, report
    )


def _add_label_overlaps(report: LayoutReport, overlaps: list[dict], original: list[int]) -> None:
    """Count overlapping labels as a severe layout problem, in full-molecule atom numbers."""

    def name(atom: int) -> str:
        return f"atom {original[atom]}" if atom < len(original) else "an added H"

    report.counts["label_overlaps"] = len(overlaps)
    for overlap in overlaps:
        if "other_atom" in overlap:
            text = (
                f"the labels of {name(overlap['atom'])} and {name(overlap['other_atom'])} overlap"
            )
        else:
            i, j = overlap["bond"]
            text = f"the label of {name(overlap['atom'])} lies on the bond {name(i)}-{name(j)}"
        if len(report.examples) < 10:
            report.examples.append(text)


def _verify_drawing(
    mol: Chem.Mol, svg: str, expected: Chem.Mol | None = None, wedges_match: bool = True
) -> tuple[dict[str, bool], list[str]]:
    """Check the figure against the input structure (docs/SPEC.md, section 7).

    ``mol`` is what was drawn (with abbreviation labels as atoms), and
    ``expected`` the full structure the embedded record must match.
    """
    from .metadata import identity, read_structure

    expected = mol if expected is None else expected

    problems: list[str] = []
    drawn = {int(value) for value in re.findall(r"class='bond-(\d+)", svg)}
    missing = sorted(set(range(mol.GetNumBonds())) - drawn)
    if missing:
        problems.append(f"verification: bonds not drawn: {missing}")
    labelled = {int(value) for value in re.findall(r"<path class='atom-(\d+)' d=", svg)}
    unlabelled = [
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom.GetAtomicNum() != 6 and atom.GetIdx() not in labelled
    ]
    if unlabelled:
        problems.append(f"verification: heteroatoms drawn without a label: {unlabelled}")
    # The drawn wedges, read on their own, must give back the stereocentres
    # (with abbreviations the drawn molecule is not the embedded one, so the
    # round trip below does not cover it).
    wedges_ok = wedges_match
    if not wedges_ok:
        problems.append("verification: the drawn wedges do not fix every stereocentre")
    try:
        embedded = identity(read_structure(svg))["inchikey"]
    except ChemGlyphParseError:
        embedded = ""
    key = identity(expected)["inchikey"]
    round_trip = bool(key) and embedded == key
    if not round_trip:
        problems.append("verification: the embedded structure does not read back as the input")
    return (
        {
            "all_bonds_drawn": not missing,
            "heteroatoms_labelled": not unlabelled,
            "wedges_match_stereo": wedges_ok,
            "embedded_structure_matches": round_trip,
        },
        problems,
    )


def check_name(structure: str, name: str, online: bool | None = None) -> dict[str, Any]:
    """Compare a structure with the one that a name stands for, without drawing.

    Args:
        structure: SMILES, InChI, or a molblock.
        name: an English or Chinese name; see :func:`chemglyph.resolve_name`.
        online: allow sending the name to PubChem, as in ``resolve_name``.

    Returns:
        ``match`` is ``True``, ``False``, or ``None`` when it could not be
        decided. ``status`` says why: ``match``, ``mismatch``,
        ``stereo_differs`` (same connectivity, other configuration or charge
        state), ``stereo_unchecked`` (the name leaves a stereocentre open), or
        ``unchecked`` (the name is unknown). ``detail`` explains it, and
        ``given`` and ``named`` hold the two structures.
    """
    mol = _parse_structure(structure)
    result, found = _look_up_and_compare(mol, name, online)
    named = {**describe_smiles(found.smiles), "source": found.origin} if found else None
    return {
        "match": {"match": True, "mismatch": False, "stereo_differs": False}.get(result["status"]),
        "status": result["status"],
        "detail": result["detail"],
        "given": describe_smiles(Chem.MolToSmiles(Chem.RemoveHs(mol))),
        "named": named,
    }


def describe_smiles(smiles: str) -> dict[str, str]:
    """Canonical SMILES, InChIKey, and formula of a structure."""
    facts = identity(Chem.MolFromSmiles(smiles))
    return {"smiles": smiles, "inchikey": facts["inchikey"], "formula": facts["formula"]}


def _check_name(mol: Chem.Mol, name: str, online: bool | None = None) -> dict[str, str]:
    """Compare the structure with the one a name resolves to."""
    return _look_up_and_compare(mol, name, online)[0]


def _look_up_and_compare(
    mol: Chem.Mol, name: str, online: bool | None
) -> tuple[dict[str, str], ResolvedName | None]:
    from .errors import ChemGlyphError

    try:
        found = resolve_name(name, online=online)
    except (NotImplementedError, ChemGlyphError) as exc:
        return {
            "name": name,
            "status": "unchecked",
            "detail": f"name {name!r} could not be checked: {exc}",
        }, None
    result = _compare_with_name(mol, name, found.smiles)
    result["source"] = found.source
    if found.source in ("pubchem", "table"):
        result["detail"] += f"; the name was looked up in {found.origin}"
    return result, found


def _compare_with_name(mol: Chem.Mol, name: str, resolved: str) -> dict[str, str]:
    reference = Chem.MolFromSmiles(resolved)
    given, named = identity(mol), identity(reference)
    if given["inchikey"] == named["inchikey"]:
        return {"name": name, "status": "match", "detail": f"structure matches {name!r}"}
    if given["inchikey"][:14] == named["inchikey"][:14]:
        bare = Chem.RemoveHs(mol)
        if (
            given["inchikey"][-1] == named["inchikey"][-1]  # same protonation
            and has_open_stereo(reference)
            and bare.HasSubstructMatch(reference, useChirality=True)
        ):
            return {
                "name": name,
                "status": "stereo_unchecked",
                "detail": (
                    f"structure has the connectivity of {name!r}, but the name as given does "
                    "not fix every stereocentre, so the configuration was not checked; a "
                    "systematic name with (R)/(S) labels checks it"
                ),
            }
        return {
            "name": name,
            "status": "stereo_differs",
            "detail": (
                f"structure has the connectivity of {name!r} but differs in "
                f"stereochemistry or charge state (expected {resolved})"
            ),
        }
    return {
        "name": name,
        "status": "mismatch",
        "detail": (
            f"structure does not match {name!r}: drawn {given['formula']}, "
            f"{name!r} is {named['formula']} ({resolved})"
        ),
    }


def _rasterize_pt_svg(svg: str, dpi: int) -> bytes:
    if dpi <= 0:
        raise ChemGlyphRenderError("dpi must be positive")
    try:
        import resvg_py
    except ImportError as exc:  # pragma: no cover - resvg-py is a dependency
        raise ChemGlyphRenderError("PNG output needs resvg-py (pip install resvg-py)") from exc
    # resvg takes unitless sizes; one user unit per point, scaled to the dpi.
    unitless = re.sub(r'(width|height)="([\d.]+)pt"', r'\1="\2"', svg, count=2)
    unitless = _BACKGROUND.sub(_past_the_edge, unitless, count=1)
    return bytes(resvg_py.svg_to_bytes(svg_string=unitless, zoom=dpi / 72.0))


_BACKGROUND = re.compile(
    r'<rect x="([-\d.]+)" y="([-\d.]+)" width="([\d.]+)" height="([\d.]+)" (?=fill=)'
)


def _past_the_edge(match: re.Match[str]) -> str:
    """The background, larger than the page.

    The page is rounded up to whole pixels, so a background of its exact size
    left the last row and column partly transparent.
    """
    x, y, width, height = map(float, match.groups())
    return f'<rect x="{x - 50}" y="{y - 50}" width="{width + 100}" height="{height + 100}" '


def _parse_structure(structure: str) -> Chem.Mol:
    stripped = structure.strip()
    if not stripped:
        raise ChemGlyphParseError("Structure string is empty.")
    raw_error = ""
    if stripped.startswith("InChI="):
        try:
            mol = Chem.MolFromInchi(stripped)
        except Exception as exc:
            mol, raw_error = None, str(exc)
        parser = "InChI"
    elif _MOLBLOCK_RE.search(stripped):
        try:
            # NOTE: RDKit 2026's molblock reader is sensitive to leading
            # whitespace, so pass the block through untouched.
            mol = Chem.MolFromMolBlock(structure)
        except Exception as exc:
            mol, raw_error = None, str(exc)
        parser = "molblock"
    else:
        mol, raw_error = _parse_smiles(stripped)
        parser = "SMILES"
    if mol is None:
        raw = raw_error or f"RDKit could not parse the {parser} input"
        if parser == "InChI":
            suggestion = (
                "Suggested fix: verify the InChI string "
                "(regenerate it with RDKit's MolToInchi if possible)."
            )
        elif parser == "molblock":
            suggestion = (
                "Suggested fix: check the V2000/V3000 block "
                "(atom/bond counts, valences, and whitespace)."
            )
        else:
            suggestion = _quick_fix_suggestion(stripped)
        raise ChemGlyphParseError(f"Could not parse structure ({parser}): {raw}. {suggestion}")
    return mol


def _parse_smiles(smiles: str) -> tuple[Chem.Mol | None, str]:
    from .validate import parse_smiles

    return parse_smiles(smiles)


def _quick_fix_suggestion(structure: str) -> str:
    from .validate import suggest_quick_fix  # avoid import cycle at module load

    suggestion = suggest_quick_fix(structure)
    if suggestion:
        return f"Suggested fix: {suggestion}"
    return "Suggested fix: check bracket pairing, ring-closure numbers, and atom valences."


def _prepare_for_drawing(mol: Chem.Mol) -> tuple[Chem.Mol, tuple[str, LayoutReport]]:
    """Sanitize and lay out; returns the molecule, the layout method, and its report.

    Sanitize-only cleaning: no tautomer or functional-group normalization, so
    the drawn structure matches the input. A stereocentre whose configuration
    no wedge in the chosen layout can show gets an explicit H, so the
    returned molecule may have more atoms (appended at the end).
    """
    Chem.SanitizeMol(mol)
    if _has_usable_2d_coords(mol):
        # A molfile from a structure editor carries the author's layout;
        # keep it exactly, including where substituents were placed.
        method, report = "input", check_layout(mol)
    else:
        method, report = best_layout(mol, repair=_repair_ring_embeddings)
        if len(Chem.GetMolFrags(mol)) > 1:
            space_fragments(mol)
            report = check_layout(mol)
    if report.counts.get("stereo_lost"):
        repaired = add_stereo_hydrogens(mol)
        if repaired is not None:
            added = list(range(mol.GetNumAtoms(), repaired.GetNumAtoms()))
            mol, report = repaired, check_layout(repaired)
            report.added_hydrogens = [
                mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx() for h in added
            ]
    return mol, (method, report)


def _has_usable_2d_coords(mol: Chem.Mol) -> bool:
    """True for input that brought its own 2D layout (a molblock with coordinates).

    SMILES and InChI carry no coordinates. Molfiles with all-zero or 3D
    coordinates get a fresh 2D layout instead.
    """
    if mol.GetNumConformers() == 0:
        return False
    conformer = mol.GetConformer()
    if conformer.Is3D():
        return False
    positions = [conformer.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
    if any(abs(position.z) > 1e-6 for position in positions):
        return False
    if len(positions) == 1:
        return True
    xs = [position.x for position in positions]
    ys = [position.y for position in positions]
    return max(xs) - min(xs) > 1e-6 or max(ys) - min(ys) > 1e-6


def _repair_ring_embeddings(mol: Chem.Mol) -> None:
    """Move substituents that a layout tucked inside a small ring back out.

    RDKit's 2D layouts occasionally place a pendant atom inside a ring's
    cavity (for example paclitaxel's gem-dimethyl ends up inside the central
    8-membered ring), which makes the drawing read as a different, larger
    ring system. This geometric repair runs after layout, moves only atom
    positions, and never touches bonds, atom order, or stereo flags.
    """
    for _ in range(4):
        problem = _embedded_atom(mol)
        if problem is None:
            return
        ring, atom_index = problem
        _push_atom_outside(mol, ring, atom_index)


def _ring_polygons(mol: Chem.Mol) -> list[tuple[int, ...]]:
    """Ring atom tuples for rings small enough to hold a visible cavity."""
    return [tuple(ring) for ring in mol.GetRingInfo().AtomRings() if len(ring) <= 8]


def _positions(mol: Chem.Mol) -> dict[int, tuple[float, float]]:
    conformer = mol.GetConformer()
    return {
        i: (conformer.GetAtomPosition(i).x, conformer.GetAtomPosition(i).y)
        for i in range(mol.GetNumAtoms())
    }


def _point_in_polygon(point: tuple[float, float], polygon: list[tuple[float, float]]) -> bool:
    """Ray-casting point-in-polygon test (strictly inside, boundary excluded)."""
    x, y = point
    inside = False
    previous = len(polygon) - 1
    for current in range(len(polygon)):
        x1, y1 = polygon[current]
        x2, y2 = polygon[previous]
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1) + x1:
            inside = not inside
        previous = current
    return inside


def _embedded_atom(mol: Chem.Mol) -> tuple[tuple[int, ...], int] | None:
    positions = _positions(mol)
    for ring in _ring_polygons(mol):
        ring_set = set(ring)
        polygon = [positions[i] for i in ring]
        for atom_index, point in positions.items():
            if atom_index in ring_set:
                continue
            if _point_in_polygon(point, polygon):
                return ring, atom_index
    return None


def _inside_any_ring(
    mol: Chem.Mol,
    positions: dict[int, tuple[float, float]],
    atom_index: int,
    point: tuple[float, float],
) -> bool:
    for ring in _ring_polygons(mol):
        if atom_index in ring:
            continue
        if _point_in_polygon(point, [positions[i] for i in ring]):
            return True
    return False


def _candidate_conflicts(
    mol: Chem.Mol,
    positions: dict[int, tuple[float, float]],
    parent_index: int,
    atom_index: int,
    point: tuple[float, float],
    escaped_ring: set[int],
) -> bool:
    """True when a candidate position would overlap an atom or cross a bond."""
    parent_point = positions[parent_index]
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if atom_index in (begin, end) or parent_index in (begin, end):
            continue
        if begin in escaped_ring and end in escaped_ring:
            continue  # the substituent has to cross this ring's boundary to exit
        if _segments_cross(parent_point, point, positions[begin], positions[end]):
            return True
    for other_index, other_point in positions.items():
        if other_index in (atom_index, parent_index):
            continue
        if other_index in escaped_ring:
            continue  # the substituent exits past this ring's own atoms
        if math.hypot(point[0] - other_point[0], point[1] - other_point[1]) < 0.55:
            return True
    return False


def _segments_cross(
    a: tuple[float, float],
    b: tuple[float, float],
    c: tuple[float, float],
    d: tuple[float, float],
) -> bool:
    """Proper intersection test for two segments (shared endpoints excluded)."""

    def orientation(
        p: tuple[float, float], q: tuple[float, float], r: tuple[float, float]
    ) -> float:
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    first, second, third, fourth = (
        orientation(c, d, a),
        orientation(c, d, b),
        orientation(a, b, c),
        orientation(a, b, d),
    )
    return bool(
        ((first > 0 and second < 0) or (first < 0 and second > 0))
        and ((third > 0 and fourth < 0) or (third < 0 and fourth > 0))
    )


def _push_atom_outside(mol: Chem.Mol, ring: tuple[int, ...], atom_index: int) -> None:
    """Move one embedded atom (and, if needed, its pendant subtree) outward."""
    positions = _positions(mol)
    atom = mol.GetAtomWithIdx(atom_index)
    ring_set = set(ring)
    point = positions[atom_index]

    # Ring centroid gives the "inside" reference direction for this ring.
    centroid = (
        sum(positions[i][0] for i in ring) / len(ring),
        sum(positions[i][1] for i in ring) / len(ring),
    )

    if atom.GetDegree() == 1:
        parent = atom.GetNeighbors()[0]
        parent_point = positions[parent.GetIdx()]
        bond_length = math.hypot(point[0] - parent_point[0], point[1] - parent_point[1])
        outward = (
            parent_point[0] - centroid[0],
            parent_point[1] - centroid[1],
        )
        outward_norm = math.hypot(*outward) or 1.0
        outward = (outward[0] / outward_norm, outward[1] / outward_norm)
        current = (
            (point[0] - parent_point[0]) / (bond_length or 1.0),
            (point[1] - parent_point[1]) / (bond_length or 1.0),
        )
        dot = current[0] * outward[0] + current[1] * outward[1]
        reflected = (current[0] - 2 * dot * outward[0], current[1] - 2 * dot * outward[1])
        rotated = []
        for degrees in (0, 30, -30, 60, -60, 90, -90, 120, -120, 180):
            if atom_index % 2:
                degrees = -degrees
            radians = math.radians(degrees)
            rotated.append(
                (
                    outward[0] * math.cos(radians) - outward[1] * math.sin(radians),
                    outward[0] * math.sin(radians) + outward[1] * math.cos(radians),
                )
            )
        for direction in (reflected, *rotated):
            candidate = (
                parent_point[0] + bond_length * direction[0],
                parent_point[1] + bond_length * direction[1],
            )
            if not _inside_any_ring(
                mol, positions, atom_index, candidate
            ) and not _candidate_conflicts(
                mol, positions, parent.GetIdx(), atom_index, candidate, ring_set
            ):
                _set_position(mol, atom_index, candidate)
                return
        # Last resort: keep the bond direction but stretch it just past the
        # ring boundary along the centroid ray (rare; usually the rotations
        # above find a bond-length-preserving exit).
        centroid_direction = (
            point[0] - centroid[0],
            point[1] - centroid[1],
        )
        centroid_norm = math.hypot(*centroid_direction) or 1.0
        centroid_direction = (
            centroid_direction[0] / centroid_norm,
            centroid_direction[1] / centroid_norm,
        )
        exit_point = _ray_exit(point, centroid_direction, [positions[i] for i in ring])
        if exit_point is not None:
            candidate = (
                exit_point[0] + 0.35 * centroid_direction[0],
                exit_point[1] + 0.35 * centroid_direction[1],
            )
            if not _candidate_conflicts(
                mol, positions, parent.GetIdx(), atom_index, candidate, ring_set
            ):
                _set_position(mol, atom_index, candidate)
        return

    # Higher-degree atom: translate the whole pendant subtree until the
    # embedded atom exits the ring along the centroid ray.
    direction = (point[0] - centroid[0], point[1] - centroid[1])
    norm = math.hypot(*direction) or 1.0
    direction = (direction[0] / norm, direction[1] / norm)
    displacement = _ray_exit(point, direction, [positions[i] for i in ring])
    if displacement is None:
        return
    margin = 0.25
    delta = (
        displacement[0] + margin * direction[0] - point[0],
        displacement[1] + margin * direction[1] - point[1],
    )
    subtree = _pendant_subtree(mol, atom_index, ring_set)
    for member in subtree:
        member_point = positions[member]
        _set_position(mol, member, (member_point[0] + delta[0], member_point[1] + delta[1]))


def _ray_exit(
    origin: tuple[float, float],
    direction: tuple[float, float],
    polygon: list[tuple[float, float]],
) -> tuple[float, float] | None:
    """First polygon boundary crossing along ``origin + t*direction``."""
    best: tuple[float, tuple[float, float]] | None = None
    for i in range(len(polygon)):
        x1, y1 = polygon[i]
        x2, y2 = polygon[(i + 1) % len(polygon)]
        ex, ey = x2 - x1, y2 - y1
        denominator = direction[0] * ey - direction[1] * ex
        if abs(denominator) < 1e-9:
            continue
        t = ((x1 - origin[0]) * ey - (y1 - origin[1]) * ex) / denominator
        u = ((x1 - origin[0]) * direction[1] - (y1 - origin[1]) * direction[0]) / denominator
        if t > 1e-6 and -1e-6 <= u <= 1 + 1e-6 and (best is None or t < best[0]):
            best = (t, (origin[0] + t * direction[0], origin[1] + t * direction[1]))
    return best[1] if best else None


def _pendant_subtree(mol: Chem.Mol, root: int, blocked: set[int]) -> set[int]:
    """Non-ring atoms reachable from ``root`` without passing through a ring."""
    seen = {root}
    stack = [root]
    while stack:
        current = stack.pop()
        for neighbor in mol.GetAtomWithIdx(current).GetNeighbors():
            neighbor_index = neighbor.GetIdx()
            if neighbor_index in blocked or neighbor_index in seen:
                continue
            seen.add(neighbor_index)
            stack.append(neighbor_index)
    return seen


def _set_position(mol: Chem.Mol, atom_index: int, point: tuple[float, float]) -> None:
    mol.GetConformer().SetAtomPosition(atom_index, Geometry.Point3D(point[0], point[1], 0.0))


def _normalize_fmt(fmt: str) -> str:
    normalized = fmt.strip().lower()
    if normalized not in {"svg", "png", "pdf", "mol", "cdxml"}:
        raise ChemGlyphRenderError(
            f"Unsupported format {fmt!r}; use 'svg', 'png', 'pdf', 'mol', or 'cdxml'."
        )
    return normalized


def _build_options(
    spec: StyleSpec,
    *,
    mol: Chem.Mol,
    transparent: bool,
    show_atom_indices: bool,
) -> rdMolDraw2D.MolDrawOptions:
    options = rdMolDraw2D.MolDrawOptions()
    if spec.draw_options.get("acs1996_mode"):
        _apply_acs1996_mode(options, mol)
    if spec.draw_options.get("use_bw_atom_palette"):
        _use_bw_atom_palette(options)
    for key, value in spec.draw_options.items():
        if key in _SPECIAL_OPTION_KEYS:
            continue
        if key == "atom_colours":
            palette = {
                atomic_number: parse_hex_color(color) for atomic_number, color in value.items()
            }
            _set_atom_palette(options, palette)
            continue
        setattr(options, key, value)
    if transparent:
        options.backgroundColour = _colour(0.0, 0.0, 0.0, 0.0)
    else:
        background = spec.background or "#ffffff"
        options.backgroundColour = _colour(*parse_hex_color(background), 1.0)
    options.addAtomIndices = show_atom_indices
    return options


def _colour(red: float, green: float, blue: float, alpha: float = 1.0):
    """Build an RDKit color across API generations (DrawColour vs tuple)."""
    draw_colour = getattr(rdMolDraw2D, "DrawColour", None)
    if draw_colour is not None:
        return draw_colour(red, green, blue, alpha)
    return (red, green, blue, alpha)


def _use_bw_atom_palette(options: rdMolDraw2D.MolDrawOptions) -> None:
    switch = getattr(options, "useBWAtomPalette", None)
    if callable(switch):
        switch()
    else:
        options.useBWAtomPalette = True


def _set_atom_palette(
    options: rdMolDraw2D.MolDrawOptions,
    palette: dict[int, tuple[float, float, float]],
) -> None:
    setter = getattr(options, "setAtomPalette", None)
    if setter is not None:
        setter(palette)
        return
    # Legacy API (RDKit < 2025): an atomColourPalette map of DrawColour objects.
    for atomic_number, rgb in palette.items():
        options.atomColourPalette[atomic_number] = _colour(*rgb)


def _apply_acs1996_mode(options: rdMolDraw2D.MolDrawOptions, mol: Chem.Mol) -> None:
    """Enable RDKit's ACS1996 preset with the molecule's real mean bond length.

    ``SetACS1996Mode`` derives its scale from ``14.4 / meanBondLength``, so it
    must receive the actual mean bond length of *this* molecule (RDKit's
    ``MeanBondLength`` helper, which requires 2D coordinates). Passing a
    constant such as ``0.18`` inflates every bond ~8x while the preset still
    pins the label font at 10px, which is what made ACS labels look tiny.

    The preset also pins ``fixedBondLength``/``fixedFontSize`` (absolute pixel
    sizes that ignore the canvas); the ``acs`` StyleSpec re-enables adaptive
    scaling by resetting both to -1, letting ``minFontSize``/``maxFontSize``
    govern the label size like the other styles.
    """
    acs1996 = getattr(rdMolDraw2D, "SetACS1996Mode", None)
    if acs1996 is None:
        return
    mean_bond_length = getattr(rdMolDraw2D, "MeanBondLength", None)
    if mean_bond_length is not None:
        value = float(mean_bond_length(mol))
        if value <= 0.0:
            value = 1.4  # bondless molecule (e.g. a single atom): typical bond length
        try:
            acs1996(options, value)  # RDKit >= 2022.09
            return
        except TypeError:
            pass  # fall through to the legacy single-argument signature
    acs1996(options)


def _estimate_canvas(mol: Chem.Mol) -> tuple[int, int]:
    """Estimate a canvas whose aspect ratio matches the 2D coordinates.

    RDKit scales the drawing uniformly to fit the canvas, so matching the
    aspect ratio avoids large unused margins for flat or tall molecules.
    """
    conformer = mol.GetConformer()
    positions = [conformer.GetAtomPosition(i) for i in range(conformer.GetNumAtoms())]
    if not positions:
        return 300, 300
    xs = [position.x for position in positions]
    ys = [position.y for position in positions]
    span_x = max(xs) - min(xs)
    span_y = max(ys) - min(ys)
    # Coordinate units are roughly bond lengths; add padding for atom labels.
    pixels_per_unit = 30.0
    side_margin = 1.6
    width = _clamp((span_x + 2.0 * side_margin) * pixels_per_unit, 150.0, 1400.0)
    height = _clamp((span_y + 2.0 * side_margin) * pixels_per_unit, 150.0, 1400.0)
    return int(width), int(height)


def _clamp(value: float, low: float, high: float) -> float:
    return max(low, min(high, value))


def _draw_svg(
    mol: Chem.Mol,
    options: rdMolDraw2D.MolDrawOptions,
    canvas: tuple[int, int],
    highlight_atoms: list[int] | None,
    *,
    transparent: bool,
) -> str:
    width, height = canvas
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.SetDrawOptions(options)
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=highlight_atoms or [])
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()
    return _strip_transparent_background(svg) if transparent else svg


def _strip_transparent_background(svg: str) -> str:
    """Drop RDKit's background rect (always the first ``<rect>`` element).

    RDKit versions differ: newer builds emit an alpha-0 fill, older builds
    still emit an opaque white rect for an alpha-0 background color. Either
    way the rect is the first element in the document, so removing it is the
    robust transparent-background fix.
    """
    return _FIRST_RECT_ELEMENT.sub("", svg, count=1)


def _draw_png(
    mol: Chem.Mol,
    options: rdMolDraw2D.MolDrawOptions,
    canvas: tuple[int, int],
    highlight_atoms: list[int] | None,
) -> bytes:
    try:
        drawer = rdMolDraw2D.MolDraw2DCairo(*canvas)
    except (AttributeError, ImportError) as exc:
        raise ChemGlyphRenderError(
            "PNG output requires the RDKit Cairo backend. Install a build with "
            "Cairo support (for example `pip install rdkit[cairo]`, or the "
            "conda-forge `rdkit` package), or use fmt='svg'."
        ) from exc
    drawer.SetDrawOptions(options)
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, highlightAtoms=highlight_atoms or [])
    drawer.FinishDrawing()
    data = drawer.GetDrawingText()
    return bytes(data)


def _stereo_warnings(mol: Chem.Mol) -> list[str]:
    centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True)
    unassigned = sum(1 for _, tag in centers if tag == "?")
    if unassigned:
        return [f"stereo centers without defined configuration: {unassigned}"]
    return []
