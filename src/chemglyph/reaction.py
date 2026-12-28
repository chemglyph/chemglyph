"""Reaction schemes at a profile's scale.

Every structure is drawn and checked as :func:`chemglyph.render_molecule`
does it, so all of them share one bond length and one letter size. Arrows,
plus signs, and conditions come from the typesetting module that also sets
equations. The parts are placed on a common axis and wrapped at the page
width, after an arrow or a plus sign.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field
from html import escape
from typing import Any
from xml.etree import ElementTree as ET

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor, rdFMCS
from rdkit.Chem.Draw.rdMolDraw2D import MeanBondLength
from rdkit.Geometry import Point2D

from .cdxml import ARROWS, PLAIN, SUBSCRIPT, SUPERSCRIPT, Writer
from .errors import (
    ChemGlyphError,
    ChemGlyphParseError,
    ChemGlyphReactionError,
    ChemGlyphRenderError,
    ChemGlyphStyleError,
)
from .formula import Run, hill_formula, text_runs
from .layout import check_layout
from .metadata import NAMESPACE
from .molecule import RenderResult, _rasterize_pt_svg, cdxml_structure, render_molecule
from .pdf import svg_to_pdf
from .profiles import PROFILES, RENAMED, Profile
from .svg_utils import content_viewbox
from .typeset import AXIS, Box, arrow_paths, runs_box, text_box

FORMATS = ("svg", "png", "pdf", "cdxml")
FULL_WIDTH_PT = 504.0  # 7 in, a two-column journal page
_LEGACY_UNIT = 0.36  # points per unit of the 0.1 option layout.max_width

# In em of the profile's font.
_GAP = 0.9  # around arrows
_PLUS_GAP = 0.7
_LINE = 1.22  # baseline distance of condition lines
_ARROW_MIN = 4.0
_ARROW_PAD = 0.5
_LABEL_GAP = 0.35  # between the arrow and the nearest condition line
_WRAP = 13.0  # condition lines longer than this break at a comma
_ROW_GAP = 2.2


@dataclass
class _Species:
    structure: str = ""
    text: str = ""
    number: str | None = None
    name: str | None = None
    coefficient: str = ""


@dataclass
class _Step:
    reactants: list[_Species]
    products: list[_Species]
    above: str
    below: str
    yield_text: str
    arrow: str


@dataclass
class _Item:
    """Something on the axis: its size relative to it, and what it is."""

    kind: str  # "species", "plus", or "arrow"
    width: float
    up: float
    down: float
    shapes: str  # SVG in points x UNITS, axis at y = 0, left edge at x = 0
    gap: float  # space before it
    species: _Species | None = None
    result: RenderResult | None = None
    centre: float = 0.0  # axis in the structure's own drawing, in points
    left: float = 0.0
    step: int = 0
    side: str = ""
    lines: tuple[list[list[Run]], list[list[Run]]] = ((), ())
    shifted: bool = False  # its gap also counts at the start of a row
    x: float = 0.0  # set by the layout
    y: float = 0.0


@dataclass
class ReactionResult:
    """A rendered scheme.

    ``report`` has ``verified`` (every structure passed the checks of
    :func:`chemglyph.render_molecule`), ``structures`` with the report of
    each, and ``steps`` with the atoms that differ between the two sides.
    """

    data: str | bytes
    fmt: str
    width_pt: float
    height_pt: float
    warnings: list[str] = field(default_factory=list)
    report: dict = field(default_factory=dict)


def render_reaction(spec: dict[str, Any]) -> str:
    """Draw a reaction scheme and return it as SVG.

    :func:`render_scheme` also gives PNG, PDF, and CDXML, the warnings, and
    the checks. Example::

        {
          "steps": [{
            "reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"],
            "products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "1"}],
            "conditions": {"above": "H2SO4 (cat.)", "below": "rt, 15 min"},
            "yield": "89%"
          }],
          "style": "acs1996"
        }
    """
    data = render_scheme(spec).data
    assert isinstance(data, str)
    return data


def render_scheme(
    spec: dict[str, Any], fmt: str = "svg", *, dpi: int = 300, transparent: bool = True
) -> ReactionResult:
    """Draw a reaction scheme or synthesis route (docs/reaction_schema.md).

    Args:
        spec: the scheme: ``steps``, ``style``, ``abbreviate``, ``online``,
            and ``layout``.
        fmt: ``svg``, ``png``, ``pdf``, or ``cdxml`` (for ChemDraw).
        dpi: PNG resolution.
        transparent: leave out the white background.

    Raises:
        ChemGlyphReactionError: the spec is malformed.
        ChemGlyphParseError: a structure cannot be read; the message says
            which one.
        ChemGlyphStyleError: unknown style or abbreviation.
        ChemGlyphRenderError: unknown ``fmt``, or a character the bundled
            fonts lack.
    """
    fmt = fmt.strip().lower()
    if fmt not in FORMATS:
        raise ChemGlyphRenderError(f"Unknown format {fmt!r}; choose one of: {', '.join(FORMATS)}")
    if not isinstance(spec, dict):
        raise ChemGlyphReactionError("spec must be an object with a list of steps")
    style = spec.get("style", "screen")
    style = RENAMED.get(style, style)
    if style not in PROFILES:
        raise ChemGlyphStyleError(f"Unknown style {style!r}; choose one of: {', '.join(PROFILES)}")
    profile = PROFILES[style]
    layout = spec.get("layout") or {}
    max_width = _max_width(layout)
    steps = _parse_steps(spec.get("steps"))

    options = {
        "style": style,
        "abbreviate": spec.get("abbreviate", False),
        "online": spec.get("online"),
    }
    drawn = _draw_structures(steps, options)
    if layout.get("orient", True):
        _orient(steps, drawn, options)
    rows, chained = _rows(steps, drawn, profile, max_width)
    if layout.get("align") == "arrow":
        _align_arrows(rows)
    warnings = _place(rows, profile, max_width)
    for result, label in drawn.values():
        warnings += [f"{label}: {warning}" for warning in result.warnings]
    reports = [_step_report(step, drawn) for step in steps]
    items = [item for row in rows for item in row]
    svg, width, height = _svg(items, profile, transparent)
    data: str | bytes = svg
    if fmt == "png":
        data = _rasterize_pt_svg(svg, dpi)
    elif fmt == "pdf":
        data = svg_to_pdf(svg, {"ChemGlyphReaction": "; ".join(r["smiles"] for r in reports)})
    elif fmt == "cdxml":
        data = _cdxml(items, steps, chained, profile)
    return ReactionResult(
        data=data,
        fmt=fmt,
        width_pt=width,
        height_pt=height,
        warnings=warnings,
        report={
            "profile": profile.name,
            "verified": all(result.report["verified"] for result, _ in drawn.values()),
            "structures": [{"label": label, **result.report} for result, label in drawn.values()],
            "steps": reports,
            "rows": len(rows),
        },
    )


def _max_width(layout: dict[str, Any]) -> float:
    value = layout.get("max_width_pt")
    if value is None and layout.get("max_width") is not None:
        value = float(layout["max_width"]) * _LEGACY_UNIT
    value = FULL_WIDTH_PT if value is None else float(value)
    if value <= 0:
        raise ChemGlyphReactionError("layout.max_width_pt must be positive")
    return value


def _parse_steps(raw_steps: Any) -> list[_Step]:
    if not isinstance(raw_steps, list) or not raw_steps:
        raise ChemGlyphReactionError("spec.steps must be a non-empty list")
    steps: list[_Step] = []
    for index, raw in enumerate(raw_steps):
        where = f"spec.steps[{index}]"
        if not isinstance(raw, dict):
            raise ChemGlyphReactionError(f"{where} must be an object")
        sides = []
        for side in ("reactants", "products"):
            if not isinstance(raw.get(side), list) or not raw[side]:
                raise ChemGlyphReactionError(f"{where}.{side} must be a non-empty list")
            sides.append(
                [_parse_species(item, f"{where}.{side}[{i}]") for i, item in enumerate(raw[side])]
            )
        conditions = raw.get("conditions") or {}
        if not isinstance(conditions, dict):
            raise ChemGlyphReactionError(f"{where}.conditions must be an object")
        arrow = raw.get("arrow", "forward")
        if arrow not in ARROWS:
            raise ChemGlyphReactionError(f"{where}.arrow must be one of {sorted(ARROWS)}")
        steps.append(
            _Step(
                reactants=sides[0],
                products=sides[1],
                above=str(conditions.get("above") or ""),
                below=str(conditions.get("below") or ""),
                yield_text=str(raw.get("yield") or ""),
                arrow=arrow,
            )
        )
    return steps


def _parse_species(raw: Any, where: str) -> _Species:
    if isinstance(raw, str):
        return _Species(structure=raw)
    if not isinstance(raw, dict):
        raise ChemGlyphReactionError(f"{where} must be a structure string or an object")
    unknown = set(raw) - {"structure", "text", "number", "name", "coefficient"}
    if unknown:
        raise ChemGlyphReactionError(f"{where} has unknown fields: {', '.join(sorted(unknown))}")
    if bool(raw.get("structure")) == bool(raw.get("text")):
        raise ChemGlyphReactionError(f"{where} needs either 'structure' or 'text'")
    coefficient = raw.get("coefficient")
    return _Species(
        structure=str(raw.get("structure") or ""),
        text=str(raw.get("text") or ""),
        number=str(raw["number"]) if raw.get("number") not in (None, "") else None,
        name=raw.get("name") or None,
        coefficient="" if coefficient in (None, "", 1, "1") else str(coefficient),
    )


def _key(species: _Species) -> tuple:
    return species.structure, species.number, species.name


def _draw_structures(
    steps: list[_Step], options: dict[str, Any]
) -> dict[tuple, tuple[RenderResult, str]]:
    """Draw each distinct structure once."""
    drawn: dict[tuple, tuple[RenderResult, str]] = {}
    for index, step in enumerate(steps):
        for side, species_list in (("reactant", step.reactants), ("product", step.products)):
            for position, species in enumerate(species_list):
                if not species.structure or _key(species) in drawn:
                    continue
                label = f"step {index + 1}, {side} {position + 1}"
                if species.number:
                    label += f" ({species.number})"
                try:
                    result = render_molecule(
                        species.structure,
                        number=species.number,
                        name=species.name,
                        **options,
                    )
                except ChemGlyphParseError as exc:
                    raise ChemGlyphParseError(f"{label}: {exc}") from exc
                except ChemGlyphError as exc:
                    raise type(exc)(f"{label}: {exc}") from exc
                drawn[_key(species)] = (result, label)
    return drawn


def _orient(steps: list[_Step], drawn: dict, options: dict[str, Any]) -> None:
    """Turn structures so that a skeleton keeps its orientation along the route.

    Each product is laid over the reactant it shares most with, and a reactant
    met again (or with another number) over its first drawing. A drawing is
    replaced only if the turned one has no layout problem. Structures given
    with their own coordinates stay as they are.
    """
    settled: list[Chem.Mol] = []
    done: set[tuple] = set()
    for step in steps:
        sources: list[Chem.Mol] = []
        for species in [*step.reactants, *step.products]:
            if not species.structure:
                continue
            key = _key(species)
            result, label = drawn[key]
            mol = result._parts["mol"]
            product = species in step.products
            references = sources if product else settled
            if key not in done and result.report["layout"]["method"] != "input" and references:
                turned = _laid_over(mol, references)
                if turned is not None:
                    again = render_molecule(
                        Chem.MolToMolBlock(turned),
                        number=species.number,
                        name=species.name,
                        **options,
                    )
                    same = again.canonical_smiles == result.canonical_smiles
                    clean = again.report["layout"]["severe"] <= result.report["layout"]["severe"]
                    if same and clean and again.report["verified"]:
                        drawn[key] = again, label
                        mol = again._parts["mol"]
            done.add(key)
            settled.append(mol)
            if not product:
                sources.append(mol)


def _laid_over(mol: Chem.Mol, references: list[Chem.Mol]) -> Chem.Mol | None:
    """The molecule turned, and mirrored if needed, onto the reference it shares most with.

    The drawing as a whole is moved, or its shared part takes the reference's
    coordinates, whichever fits; None if too little is shared or it already fits.
    """
    best: tuple[int, Chem.Mol, list[tuple[int, int]]] | None = None
    for reference in references:
        pairs = _shared_atoms(mol, reference)
        if len(pairs) >= 4 and (best is None or len(pairs) > best[0]):
            best = len(pairs), reference, pairs
    if best is None:
        return None
    _, reference, pairs = best
    target = reference.GetConformer().GetPositions()[[r for _, r in pairs], :2]
    mine = [m for m, _ in pairs]
    scale = MeanBondLength(mol) / (MeanBondLength(reference) or 1.0)
    target = target * scale
    candidates = []
    for flat in (mol, _redrawn_on(mol, pairs, target)):
        if flat is None:
            continue
        xy = flat.GetConformer().GetPositions()[:, :2]
        turn, misfit = _fit(xy[mine], target)
        copy = Chem.Mol(flat)
        for index, (x, y) in enumerate(xy @ turn):
            copy.GetConformer().SetAtomPosition(index, (float(x), float(y), 0.0))
        candidates.append((check_layout(copy).severe, misfit > 0.35 * scale, len(candidates), copy))
    severe, _, _, turned = min(candidates, key=lambda c: c[:3])
    return None if severe else turned


def _shared_atoms(mol: Chem.Mol, reference: Chem.Mol) -> list[tuple[int, int]]:
    """Atom pairs (mol, reference) of the largest common substructure."""
    found = rdFMCS.FindMCS(
        [mol, reference],
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        matchValences=False,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        timeout=2,
    )
    if found.canceled or not found.smartsString:
        return []
    query = Chem.MolFromSmarts(found.smartsString)
    right = reference.GetSubstructMatch(query)
    ways = mol.GetSubstructMatches(query, uniquify=False, maxMatches=64)
    if not right or not ways:
        return []
    # A symmetric part can be laid on itself in several ways; take the one
    # that agrees in bond orders (C=O on C=O, not on C-OH) and then fits best.
    target = reference.GetConformer().GetPositions()[list(right), :2]
    mine = mol.GetConformer().GetPositions()[:, :2]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in query.GetBonds()]

    def cost(way: tuple[int, ...]) -> tuple[int, float]:
        orders = sum(
            mol.GetBondBetweenAtoms(way[i], way[j]).GetBondType()
            != reference.GetBondBetweenAtoms(right[i], right[j]).GetBondType()
            for i, j in bonds
        )
        return orders, round(_fit(mine[list(way)], target)[1], 3)

    return list(zip(min(ways, key=cost), right, strict=True))


def _redrawn_on(mol: Chem.Mol, pairs: list[tuple[int, int]], target: np.ndarray):
    """A new layout with the shared atoms at the reference's coordinates."""
    unit = MeanBondLength(mol) / 1.5  # the depictor works with bonds of 1.5
    copy = Chem.Mol(mol)
    places = target / unit
    fixed = {m: Point2D(*map(float, places[i])) for i, (m, _) in enumerate(pairs)}
    try:
        rdDepictor.Compute2DCoords(copy, coordMap=fixed, canonOrient=False)
    except (RuntimeError, ValueError):
        return None
    return copy


def _fit(points: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, float]:
    """The rotation, or rotation and mirror, that brings points onto the target."""
    a, b = points - points.mean(axis=0), target - target.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    turn = u @ vt
    return turn, float(np.sqrt(((a @ turn - b) ** 2).sum(axis=1).mean()))


def _identities(species_list: list[_Species], drawn: dict) -> list[str]:
    return sorted(
        drawn[_key(s)][0].canonical_smiles if s.structure else f"text:{s.text}"
        for s in species_list
    )


def _rows(
    steps: list[_Step], drawn: dict, profile: Profile, max_width: float
) -> tuple[list[list[_Item]], list[bool]]:
    """Lay the scheme out in rows; also tells which steps continue the one before.

    A step whose reactants are the products just drawn goes on from them.
    Any other step starts a new row, because its reactants beside unrelated
    products would read as one mixture.
    """
    rows: list[list[_Item]] = []
    chained: list[bool] = []
    chain: list[_Item] = []
    size = profile.font_size_pt
    for index, step in enumerate(steps):
        goes_on = index > 0 and _identities(steps[index - 1].products, drawn) == _identities(
            step.reactants, drawn
        )
        chained.append(goes_on)
        if not goes_on:
            rows += _wrap(chain, max_width)
            chain = _side_items(step.reactants, drawn, profile, index, "reactants", 0.0)
        chain.append(_arrow_item(step, profile, index))
        chain += _side_items(step.products, drawn, profile, index, "products", _GAP * size)
    rows += _wrap(chain, max_width)
    return rows, chained


def _wrap(chain: list[_Item], max_width: float) -> list[list[_Item]]:
    """Break after an arrow or a plus sign, which stay at the end of their row."""
    units: list[list[_Item]] = []
    for item in chain:
        if item.kind == "species" or not units:
            units.append([item])
        else:
            units[-1].append(item)
    rows: list[list[_Item]] = []
    width = 0.0
    for unit in units:
        inner = sum(item.width for item in unit) + sum(item.gap for item in unit[1:])
        if rows and width + unit[0].gap + inner <= max_width:
            rows[-1] += unit
            width += unit[0].gap + inner
        else:
            rows.append(list(unit))
            width = inner
    return rows


def _side_items(
    species_list: list[_Species],
    drawn: dict,
    profile: Profile,
    step: int,
    side: str,
    gap: float,
) -> list[_Item]:
    items: list[_Item] = []
    size = profile.font_size_pt
    for index, species in enumerate(species_list):
        if index:
            plus = _on_axis(text_box("+", size), size)
            items.append(_text_item("plus", plus, _PLUS_GAP * size))
        item = _species_item(species, drawn, profile)
        item.gap = _PLUS_GAP * size if index else gap
        item.step, item.side = step, side
        items.append(item)
    return items


def _on_axis(box: Box, size: float) -> Box:
    """Text with its math axis, the middle of a plus sign, at y = 0."""
    shifted = Box()
    shifted.add(box, 0.0, AXIS * size)
    return shifted


def _text_item(kind: str, box: Box, gap: float = 0.0) -> _Item:
    shapes = _paths(box.paths, f"chemglyph-{kind}")
    return _Item(kind, box.width, -box.top, box.bottom, shapes, gap)


def _species_item(species: _Species, drawn: dict, profile: Profile) -> _Item:
    from .engine import UNITS_PER_PT as k

    size = profile.font_size_pt
    prefix = Box()
    if species.coefficient:
        prefix.add(_on_axis(text_box(species.coefficient, size), size))
        prefix.width += 0.35 * size
    if species.text:
        prefix.add(_on_axis(runs_box(text_runs(species.text), size), size), prefix.width)
        item = _text_item("species", prefix)
        item.species = species
        return item
    result = drawn[_key(species)][0]
    svg = result.data
    whole = content_viewbox(svg)
    # The axis runs through the middle of the structure, not of its number.
    bare = content_viewbox(re.sub(r"<path class='compound-number'[^>]*/>", "", svg))
    middle = bare.y + bare.height / 2
    shapes = _paths(prefix.paths, "chemglyph-coefficient")
    shapes += _translate(svg, prefix.width * k - whole.x, -middle)
    return _Item(
        "species",
        prefix.width + whole.width / k,
        (middle - whole.y) / k,
        (whole.y + whole.height - middle) / k,
        shapes,
        0.0,
        species=species,
        result=result,
        centre=middle / k,
        left=whole.x / k - prefix.width,
    )


def _condition_lines(text: str, size: float) -> list[list[Run]]:
    """Lines as written, and long ones broken after a comma or semicolon."""
    lines: list[list[Run]] = []
    for written in text.split("\n"):
        current = ""
        for piece in re.findall(r"[^,;，；]*(?:[,;，；]\s*|$)", written.strip()):
            if not piece:
                continue
            joined = current + piece
            if current and runs_box(text_runs(joined.strip()), size).width > _WRAP * size:
                lines.append(text_runs(current.strip()))
                current = piece
            else:
                current = joined
        if current.strip():
            lines.append(text_runs(current.strip()))
    return lines


def _arrow_item(step: _Step, profile: Profile, index: int) -> _Item:
    size = profile.font_size_pt
    above = _condition_lines(step.above, size)
    below = _condition_lines(step.below, size)
    if step.yield_text:
        below.append(text_runs(step.yield_text))
    boxes = [[runs_box(line, size) for line in lines] for lines in (above, below)]
    longest = max((box.width for group in boxes for box in group), default=0.0)
    length = max(_ARROW_MIN * size, longest + 2 * _ARROW_PAD * size)
    reach = 0.31 if step.arrow in ("equilibrium", "retro") else 0.20
    page = Box(length, -reach * size, reach * size)
    for number, box in enumerate(reversed(boxes[0])):
        baseline = -(reach + _LABEL_GAP) * size - number * _LINE * size
        page.add(box, (length - box.width) / 2, baseline)
    for number, box in enumerate(boxes[1]):
        baseline = (reach + _LABEL_GAP + 0.72) * size + number * _LINE * size
        page.add(box, (length - box.width) / 2, baseline)
    arrow = arrow_paths(step.arrow, length, profile.line_width_pt, size)
    shapes = _paths(arrow, f"chemglyph-arrow chemglyph-arrow-{step.arrow}")
    shapes += _paths(page.paths, "chemglyph-condition")
    return _Item(
        "arrow",
        length,
        -page.top,
        page.bottom,
        shapes,
        _GAP * size,
        step=index,
        lines=(above, below),
    )


def _align_arrows(rows: list[list[_Item]]) -> None:
    """Shift rows so that their first arrows start at the same place."""
    starts = []
    for row in rows:
        x = 0.0
        for index, item in enumerate(row):
            x += item.gap if index else 0.0
            if item.kind == "arrow":
                break
            x += item.width
        starts.append(x)
    for row, start in zip(rows, starts, strict=True):
        row[0].gap = max(starts) - start
        row[0].shifted = True


def _place(rows: list[list[_Item]], profile: Profile, max_width: float) -> list[str]:
    """Give every item its position; returns warnings."""
    warnings = []
    y = 0.0
    for number, row in enumerate(rows):
        x = row[0].gap if row[0].shifted else 0.0
        y += max(item.up for item in row)
        for index, item in enumerate(row):
            if index:
                x += item.gap
            item.x, item.y = x, y
            x += item.width
        if x > max_width + 0.5:
            warnings.append(
                f"row {number + 1} is {x:.0f} pt wide, more than the {max_width:.0f} pt allowed; "
                "shorten the conditions with line breaks or draw fewer reactants"
            )
        y += max(item.down for item in row) + _ROW_GAP * profile.font_size_pt
    return warnings


def _step_report(step: _Step, drawn: dict) -> dict:
    """Reaction SMILES and the atoms that differ between the two sides.

    Schemes leave out byproducts and reagents, so a difference is
    information, not an error.
    """
    sides = []
    smiles = []
    complete = True
    for species_list in (step.reactants, step.products):
        atoms: Counter[str] = Counter()
        parts = []
        for species in species_list:
            if not species.structure:
                complete = False
                continue
            mol = Chem.AddHs(drawn[_key(species)][0]._parts["mol"])
            count = int(species.coefficient) if species.coefficient.isdigit() else 1
            complete = complete and (species.coefficient == "" or species.coefficient.isdigit())
            for atom in mol.GetAtoms():
                atoms[atom.GetSymbol()] += count
            parts.append(drawn[_key(species)][0].canonical_smiles)
        sides.append(atoms)
        smiles.append(".".join(parts))
    lost, gained = sides[0] - sides[1], sides[1] - sides[0]
    return {
        "smiles": ">>".join(smiles),
        "balanced": (not lost and not gained) if complete else None,
        "only_in_reactants": hill_formula(dict(lost)) if lost else "",
        "only_in_products": hill_formula(dict(gained)) if gained else "",
    }


def _paths(paths: Iterable[str], class_name: str) -> str:
    from .engine import UNITS_PER_PT as k

    def scaled(path: str) -> str:
        return re.sub(r"-?\d+(?:\.\d+)?(?:e-?\d+)?", lambda m: f"{float(m.group()) * k:.1f}", path)

    return "".join(
        f'<path class="{class_name}" d="{scaled(path)}" style="fill:#000000;stroke:none"/>'
        for path in paths
    )


def _translate(svg: str, dx: float, dy: float) -> str:
    """The drawn shapes of an SVG (paths, ellipses, rectangles), moved.

    Coordinates are rewritten instead of using a transform, so the scheme has
    the same plain geometry as a single structure.
    """
    ET.register_namespace("", "http://www.w3.org/2000/svg")
    root = ET.fromstring(svg)
    shapes = []
    for element in root.iter():
        tag = element.tag.rsplit("}", 1)[-1]
        if tag not in ("path", "ellipse", "rect"):
            continue
        attributes = dict(element.attrib)
        if tag == "path":
            moves = iter((dx, dy) * 100_000)
            attributes["d"] = re.sub(
                r"-?\d*\.?\d+(?:[eE][-+]?\d+)?",
                lambda m, moves=moves: f"{float(m.group()) + next(moves):.1f}",
                attributes["d"],
            )
        else:
            for key, move in (("cx", dx), ("cy", dy), ("x", dx), ("y", dy)):
                if key in attributes:
                    attributes[key] = f"{float(attributes[key]) + move:.1f}"
        body = " ".join(f'{key}="{escape(value)}"' for key, value in attributes.items())
        shapes.append(f"<{tag} {body}/>")
    return "".join(shapes)


def _svg(items: list[_Item], profile: Profile, transparent: bool) -> tuple[str, float, float]:
    from . import __version__
    from .engine import UNITS_PER_PT as k

    groups = []
    for item in items:
        shapes = _translate(f"<svg>{item.shapes}</svg>", item.x * k, item.y * k)
        record = ""
        if item.result is not None:
            # The structure's own record; read_structure finds the first one.
            found = re.search(r"<metadata>.*?</metadata>", item.result.data, re.DOTALL)
            record = found.group() if found else ""
        groups.append(f'<g class="chemglyph-{item.kind}">{record}{shapes}</g>')
    body = "".join(groups)
    margin = profile.canvas_margin_pt * k
    box = content_viewbox(re.sub(r"<metadata>.*?</metadata>", "", f"<svg>{body}</svg>", flags=re.S))
    x, y = box.x - margin, box.y - margin
    width, height = box.width + 2 * margin, box.height + 2 * margin
    rect = (
        ""
        if transparent
        else f'<rect x="{x:.1f}" y="{y:.1f}" width="{width:.1f}" height="{height:.1f}" '
        'fill="#ffffff"/>'
    )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width / k:.2f}pt" '
        f'height="{height / k:.2f}pt" viewBox="{x:.1f} {y:.1f} {width:.1f} {height:.1f}">'
        f'<metadata><chemglyph:scheme xmlns:chemglyph="{NAMESPACE}" version="{__version__}" '
        f'profile="{profile.name}"/></metadata>{rect}{body}</svg>'
    )
    return svg, width / k, height / k


def _cdxml(items: list[_Item], steps: list[_Step], chained: list[bool], profile: Profile) -> str:
    """The scheme for ChemDraw, with its steps declared as reactions."""
    margin = 36.0
    size = profile.font_size_pt
    writer = Writer(profile)
    ids: dict[tuple[int, str], list[int]] = {}
    arrows: dict[int, tuple[int, int | None, int | None]] = {}
    for item in items:
        x, y = item.x + margin, item.y + margin
        baseline = y + AXIS * size
        if item.kind == "plus":
            writer.caption(x + item.width / 2, baseline, [[("+", PLAIN)]])
        elif item.kind == "arrow":
            kind = steps[item.step].arrow
            arrow = writer.arrow(kind, x, x + item.width, y)
            reach = 0.31 if kind in ("equilibrium", "retro") else 0.20
            captions: list[int | None] = []
            for where, lines in zip(("above", "below"), item.lines, strict=True):
                if not lines:
                    captions.append(None)
                    continue
                if where == "above":
                    first = y - (reach + _LABEL_GAP) * size - (len(lines) - 1) * _LINE * size
                else:
                    first = y + (reach + _LABEL_GAP + 0.72) * size
                faces = [[(run.text, _face(run)) for run in line] for line in lines]
                captions.append(writer.caption(x + item.width / 2, first, faces))
            arrows[item.step] = (arrow, captions[0], captions[1])
        else:
            ids.setdefault((item.step, item.side), []).append(_species_cdxml(writer, item, x, y))
    writer.tag("scheme", id=writer.new_id())
    for index in range(len(steps)):
        reactants = ids[(index - 1, "products") if chained[index] else (index, "reactants")]
        writer.step(reactants, ids[(index, "products")], *arrows[index])
    writer.lines.append("</scheme>")
    return writer.document()


def _face(run: Run) -> int:
    return {"sub": SUBSCRIPT, "sup": SUPERSCRIPT}.get(run.role, PLAIN)


def _species_cdxml(writer: Writer, item: _Item, x: float, y: float) -> int:
    size = writer.profile.font_size_pt
    species = item.species
    if item.result is None:
        runs = [(run.text, _face(run)) for run in text_runs(species.text)]
        if species.coefficient:
            runs.insert(0, (species.coefficient + " ", PLAIN))
        return writer.caption(x + item.width / 2, y + AXIS * size, [runs])
    if species.coefficient:
        width = text_box(species.coefficient, size).width
        writer.caption(x + width / 2, y + AXIS * size, [[(species.coefficient, PLAIN)]])
    parts = item.result._parts
    ox, oy = parts["drawing"].origin_pt
    structure = cdxml_structure(
        parts["drawing"], parts["record"], parts["abbreviated"], species.number
    )
    return writer.structure(structure, x - item.left + ox, y - item.centre + oy)
