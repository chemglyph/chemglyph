"""Mechanisms: structures step by step, with curved arrows anywhere between them.

Atoms are addressed by the atom-map numbers in the SMILES. Every frame is laid
out so that electron sources and targets face each other, its curved arrows
are routed around bonds and labels, and the arrows are followed electron by
electron (:mod:`chemglyph.electrons`): what they give is compared with the
next frame.
"""

from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor

from .cdxml import ARROWS, PLAIN, Writer
from .electrons import CurvedArrow, Outcome, countable, plain_smiles, push
from .errors import (
    ChemGlyphError,
    ChemGlyphParseError,
    ChemGlyphReactionError,
    ChemGlyphRenderError,
    ChemGlyphStyleError,
)
from .formula import text_runs
from .layout import check_layout
from .molecule import (
    RenderResult,
    _parse_structure,
    _prepare_for_drawing,
    _rasterize_pt_svg,
    _render_with_profile,
    cdxml_structure,
)
from .pdf import svg_to_pdf
from .profiles import PROFILES, RENAMED, Profile
from .reaction import (
    _GAP,
    _LABEL_GAP,
    _LINE,
    _PLUS_GAP,
    FORMATS,
    ReactionResult,
    _arrow_item,
    _face,
    _Item,
    _laid_over,
    _max_width,
    _on_axis,
    _paths,
    _place,
    _Step,
    _translate,
    _wrap,
)
from .svg_utils import content_viewbox
from .typeset import AXIS, Box, runs_box, text_box

# In em of the profile's font.
_LINK_GAP = 2.1  # between structures joined by a curved arrow
_HEAD = 0.50  # curved arrowhead: length, half its width
_HEAD_HALF = 0.17
_DOT = 0.075  # radius of an electron
_DOT_APART = 0.17  # half the distance of a pair

_SHORTEST = 1.35  # shorter arrows get crowded by their own head

_ANGLES = np.radians(np.arange(0, 360, 15))
_BENDS = (0.35, 0.55, 0.8)
_SAMPLES = 25


@dataclass
class _Species:
    structure: str = ""
    text: str = ""
    number: str | None = None
    name: str | None = None
    mol: Chem.Mol | None = None
    maps: dict[int, int] = field(default_factory=dict)  # map number -> atom
    layout: Any = None
    result: RenderResult | None = None
    # Set by the layout: shift from the structure's own drawing, in points.
    dx: float = 0.0
    dy: float = 0.0


@dataclass
class _Arrow:
    source: list[int]  # map numbers
    target: list[int]
    electrons: int


@dataclass
class _Curve:
    points: np.ndarray  # the four control points of a cubic curve
    electrons: int
    dots: list[tuple[float, float]]


@dataclass
class _Frame:
    species: list[_Species]
    arrows: list[_Arrow]
    label: str
    brackets: bool
    superscript: str
    step: _Step | None  # the arrow to the next frame
    curves: list[_Curve] = field(default_factory=list)
    item: _Item | None = None
    joint: tuple[int, int] | None = None  # structures laid out together
    pluses: list[float] = field(default_factory=list)
    box: tuple[float, float, float, float] = (0.0, 0.0, 0.0, 0.0)  # of the structures


def render_mechanism(
    spec: dict[str, Any], fmt: str = "svg", *, dpi: int = 300, transparent: bool = True
) -> ReactionResult:
    """Draw a mechanism with curved arrows (docs/mechanisms.md).

    Example, an SN2 reaction::

        {
          "frames": [
            {
              "species": ["[OH-:1]", "[CH3:2][Br:3]"],
              "arrows": [{"from": 1, "to": 2}, {"from": [2, 3], "to": 3}]
            },
            {"species": ["[CH3:2][OH:1]", "[Br-:3]"]}
          ],
          "style": "acs1996"
        }

    Args:
        spec: ``frames``, and optionally ``style``, ``layout``, ``lone_pairs``.
        fmt: ``svg``, ``png``, ``pdf``, or ``cdxml`` (for ChemDraw).
        dpi: PNG resolution.
        transparent: leave out the white background.

    ``report["steps"]`` says for each step whether its arrows give the next
    frame; a disagreement is also a warning.
    """
    fmt = fmt.strip().lower()
    if fmt not in FORMATS:
        raise ChemGlyphRenderError(f"Unknown format {fmt!r}; choose one of: {', '.join(FORMATS)}")
    if not isinstance(spec, dict):
        raise ChemGlyphReactionError("spec must be an object with a list of frames")
    style = spec.get("style", "screen")
    style = RENAMED.get(style, style)
    if style not in PROFILES:
        raise ChemGlyphStyleError(f"Unknown style {style!r}; choose one of: {', '.join(PROFILES)}")
    profile = PROFILES[style]
    max_width = _max_width(spec.get("layout") or {})
    frames = _parse_frames(spec.get("frames"))

    earlier: list[Chem.Mol] = []
    for number, frame in enumerate(frames, start=1):
        _orient(frame, earlier)
        for position, species in enumerate(frame.species, start=1):
            if species.mol is not None:
                _draw(species, profile, f"frame {number}, structure {position}")
        _compose(frame, profile, spec.get("lone_pairs", True))
        earlier = [s.mol for s in frame.species if s.mol is not None]
        whole = _as_placed(frame)
        if whole is not None:
            earlier.insert(0, whole)

    chain: list[_Item] = []
    for index, frame in enumerate(frames):
        frame.item.gap = _GAP * profile.font_size_pt if index else 0.0
        chain.append(frame.item)
        if frame.step is not None:
            chain.append(_arrow_item(frame.step, profile, index))
    rows = _wrap(chain, max_width)
    warnings = _place(rows, profile, max_width)
    items = [item for row in rows for item in row]
    steps = [_check(frame, after) for frame, after in zip(frames, [*frames[1:], None], strict=True)]
    for number, step in enumerate(steps, start=1):
        if step["status"] in ("impossible", "differs"):
            warnings.append(f"frame {number}: {step['detail']}")
    drawn = [
        (f"frame {i + 1}, structure {j + 1}", species.result)
        for i, frame in enumerate(frames)
        for j, species in enumerate(frame.species)
        if species.result is not None
    ]
    for label, result in drawn:
        warnings += [f"{label}: {warning}" for warning in result.warnings]
    svg, width, height = _svg(items, frames, profile, transparent)
    data: str | bytes = svg
    if fmt == "png":
        data = _rasterize_pt_svg(svg, dpi)
    elif fmt == "pdf":
        data = svg_to_pdf(svg, {"ChemGlyphMechanism": " >> ".join(_smiles(f) for f in frames)})
    elif fmt == "cdxml":
        data = _cdxml(items, frames, profile)
    return ReactionResult(
        data=data,
        fmt=fmt,
        width_pt=width,
        height_pt=height,
        warnings=warnings,
        report={
            "profile": profile.name,
            "verified": all(result.report["verified"] for _, result in drawn),
            "structures": [{"label": label, **result.report} for label, result in drawn],
            "steps": steps,
            "rows": len(rows),
        },
    )


# --- reading the spec -------------------------------------------------------------


def _parse_frames(raw_frames: Any) -> list[_Frame]:
    if not isinstance(raw_frames, list) or not raw_frames:
        raise ChemGlyphReactionError("spec.frames must be a non-empty list")
    frames = []
    for index, raw in enumerate(raw_frames):
        where = f"spec.frames[{index}]"
        if not isinstance(raw, dict):
            raise ChemGlyphReactionError(f"{where} must be an object")
        known = {
            "species",
            "arrows",
            "label",
            "brackets",
            "superscript",
            "arrow",
            "conditions",
        }
        _refuse_unknown(raw, known, where)
        if not isinstance(raw.get("species"), list) or not raw["species"]:
            raise ChemGlyphReactionError(f"{where}.species must be a non-empty list")
        species = [_parse_species(s, f"{where}.species[{i}]") for i, s in enumerate(raw["species"])]
        seen = Counter(number for s in species for number in s.maps)
        twice = [str(number) for number, count in seen.items() if count > 1]
        if twice:
            raise ChemGlyphReactionError(
                f"{where} uses atom-map number {', '.join(twice)} more than once"
            )
        arrows = raw.get("arrows") or []
        if not isinstance(arrows, list):
            raise ChemGlyphReactionError(f"{where}.arrows must be a list")
        conditions = raw.get("conditions") or {}
        if not isinstance(conditions, dict):
            raise ChemGlyphReactionError(f"{where}.conditions must be an object")
        kind = raw.get("arrow", "forward")
        if kind not in ARROWS:
            raise ChemGlyphReactionError(f"{where}.arrow must be one of {sorted(ARROWS)}")
        step = None
        if index < len(raw_frames) - 1:
            above, below = (str(conditions.get(side) or "") for side in ("above", "below"))
            step = _Step([], [], above, below, "", kind)
        frames.append(
            _Frame(
                species=species,
                arrows=[
                    _parse_arrow(a, sorted(seen), f"{where}.arrows[{i}]")
                    for i, a in enumerate(arrows)
                ],
                label=str(raw.get("label") or ""),
                brackets=bool(raw.get("brackets") or raw.get("superscript")),
                superscript=str(raw.get("superscript") or ""),
                step=step,
            )
        )
    return frames


def _refuse_unknown(raw: dict, known: set[str], where: str) -> None:
    unknown = sorted(set(raw) - known)
    if unknown:
        raise ChemGlyphReactionError(f"{where} has unknown fields: {', '.join(unknown)}")


def _parse_species(raw: Any, where: str) -> _Species:
    if isinstance(raw, str):
        raw = {"structure": raw}
    if not isinstance(raw, dict):
        raise ChemGlyphReactionError(f"{where} must be a structure string or an object")
    _refuse_unknown(raw, {"structure", "text", "number", "name"}, where)
    if bool(raw.get("structure")) == bool(raw.get("text")):
        raise ChemGlyphReactionError(f"{where} needs either 'structure' or 'text'")
    species = _Species(
        structure=str(raw.get("structure") or ""),
        text=str(raw.get("text") or ""),
        number=str(raw["number"]) if raw.get("number") not in (None, "") else None,
        name=raw.get("name") or None,
    )
    if species.structure:
        try:
            mol = _with_mapped_hydrogens(species.structure)
        except ChemGlyphParseError as exc:
            raise ChemGlyphParseError(f"{where}: {exc}") from exc
        for atom in mol.GetAtoms():
            if atom.GetAtomMapNum():
                if atom.GetAtomMapNum() in species.maps:
                    raise ChemGlyphReactionError(
                        f"{where} uses atom-map number {atom.GetAtomMapNum()} more than once"
                    )
                species.maps[atom.GetAtomMapNum()] = atom.GetIdx()
                atom.SetAtomMapNum(0)  # a handle, not part of the drawing
        species.mol, species.layout = _prepare_for_drawing(mol)
    return species


def _with_mapped_hydrogens(structure: str) -> Chem.Mol:
    """The structure, keeping explicit hydrogens that have a map number."""
    mol = _parse_structure(structure)
    if "[H" not in structure and "[2H" not in structure:
        return mol
    options = Chem.SmilesParserParams()
    options.removeHs = False
    full = Chem.MolFromSmiles(structure.strip(), options)
    if full is None:
        return mol
    keep = Chem.RemoveHsParameters()
    keep.removeMapped = False
    return Chem.RemoveHs(full, keep)


def _parse_arrow(raw: Any, available: list[int], where: str) -> _Arrow:
    if not isinstance(raw, dict):
        raise ChemGlyphReactionError(f"{where} must be an object with 'from' and 'to'")
    _refuse_unknown(raw, {"from", "to", "electrons"}, where)
    ends = []
    for side in ("from", "to"):
        value = raw.get(side)
        numbers = value if isinstance(value, list) else [value]
        if (
            len(numbers) not in (1, 2)
            or not all(isinstance(n, int) and not isinstance(n, bool) for n in numbers)
            or len(set(numbers)) != len(numbers)
        ):
            raise ChemGlyphReactionError(
                f"{where}.{side} must be an atom-map number, or two of them for a bond"
            )
        missing = [str(n) for n in numbers if n not in available]
        if missing:
            raise ChemGlyphReactionError(
                f"{where}.{side}: no atom of this frame has map number {', '.join(missing)}; "
                f"it has {', '.join(map(str, available)) or 'none'}. Write it in the SMILES, "
                "as in [OH-:1] or, for a hydrogen that moves, [H:2][O:1]C"
            )
        ends.append(list(numbers))
    if ends[0] == ends[1] or (len(ends[0]) == len(ends[1]) == 2 and set(ends[0]) == set(ends[1])):
        raise ChemGlyphReactionError(f"{where} starts where it ends")
    electrons = raw.get("electrons", 2)
    if electrons not in (1, 2):
        raise ChemGlyphReactionError(f"{where}.electrons must be 2, or 1 for a fishhook")
    return _Arrow(ends[0], ends[1], electrons)


# --- layout -----------------------------------------------------------------------


def _owner(frame: _Frame, number: int) -> int:
    return next(i for i, species in enumerate(frame.species) if number in species.maps)


def _links(frame: _Frame) -> list[tuple[int, list[int], int, list[int], _Arrow]]:
    """Arrows between structures: (from species, its atoms, to species, its atoms, arrow)."""
    links = []
    for arrow in frame.arrows:
        owners: dict[int, list[int]] = {}
        for number in [*arrow.source, *arrow.target]:
            atoms = owners.setdefault(_owner(frame, number), [])
            if number not in atoms:
                atoms.append(number)
        if len(owners) == 2:
            (a, ones), (b, others) = sorted(owners.items())
            links.append((a, ones, b, others, arrow))
    return links


def _forming(frame: _Frame) -> list[tuple[int, int]]:
    """Pairs of map numbers that the arrows connect and that have no bond yet."""
    pairs = []
    for arrow in frame.arrows:
        if len(arrow.target) == 2:
            pair = tuple(arrow.target)
        elif len(arrow.source) == 1:
            pair = (arrow.source[0], arrow.target[0])
        else:
            continue
        same = _owner(frame, pair[0]) == _owner(frame, pair[1])
        if (not same or not _bonded(frame, list(pair))) and pair[::-1] not in pairs:
            pairs.append(pair)
    return list(dict.fromkeys(pairs))


def _fold(frame: _Frame) -> tuple[int, int] | None:
    """Lay out a cyclic step as the ring it goes through.

    A chain whose ends join is folded, and two structures joined at two places
    (a cycloaddition) face each other. Returns the pair placed together.
    """
    pairs = _forming(frame)
    for species in frame.species:
        inside = [p for p in pairs if all(n in species.maps for n in p)]
        if inside and species.layout[0] != "input":
            bonds = [tuple(species.maps[n] for n in p) for p in inside]
            xy = _ring_layout(species.mol, bonds)
            if xy is not None:
                _set_positions(species.mol, xy)
    between: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for first, second in pairs:
        a, b = _owner(frame, first), _owner(frame, second)
        if a != b:
            pair = (first, second) if a < b else (second, first)
            between.setdefault((min(a, b), max(a, b)), []).append(pair)
    for (a, b), joined in between.items():
        left, right = frame.species[a], frame.species[b]
        if len(joined) < 2 or b != a + 1 or "input" in (left.layout[0], right.layout[0]):
            continue
        offset = left.mol.GetNumAtoms()
        both = Chem.CombineMols(left.mol, right.mol)
        bonds = [(left.maps[i], offset + right.maps[j]) for i, j in joined]
        xy = _ring_layout(both, bonds)
        if xy is None:
            continue
        across = xy[[j for _, j in bonds]].mean(axis=0) - xy[[i for i, _ in bonds]].mean(axis=0)
        turn = math.atan2(across[1], across[0])
        c, s = math.cos(turn), math.sin(turn)
        xy = xy @ np.array([[c, -s], [s, c]])
        _set_positions(left.mol, xy[:offset])
        _set_positions(right.mol, xy[offset:])
        frame.joint = (a, b)
        return a, b
    return None


def _ring_layout(mol: Chem.Mol, bonds: list[tuple[int, int]]) -> np.ndarray | None:
    """Coordinates of the molecule as if the given bonds were there."""
    closed = Chem.RWMol(mol)
    for i, j in bonds:
        if closed.GetBondBetweenAtoms(i, j) is None:
            closed.AddBond(i, j, Chem.BondType.SINGLE)
    return _fresh_positions(closed)


def _fresh_positions(mol: Chem.RWMol) -> np.ndarray | None:
    flat = mol.GetMol()
    flat.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(flat)
    try:
        rdDepictor.Compute2DCoords(flat, canonOrient=True)
    except (RuntimeError, ValueError):
        return None
    plain = Chem.Mol(flat)  # judged by its shape; the guide's stereo is not the molecule's
    Chem.RemoveStereochemistry(plain)
    if check_layout(plain).severe:
        return None
    return flat.GetConformer().GetPositions()[:, :2]


def _set_positions(mol: Chem.Mol, xy: np.ndarray) -> None:
    conformer = mol.GetConformer()
    for index, (x, y) in enumerate(xy):
        conformer.SetAtomPosition(index, (float(x), float(y), 0.0))


def _stretch_eliminations(frame: _Frame) -> None:
    """Draw H-C-C-X with H and X on opposite sides, where one goes as the other comes.

    The pattern is an arrow from the bond a-k into the bond k-l together with
    one that leaves the bond l-b.
    """
    for species in frame.species:
        if species.mol is None or species.layout[0] == "input":
            continue
        inside = [a for a in frame.arrows if all(n in species.maps for n in a.source + a.target)]
        for arrow in inside:
            if len(arrow.source) != 2 or len(arrow.target) != 2:
                continue
            shared = set(arrow.source) & set(arrow.target)
            if len(shared) != 1:
                continue
            k = shared.pop()
            a = next(n for n in arrow.source if n != k)
            far = next(n for n in arrow.target if n != k)
            ends = [
                n
                for other in inside
                if other is not arrow and len(other.source) == 2 and far in other.source
                for n in other.source
                if n not in (far, k)
            ]
            if not ends:
                continue
            i, j, m, n = (species.maps[x] for x in (a, k, far, ends[0]))
            bond = species.mol.GetBondBetweenAtoms(j, m)
            if bond is None or bond.IsInRing() or bond.GetBondType() != Chem.BondType.SINGLE:
                continue
            guide = Chem.RWMol(species.mol)
            double = guide.GetBondBetweenAtoms(j, m)
            double.SetBondType(Chem.BondType.DOUBLE)
            first = double.GetBeginAtomIdx() == j
            double.SetStereoAtoms(*((i, n) if first else (n, i)))
            double.SetStereo(Chem.BondStereo.STEREOTRANS)
            xy = _fresh_positions(guide)
            if xy is not None:
                _set_positions(species.mol, xy)


def _bring_migrating_groups_near(frame: _Frame) -> None:
    """In a 1,2-shift, put the group that moves next to the atom it moves to.

    Around an atom with four neighbours the two can lie on opposite sides, and
    the arrow would cross a bond; then two neighbours trade places.
    """
    for species in frame.species:
        if species.mol is None or species.layout[0] == "input":
            continue
        for arrow in frame.arrows:
            if len(arrow.source) != 2 or len(arrow.target) != 1:
                continue
            if not all(n in species.maps for n in arrow.source + arrow.target):
                continue
            if arrow.target[0] in arrow.source:
                continue
            goal = species.maps[arrow.target[0]]
            ends = [species.maps[n] for n in arrow.source]
            for centre, group in (ends, ends[::-1]):
                if species.mol.GetBondBetweenAtoms(centre, goal) is not None:
                    _swap_towards(species.mol, centre, group, goal)
                    break


def _swap_towards(mol: Chem.Mol, centre: int, group: int, goal: int) -> None:
    xy = mol.GetConformer().GetPositions()[:, :2]
    around = [n.GetIdx() for n in mol.GetAtomWithIdx(centre).GetNeighbors()]

    def angle(atom: int) -> float:
        dx, dy = xy[atom] - xy[centre]
        return math.atan2(dy, dx)

    order = sorted(around, key=angle)
    place = order.index(goal)
    beside = [order[place - 1], order[(place + 1) % len(order)]]
    if len(order) < 4 or group in beside:
        return
    for other in beside:
        moved = xy.copy()
        possible = True
        for atom, to in ((group, other), (other, group)):
            branch = _branch(mol, centre, atom)
            if branch is None:
                possible = False
                break
            turn = angle(to) - angle(atom)
            c, s = math.cos(turn), math.sin(turn)
            matrix = np.array([[c, s], [-s, c]])
            moved[branch] = (xy[branch] - xy[centre]) @ matrix + xy[centre]
        if possible:
            trial = Chem.Mol(mol)
            _set_positions(trial, moved)
            if not check_layout(trial).severe:
                _set_positions(mol, moved)
                return


def _branch(mol: Chem.Mol, centre: int, start: int) -> list[int] | None:
    """The atoms beyond the bond centre-start, or None if a ring leads back."""
    if mol.GetBondBetweenAtoms(centre, start).IsInRing():
        return None
    seen, todo = {centre, start}, [start]
    while todo:
        for neighbour in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
            if neighbour.GetIdx() not in seen:
                seen.add(neighbour.GetIdx())
                todo.append(neighbour.GetIdx())
    return sorted(seen - {centre})


def _straighten(mol: Chem.Mol) -> None:
    """Turn a drawing by less than 15 degrees so that its bonds lie on the 30-degree grid."""
    xy = mol.GetConformer().GetPositions()[:, :2]
    bonds = [b for b in mol.GetBonds() if b.IsInRing()] or list(mol.GetBonds())
    angles = [math.atan2(*(xy[b.GetEndAtomIdx()] - xy[b.GetBeginAtomIdx()])[::-1]) for b in bonds]
    if not angles:
        return
    off = sum(complex(math.cos(12 * a), math.sin(12 * a)) for a in angles)
    if abs(off) < 0.3 * len(angles):
        return  # no common grid, as in a cage
    turn = math.atan2(off.imag, off.real) / 12
    c, s = math.cos(turn), math.sin(turn)
    _set_positions(mol, xy @ np.array([[c, -s], [s, c]]))


def _double_bonds_where_arrows_start(frame: _Frame) -> None:
    """Pick the Kekule form in which the arrows' aromatic bonds are the double ones."""
    for species in frame.species:
        if species.mol is None or not any(b.GetIsAromatic() for b in species.mol.GetBonds()):
            continue

        def bonds(ends: list[list[int]], species=species) -> list[int]:
            found = []
            for numbers in ends:
                if len(numbers) == 2 and all(n in species.maps for n in numbers):
                    bond = species.mol.GetBondBetweenAtoms(*(species.maps[n] for n in numbers))
                    if bond is not None and bond.GetIsAromatic():
                        found.append(bond.GetIdx())
            return found

        double = bonds([arrow.source for arrow in frame.arrows])
        single = bonds([arrow.target for arrow in frame.arrows])
        if not double and not single:
            continue
        best = None
        for form in Chem.ResonanceMolSupplier(species.mol, Chem.KEKULE_ALL, maxStructs=200):
            if form is None:
                continue
            orders = [bond.GetBondType() for bond in form.GetBonds()]
            hits = sum(orders[i] == Chem.BondType.DOUBLE for i in double)
            hits += sum(orders[i] == Chem.BondType.SINGLE for i in single)
            if best is None or hits > best[0]:
                best = (hits, orders)
        if best is None:
            continue
        fixed = Chem.RWMol(species.mol)
        Chem.Kekulize(fixed, clearAromaticFlags=True)
        for bond, order in zip(fixed.GetBonds(), best[1], strict=True):
            bond.SetBondType(order)
        species.mol = fixed.GetMol()


def _write_out_methyl(mol: Chem.Mol) -> None:
    """Label the carbon in H3C-Br or H-CH3, which would be a bare line."""
    if mol.GetNumHeavyAtoms() != 2 and mol.GetNumAtoms() != 2:
        return
    for atom in mol.GetAtoms():
        plain = atom.GetAtomicNum() == 6 and not atom.GetFormalCharge() and not atom.GetIsotope()
        if plain and atom.GetDegree() == 1 and not atom.GetNumRadicalElectrons():
            count = atom.GetTotalNumHs()
            hydrogens = "" if not count else "H" if count == 1 else f"H<sub>{count}</sub>"
            atom.SetProp("_displayLabel", f"C{hydrogens}")
            atom.SetProp("_displayLabelW", f"{hydrogens}C")


def _hide_drawn_electrons(frame: _Frame) -> None:
    """The unpaired electron an arrow starts from is drawn with the arrow."""
    from .engine import OWN_ELECTRONS

    for arrow in frame.arrows:
        if arrow.electrons == 1 and len(arrow.source) == 1:
            species = frame.species[_owner(frame, arrow.source[0])]
            species.mol.GetAtomWithIdx(species.maps[arrow.source[0]]).SetProp(OWN_ELECTRONS, "1")


def _orient(frame: _Frame, earlier: list[Chem.Mol]) -> None:
    """Turn the structures: as in the frame before, and reacting ends towards each other."""
    _double_bonds_where_arrows_start(frame)
    _hide_drawn_electrons(frame)
    _stretch_eliminations(frame)
    joint = _fold(frame)
    links = _links(frame)
    for index, species in enumerate(frame.species):
        if species.mol is None:
            continue
        _write_out_methyl(species.mol)
        if species.layout[0] == "input":
            continue
        if joint and index in joint:
            species.layout = (species.layout[0], check_layout(species.mol))
            continue
        kept = False
        if earlier and species.mol.GetNumAtoms() >= 4:
            turned = _laid_over(species.mol, earlier)
            if turned is not None:
                species.mol, kept = turned, True
            _straighten(species.mol)
        facing = []
        for a, ones, b, others, arrow in links:
            if index == a:
                facing.append((ones, 1.0, arrow))
            elif index == b:
                facing.append((others, -1.0, arrow))
        if facing and species.mol.GetNumAtoms() > 1:
            _face_partner(frame, species, facing, kept)
    _bring_migrating_groups_near(frame)
    for index, species in enumerate(frame.species):
        if species.mol is None or species.layout[0] == "input" or index in (joint or ()):
            continue
        species.layout = (species.layout[0], check_layout(species.mol))


def _face_partner(frame: _Frame, species: _Species, facing: list, kept: bool) -> None:
    """Pick the turn and mirror image that brings the reacting atoms to the partner's side."""
    conformer = species.mol.GetConformer()
    xy = conformer.GetPositions()[:, :2]
    bonds = [
        np.linalg.norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()])
        for b in species.mol.GetBonds()
    ]
    unit = float(np.mean(bonds)) if bonds else 1.0
    leaving = [
        (arrow.source, arrow.target)
        for arrow in frame.arrows
        if len(arrow.source) == 2 and all(n in species.maps for n in arrow.source)
    ]
    best = None
    for mirror in (1.0, -1.0):
        for degrees in range(0, 360, 30):
            turn = math.radians(degrees)
            matrix = np.array([[math.cos(turn), math.sin(turn)], [-math.sin(turn), math.cos(turn)]])
            moved = (xy * (mirror, 1.0)) @ matrix
            steps = min(degrees, 360 - degrees) / 30
            cost = (0.30 if kept else 0.10) * (steps > 0) + 0.02 * steps
            cost += 0.12 * (degrees % 60 != 0) + (0.25 if kept else 0.06) * (mirror < 0)
            for numbers, side, arrow in facing:
                atoms = [species.maps[n] for n in numbers]
                anchor = moved[atoms].mean(axis=0)
                ahead = (moved[:, 0] - anchor[0]) * side / unit
                aside = np.abs(moved[:, 1] - anchor[1]) / unit
                in_way = (ahead > 0.3) & (aside < 0.9 + 0.5 * ahead)
                in_way[atoms] = False
                cost += 0.8 * max(0.0, float(ahead.max())) + 0.5 * float(in_way.sum())
                if len(numbers) == 2:  # a hydride or proton that is handed over goes ahead
                    first, second = (species.mol.GetAtomWithIdx(a) for a in atoms)
                    if (first.GetAtomicNum() == 1) != (second.GetAtomicNum() == 1):
                        h = atoms[0] if first.GetAtomicNum() == 1 else atoms[1]
                        cost -= 1.6 * float(moved[h][0] - anchor[0]) * side / unit
                # The bond that breaks at the attacked atom points away from the partner.
                for source, _ in leaving:
                    if len(numbers) == 1 and numbers[0] in source and arrow.source != source:
                        other = species.maps[next(n for n in source if n != numbers[0])]
                        away = moved[other] - anchor
                        away = away / (np.linalg.norm(away) or 1.0)
                        cost += 0.35 * (1.0 + float(away[0]) * side)
            if best is None or cost < best[0] - 1e-6:
                best = (cost, moved)
    for index, (x, y) in enumerate(best[1]):
        conformer.SetAtomPosition(index, (float(x), float(y), 0.0))


def _draw(species: _Species, profile: Profile, label: str) -> None:
    try:
        species.result = _render_with_profile(
            species.mol,
            profile,
            "svg",
            layout=species.layout,
            size=None,
            transparent=True,
            show_atom_indices=False,
            highlight_atoms=None,
            dpi=300,
            name=species.name,
            number=species.number,
        )
    except ChemGlyphError as exc:
        raise type(exc)(f"{label}: {exc}") from exc


def _as_placed(frame: _Frame) -> Chem.Mol | None:
    """The structures of a cyclic step with their new bonds, for turning the next frame."""
    if frame.joint is None:
        return None
    left, right = (frame.species[i] for i in frame.joint)
    offset = left.mol.GetNumAtoms()
    whole = Chem.RWMol(Chem.CombineMols(left.mol, right.mol))
    for i, j in _forming(frame):
        if i in right.maps:
            i, j = j, i
        if i in left.maps and j in right.maps:
            whole.AddBond(left.maps[i], offset + right.maps[j], Chem.BondType.SINGLE)
    mol = whole.GetMol()
    mol.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(mol)
    return mol


def _place_atom(species: _Species, atom: int) -> np.ndarray:
    """An atom's position in the frame, in points, y down."""
    drawing = species.result._parts["drawing"]
    x, y, _ = drawing.mol.GetConformer().GetPositions()[atom]
    ox, oy = drawing.origin_pt
    return np.array([ox + x + species.dx, oy - y + species.dy])


def _set_beside(left: _Species, right: _Species, profile: Profile) -> None:
    """Put the second of two structures laid out together where the layout has it, moved apart."""
    unit = left.result._parts["drawing"].points_per_unit
    anchor = left.mol.GetConformer().GetPositions()[0]
    mine = right.mol.GetConformer().GetPositions()[0]
    apart = 0.75 * profile.bond_length_pt
    wanted = _place_atom(left, 0) + np.array(
        [(mine[0] - anchor[0]) * unit + apart, -(mine[1] - anchor[1]) * unit]
    )
    right.dx, right.dy = (0.0, 0.0)
    right.dx, right.dy = map(float, wanted - _place_atom(right, 0))


def _compose(frame: _Frame, profile: Profile, lone_pairs: bool) -> None:
    """Place the structures of a frame on its axis, y = 0, and route its arrows."""
    from .engine import UNITS_PER_PT as k
    from .engine import _flatten

    size = profile.font_size_pt
    links = _links(frame)
    linked = {(a, b) for a, _, b, _, _ in links}
    shapes = []
    x = 0.0
    boxes = []
    for index, species in enumerate(frame.species):
        if index:
            if (index - 1, index) in linked:
                x += _LINK_GAP * size
            else:
                plus = _on_axis(text_box("+", size), size)
                x += _PLUS_GAP * size
                moved = Box()
                moved.add(plus, x)
                shapes.append(_paths(moved.paths, "chemglyph-plus"))
                frame.pluses.append(x + plus.width / 2)
                x += plus.width + _PLUS_GAP * size
        if species.result is None:
            box = _on_axis(runs_box(text_runs(species.text), size), size)
            moved = Box()
            moved.add(box, x)
            shapes.append(_paths(moved.paths, "chemglyph-species"))
            species.dx = x
            boxes.append((x, box.top, x + box.width, box.bottom))
            x += box.width
            continue
        svg = species.result.data
        whole = content_viewbox(svg)
        species.dx = x - whole.x / k
        heights = [_place_atom(species, a.GetIdx())[1] for a in species.mol.GetAtoms()]
        species.dy = -(min(heights) + max(heights)) / 2
        if frame.joint == (index - 1, index):
            _set_beside(frame.species[index - 1], species, profile)
            x = whole.x / k + species.dx
        # Joined structures: bring the two ends of the arrow to one height.
        for a, ones, b, others, _ in links:
            if b == index and frame.joint != (index - 1, index):
                mine = np.mean([_place_atom(species, species.maps[n]) for n in others], axis=0)
                partner = frame.species[a]
                theirs = np.mean([_place_atom(partner, partner.maps[n]) for n in ones], axis=0)
                species.dy += float(theirs[1] - mine[1])
                break
        shapes.append(_translate(svg, species.dx * k, species.dy * k))
        boxes.append(
            (
                x,
                whole.y / k + species.dy,
                x + whole.width / k,
                (whole.y + whole.height) / k + species.dy,
            )
        )
        x += whole.width / k
    drawn = "".join(shapes)
    segments = [
        segment for d in re.findall(r'<path [^>]*?\bd="([^"]+)"', drawn) for segment in _flatten(d)
    ]
    edges = np.array(segments) / k if segments else np.zeros((1, 4))
    frame.curves = _route(frame, edges, profile, lone_pairs)
    dots = [dot for curve in frame.curves for dot in curve.dots]
    if dots:
        shapes.append(_paths([_disc(*dot, _DOT * size) for dot in dots], "chemglyph-electron"))
    for curve in frame.curves:
        shapes.append(_curve_shapes(curve, profile))

    left, top = min(b[0] for b in boxes), min(b[1] for b in boxes)
    right, bottom = max(b[2] for b in boxes), max(b[3] for b in boxes)
    for curve in frame.curves:
        points = _bezier(curve.points[None], np.linspace(0, 1, 40))[0]
        reach = _HEAD_HALF * size
        left, top = min(left, points[:, 0].min() - reach), min(top, points[:, 1].min() - reach)
        right = max(right, points[:, 0].max() + reach)
        bottom = max(bottom, points[:, 1].max() + reach)
    if frame.brackets:
        pad, arm, line = 0.5 * size, 0.45 * size, profile.line_width_pt
        left, right, top, bottom = left - pad, right + pad, top - pad, bottom + pad
        shapes.append(_brackets((left, top, right, bottom), arm, line))
        if frame.superscript:
            mark = text_box(frame.superscript, 0.8 * size)
            moved = Box()
            moved.add(mark, right + 0.2 * size, top + 0.45 * size)
            shapes.append(_paths(moved.paths, "chemglyph-superscript"))
            right += 0.2 * size + mark.width
            top = min(top, top + 0.45 * size + mark.top)
    frame.box = (left, top, right, bottom)
    if frame.label:
        text = runs_box(text_runs(frame.label), size)
        moved = Box()
        baseline = bottom + 1.3 * size
        moved.add(text, (left + right - text.width) / 2, baseline)
        shapes.append(_paths(moved.paths, "chemglyph-label"))
        left, right = (
            min(left, (left + right - text.width) / 2),
            max(right, (left + right + text.width) / 2),
        )
        bottom = baseline + text.bottom
    body = _translate(f"<svg>{''.join(shapes)}</svg>", -left * k, 0.0)
    for species in frame.species:
        species.dx -= left
    for curve in frame.curves:
        curve.points = curve.points - (left, 0.0)
        curve.dots = [(dx - left, dy) for dx, dy in curve.dots]
    frame.pluses = [value - left for value in frame.pluses]
    frame.box = (frame.box[0] - left, frame.box[1], frame.box[2] - left, frame.box[3])
    frame.item = _Item("species", right - left, -top, bottom, body, 0.0)


def _brackets(box: tuple[float, float, float, float], arm: float, line: float) -> str:
    left, top, right, bottom = box
    paths = []
    for x, way in ((left, 1), (right, -1)):
        paths.append(
            f"M {x + way * arm},{top} L {x},{top} L {x},{bottom} L {x + way * arm},{bottom} "
            f"L {x + way * arm},{bottom - line} L {x + way * line},{bottom - line} "
            f"L {x + way * line},{top + line} L {x + way * arm},{top + line} Z"
        )
    return _paths(paths, "chemglyph-bracket")


# --- curved arrows ------------------------------------------------------------------


@dataclass
class _End:
    """A place where an arrow can start or stop, and the direction out of it."""

    point: np.ndarray
    out: np.ndarray
    cost: float
    dots: list[tuple[float, float]] = field(default_factory=list)


def _route(frame: _Frame, edges: np.ndarray, profile: Profile, lone_pairs: bool) -> list[_Curve]:
    """Give every arrow the curve that stays clearest of bonds, labels, and other arrows."""
    size = profile.font_size_pt
    choices = []
    for arrow in frame.arrows:
        toward = _centre(frame, arrow.target) - _centre(frame, arrow.source)
        starts = _ends(frame, arrow.source, edges, size, toward, arrow, lone_pairs, True)
        stops = _ends(frame, arrow.target, edges, size, -toward, arrow, lone_pairs, False)
        choices.append(_candidates(starts, stops, edges, size, profile.bond_length_pt))
    chosen: list[int] = [0] * len(choices)
    # Each arrow in turn takes its best curve given the others, twice around.
    for turn in range(3):
        for index, (_, costs, samples, _) in enumerate(choices):
            others = [
                choices[j][2][chosen[j]]
                for j in range(len(choices))
                if j != index and (turn or j < index)
            ]
            dots = [
                dot
                for j in range(len(choices))
                if j != index and (turn or j < index)
                for dot in choices[j][3][chosen[j]]
            ]
            total = costs.copy()
            if others:
                # Two arrows may meet where a bond forms, so the ends do not count.
                paths = np.concatenate([_as_edges(other) for other in others])
                total += _near(samples[:, 2:-6], paths, 0.28 * size)
            if dots:
                centres = np.array(dots)
                still = np.concatenate([centres, centres + 0.01], axis=1)
                total += _near(samples, still, 0.30 * size)
            chosen[index] = int(np.argmin(total))
    return [
        _Curve(controls[pick], arrow.electrons, marks[pick])
        for arrow, pick, (controls, _, _, marks) in zip(frame.arrows, chosen, choices, strict=True)
    ]


def _centre(frame: _Frame, numbers: list[int]) -> np.ndarray:
    places = []
    for number in numbers:
        species = frame.species[_owner(frame, number)]
        places.append(_place_atom(species, species.maps[number]))
    return np.mean(places, axis=0)


def _ends(
    frame: _Frame,
    numbers: list[int],
    edges: np.ndarray,
    size: float,
    toward: np.ndarray,
    arrow: _Arrow,
    lone_pairs: bool,
    start: bool,
) -> list[_End]:
    centre = _centre(frame, numbers)
    aim = toward / (np.linalg.norm(toward) or 1.0)
    found: list[_End] = []
    if len(numbers) == 2:
        first, second = (_centre(frame, [n]) for n in numbers)
        along = second - first
        along = along / (np.linalg.norm(along) or 1.0)
        normal = np.array([-along[1], along[0]])
        owners = [_owner(frame, n) for n in numbers]
        bonded = owners[0] == owners[1] and _bonded(frame, numbers)
        if not bonded:  # a bond that forms: the arrow points into the empty space
            for angle in _ANGLES:
                out = np.array([math.cos(angle), math.sin(angle)])
                cost = 0.15 * (1.0 - float(out @ aim))
                found.append(_End(centre + 0.10 * size * out, out, cost))
            return found
        for side in (1.0, -1.0):
            for tilt in (-0.6, 0.0, 0.6):
                out = side * (math.cos(tilt) * normal + math.sin(tilt) * along)
                gap = _clear(centre, out, edges, 0.0, 0.14 * size)
                cost = 0.05 * (tilt != 0.0) + 0.04 * gap
                found.append(_End(centre + gap * out, out, cost))
        return found

    species = frame.species[_owner(frame, numbers[0])]
    atom = species.maps[numbers[0]]
    glyphs = _own_glyphs(species, atom)
    show = start and (lone_pairs or arrow.electrons == 1)
    for angle in _ANGLES:
        out = np.array([math.cos(angle), math.sin(angle)])
        leave = _exit(centre, out, glyphs) if glyphs is not None else 0.0
        # Point at the element's letter, not across its hydrogens.
        far = 0.08 * max(0.0, leave - 0.45 * size)
        # The end of a breaking bond can be reached from any free side.
        own = not start and numbers[0] in arrow.source
        cost = far + (0.10 if start else 0.06 if own else 0.20) * (1.0 - float(out @ aim))
        if show:
            middle = _clear(centre, out, edges, leave, (_DOT + 0.09) * size) + 0.02 * size
            across = np.array([-out[1], out[0]]) * _DOT_APART * size
            pair = centre + middle * out
            dots = [tuple(pair + across), tuple(pair - across)] if arrow.electrons == 2 else []
            if arrow.electrons == 1:
                dots = [tuple(pair)]
            spoiled = _distance(np.array(dots), edges).min() < (_DOT + 0.09) * size
            tail = middle + (_DOT + 0.10) * size
            cost += 0.06 * (middle - leave) + 1.5 * spoiled
            found.append(_End(centre + tail * out, out, cost, dots))
        else:
            gap = _clear(centre, out, edges, leave, (0.12 if start else 0.16) * size)
            found.append(_End(centre + gap * out, out, cost + 0.06 * (gap - leave)))
    return found


def _bonded(frame: _Frame, numbers: list[int]) -> bool:
    species = frame.species[_owner(frame, numbers[0])]
    return species.mol.GetBondBetweenAtoms(*(species.maps[n] for n in numbers)) is not None


def _own_glyphs(species: _Species, atom: int) -> np.ndarray | None:
    """Corners of the atom's label, sign included, in the frame."""
    from .engine import UNITS_PER_PT as k
    from .engine import _glyph_edges

    outlines = _glyph_edges(species.result.data).get(atom)
    if outlines is None:
        return None
    return outlines.reshape(-1, 2) / k + (species.dx, species.dy)


def _exit(centre: np.ndarray, out: np.ndarray, glyphs: np.ndarray) -> float:
    """How far along ``out`` the label reaches, close to the ray."""
    relative = glyphs - centre
    along = relative @ out
    aside = np.abs(relative @ np.array([-out[1], out[0]]))
    near = along[(aside < 2.0) & (along > 0)]
    return float(near.max()) if near.size else 0.0


def _clear(
    centre: np.ndarray, out: np.ndarray, edges: np.ndarray, begin: float, gap: float
) -> float:
    """The first distance from ``begin`` on where everything is at least ``gap`` away."""
    distances = begin + np.arange(0.0, 14.0, 0.25)
    room = _distance(centre + distances[:, None] * out, edges)
    free = np.flatnonzero(room >= gap)
    return float(distances[free[0]]) if free.size else float(distances[-1])


def _distance(points: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Distance from each point to the nearest segment, in single precision."""
    x, y = points.astype(np.float32).T[:, :, None]
    x1, y1, x2, y2 = edges.astype(np.float32).T[:, None, :]
    dx, dy = x2 - x1, y2 - y1
    along = ((x - x1) * dx + (y - y1) * dy) / np.maximum(dx * dx + dy * dy, 1e-9)
    np.clip(along, 0.0, 1.0, out=along)
    away_x, away_y = x - x1 - along * dx, y - y1 - along * dy
    return np.sqrt((away_x * away_x + away_y * away_y).min(axis=1))


def _bezier(controls: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Points of cubic curves: (n, 4, 2) controls and (m,) places give (n, m, 2)."""
    u = 1.0 - t
    weights = np.stack([u**3, 3 * u**2 * t, 3 * u * t**2, t**3], axis=1)
    return np.einsum("mk,nkd->nmd", weights, controls)


def _as_edges(points: np.ndarray) -> np.ndarray:
    return np.concatenate([points[:-1], points[1:]], axis=1)


def _near(samples: np.ndarray, edges: np.ndarray, wanted: float) -> np.ndarray:
    """A cost for each curve that comes closer to the edges than ``wanted``."""
    room = _distance(samples.reshape(-1, 2), edges).reshape(samples.shape[:2])
    lacking = np.clip(wanted - room, 0.0, None) / wanted
    return 0.45 * lacking.sum(axis=1) + 1.2 * (room < 0.25 * wanted).any(axis=1)


def _candidates(
    starts: list[_End], stops: list[_End], edges: np.ndarray, size: float, bond: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list]:
    """Curves between all pairs of ends: controls, costs, samples, and their dots."""
    controls, costs, marks = [], [], []
    for start in starts:
        for stop in stops:
            chord = stop.point - start.point
            length = float(np.linalg.norm(chord))
            if length < 0.2 * size:
                continue
            ahead = chord / length
            leave = math.atan2(_cross(ahead, start.out), float(ahead @ start.out))
            arrive = math.atan2(_cross(ahead, -stop.out), float(ahead @ -stop.out))
            # An arc leaves on one side of the chord and comes back to it.
            ideal = 0.80 + 0.70 * max(0.0, 1.0 - length / (1.8 * bond))
            shape = 0.8 * ((abs(leave) - ideal) ** 2 + (abs(arrive) - ideal) ** 2)
            if leave * arrive > 0:
                shape += 2.0 * min(abs(leave), abs(arrive)) + 0.6
            for bend in _BENDS:
                handle = bend * length + 0.18 * size
                controls.append(
                    [
                        start.point,
                        start.point + handle * start.out,
                        stop.point + handle * stop.out,
                        stop.point,
                    ]
                )
                costs.append(
                    start.cost
                    + stop.cost
                    + shape
                    + 0.10 * length / bond
                    + 0.35 * abs(bend - 0.45)
                    + 1.6 * max(0.0, _SHORTEST - length / size)
                )
                marks.append(start.dots)
    order = np.argsort(costs, kind="stable")[:250]
    kept = np.array(controls)[order]
    cost = np.array(costs)[order]
    samples = _bezier(kept, np.linspace(0.0, 1.0, _SAMPLES))
    # The ends are meant to be close to their atom or bond; judge the rest.
    cost += _near(samples[:, 3:-4], edges, 0.24 * size)
    return kept, cost, samples, [marks[i] for i in order]


def _cross(a: np.ndarray, b: np.ndarray) -> float:
    return float(a[0] * b[1] - a[1] * b[0])


def _disc(x: float, y: float, r: float) -> str:
    c = 0.5523 * r
    return (
        f"M {x + r:.3f},{y:.3f} "
        f"C {x + r:.3f},{y + c:.3f} {x + c:.3f},{y + r:.3f} {x:.3f},{y + r:.3f} "
        f"C {x - c:.3f},{y + r:.3f} {x - r:.3f},{y + c:.3f} {x - r:.3f},{y:.3f} "
        f"C {x - r:.3f},{y - c:.3f} {x - c:.3f},{y - r:.3f} {x:.3f},{y - r:.3f} "
        f"C {x + c:.3f},{y - r:.3f} {x + r:.3f},{y - c:.3f} {x + r:.3f},{y:.3f} Z"
    )


def _curve_shapes(curve: _Curve, profile: Profile) -> str:
    """The shaft as a stroked curve and the head as a filled outline."""
    from .engine import UNITS_PER_PT as k

    size = profile.font_size_pt
    tip = curve.points[3]
    # A short arrow gets a smaller head, or there is no curve left to see.
    span = float(np.linalg.norm(tip - curve.points[0])) / size
    scale = min(1.0, max(0.72, 0.55 * span))
    head, half = scale * _HEAD * size, scale * _HEAD_HALF * size
    places = np.linspace(0.0, 1.0, 400)
    path = _bezier(curve.points[None], places)[0]
    away = np.linalg.norm(path - tip, axis=1)

    def at(distance: float) -> int:
        """The last place that is at least ``distance`` from the tip."""
        far = np.flatnonzero(away >= distance)
        return int(far[-1]) if far.size else 0

    back = path[at(head)]
    way = (tip - back) / (np.linalg.norm(tip - back) or 1.0)
    side = np.array([-way[1], way[0]])
    base = tip - head * way
    notch = tip - 0.74 * head * way
    corners = [tip, base + half * side, notch, base - half * side]
    if curve.electrons == 1:  # a fishhook has its barb on the outside of the bend
        chord = curve.points[3] - curve.points[0]
        outside = _cross(chord, path[200] - curve.points[0])
        sign = 1.0 if _cross(chord, side) * outside > 0 else -1.0
        line = 0.5 * profile.line_width_pt
        corners = [
            tip - sign * line * side,
            base + sign * half * side,
            notch - sign * line * side,
        ]
    outline = "M " + " L ".join(f"{x:.3f},{y:.3f}" for x, y in corners) + " Z"
    shaft = _until(curve.points, float(places[at(0.70 * head)])) * k
    (x0, y0), *rest = shaft
    d = f"M {x0:.1f},{y0:.1f} C " + " ".join(f"{x:.1f},{y:.1f}" for x, y in rest)
    return (
        f'<path class="chemglyph-curved" d="{d}" style="fill:none;stroke:#000000;'
        f'stroke-width:{profile.line_width_pt * k:.1f}px"/>'
        + _paths([outline], "chemglyph-curved-head")
    )


def _until(points: np.ndarray, t: float) -> np.ndarray:
    """The part of a cubic curve from its start to ``t`` (de Casteljau)."""
    a, b, c, d = points
    ab, bc, cd = a + t * (b - a), b + t * (c - b), c + t * (d - c)
    abc, bcd = ab + t * (bc - ab), bc + t * (cd - bc)
    return np.array([a, ab, abc, abc + t * (bcd - abc)])


# --- checking the arrows --------------------------------------------------------------


def _check(frame: _Frame, after: _Frame | None) -> dict:
    """Follow the electrons and compare with the next frame.

    ``status`` is ``agrees``, ``differs``, ``impossible`` (the arrows break
    the electron count), ``no arrows``, ``last``, or ``unchecked``.
    """
    if not frame.arrows:
        return {"status": "last" if after is None else "no arrows", "detail": "", "gives": []}
    mol, names, atoms = _joined(frame)
    if not countable(mol):
        detail = "the arrows were not checked: the electron count covers main-group elements only"
        return {"status": "unchecked", "detail": detail, "gives": []}
    arrows = [
        CurvedArrow(
            tuple(atoms[n] for n in arrow.source),
            tuple(atoms[n] for n in arrow.target),
            arrow.electrons,
        )
        for arrow in frame.arrows
    ]
    outcomes = push(mol, arrows, names)
    clean = [outcome for outcome in outcomes if not outcome.problems]
    if not clean:
        problems = "; ".join(outcomes[0].problems)
        return {
            "status": "impossible",
            "detail": f"the curved arrows do not add up: {problems}",
            "gives": [],
        }
    if after is None:
        return {"status": "last", "detail": "", "gives": clean[0].products}
    shown = [plain_smiles(s.mol) for s in after.species if s.mol is not None]
    judged = [(_compare(outcome, shown), outcome) for outcome in clean]
    (missing, unexplained), outcome = min(judged, key=lambda item: sum(map(len, item[0])))
    # Byproducts may be left out and new reagents may come in. It is a
    # disagreement if nothing the arrows made is shown, or if something else
    # with the same atoms is shown in its place.
    none_shown = len(missing) == len(outcome.changed)
    swapped = {_skeleton(s) for s in missing} & {_skeleton(s) for s in unexplained}
    if unexplained and missing and (none_shown or swapped):
        ways = {" + ".join(sorted(o.changed)) for o in clean}
        return {
            "status": "differs",
            "detail": (
                f"the curved arrows give {' or '.join(sorted(ways))}, "
                f"but the next frame shows {' + '.join(unexplained)}"
            ),
            "gives": outcome.products,
        }
    notes = []
    if missing:
        notes.append(f"not shown in the next frame: {', '.join(missing)}")
    if unexplained:
        notes.append(f"new in the next frame: {', '.join(unexplained)}")
    return {"status": "agrees", "detail": "; ".join(notes), "gives": outcome.products}


def _compare(outcome: Outcome, shown: list[str]) -> tuple[list[str], list[str]]:
    """Changed products that are not shown, and shown structures nothing explains."""
    pieces = Counter(piece for smiles in shown for piece in smiles.split("."))
    produced = Counter(outcome.products)
    missing = list((Counter(outcome.changed) - pieces).elements())
    return missing, list((pieces - produced).elements())


def _skeleton(smiles: str) -> tuple:
    """The atoms of a structure other than hydrogen, counted."""
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    return tuple(
        sorted(Counter(a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 1).items())
    )


def _joined(frame: _Frame) -> tuple[Chem.Mol, dict[int, str], dict[int, int]]:
    """All structures of a frame as one molecule, atom names, and map number -> atom."""
    whole = Chem.Mol()
    names: dict[int, str] = {}
    atoms: dict[int, int] = {}
    for species in frame.species:
        if species.mol is None:
            continue
        offset = whole.GetNumAtoms()
        back = {index: number for number, index in species.maps.items()}
        for atom in species.mol.GetAtoms():
            number = back.get(atom.GetIdx())
            names[offset + atom.GetIdx()] = (
                f"{atom.GetSymbol()}:{number}" if number else atom.GetSymbol()
            )
        for number, index in species.maps.items():
            atoms[number] = offset + index
        whole = Chem.CombineMols(whole, species.mol)
    whole = Chem.Mol(whole)
    whole.UpdatePropertyCache(strict=False)
    return whole, names, atoms


def _smiles(frame: _Frame) -> str:
    return ".".join(s.result.canonical_smiles for s in frame.species if s.result is not None)


# --- output ---------------------------------------------------------------------------


def _svg(
    items: list[_Item], frames: list[_Frame], profile: Profile, transparent: bool
) -> tuple[str, float, float]:
    from . import __version__
    from .engine import UNITS_PER_PT as k
    from .metadata import NAMESPACE

    records = {id(frame.item): frame for frame in frames}
    groups = []
    for item in items:
        shapes = _translate(f"<svg>{item.shapes}</svg>", item.x * k, item.y * k)
        record = ""
        frame = records.get(id(item))
        kind = "frame" if frame else item.kind
        for species in frame.species if frame else []:
            if species.result is not None:
                found = re.search(r"<metadata>.*?</metadata>", species.result.data, re.DOTALL)
                record += found.group() if found else ""
        groups.append(f'<g class="chemglyph-{kind}">{record}{shapes}</g>')
    margin = profile.canvas_margin_pt * k
    x = min(item.x for item in items) * k - margin
    y = min(item.y - item.up for item in items) * k - margin
    width = max(item.x + item.width for item in items) * k + margin - x
    height = max(item.y + item.down for item in items) * k + margin - y
    rect = (
        ""
        if transparent
        else f'<rect x="{x:.1f}" y="{y:.1f}" width="{width:.1f}" height="{height:.1f}" '
        'fill="#ffffff"/>'
    )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width / k:.2f}pt" '
        f'height="{height / k:.2f}pt" viewBox="{x:.1f} {y:.1f} {width:.1f} {height:.1f}">'
        f'<metadata><chemglyph:mechanism xmlns:chemglyph="{NAMESPACE}" version="{__version__}" '
        f'profile="{profile.name}"/></metadata>{rect}{"".join(groups)}</svg>'
    )
    return svg, width / k, height / k


def _cdxml(items: list[_Item], frames: list[_Frame], profile: Profile) -> str:
    """The mechanism for ChemDraw: structures, and curved arrows as editable curves."""
    margin = 36.0
    size = profile.font_size_pt
    writer = Writer(profile)
    records = {id(frame.item): frame for frame in frames}
    for item in items:
        x, y = item.x + margin, item.y - items[0].y + items[0].up + margin
        frame = records.get(id(item))
        if frame is None:
            step = frames[item.step].step
            writer.arrow(step.arrow, x, x + item.width, y)
            reach = 0.31 if step.arrow in ("equilibrium", "retro") else 0.20
            for where, lines in zip(("above", "below"), item.lines, strict=True):
                if not lines:
                    continue
                if where == "above":
                    first = y - (reach + _LABEL_GAP) * size - (len(lines) - 1) * _LINE * size
                else:
                    first = y + (reach + _LABEL_GAP + 0.72) * size
                faces = [[(run.text, _face(run)) for run in line] for line in lines]
                writer.caption(x + item.width / 2, first, faces)
            continue
        for plus in frame.pluses:
            writer.caption(x + plus, y + AXIS * size, [[("+", PLAIN)]])
        for species in frame.species:
            if species.result is None:
                runs = [(run.text, _face(run)) for run in text_runs(species.text)]
                width = runs_box(text_runs(species.text), size).width
                writer.caption(x + species.dx + width / 2, y + AXIS * size, [runs])
                continue
            parts = species.result._parts
            ox, oy = parts["drawing"].origin_pt
            structure = cdxml_structure(parts["drawing"], parts["record"], None, species.number)
            writer.structure(structure, x + species.dx + ox, y + species.dy + oy)
        for curve in frame.curves:
            writer.curve(curve.points + (x, y), curve.electrons)
            for dot in curve.dots:
                writer.electron(x + dot[0], y + dot[1])
        left, top, right, bottom = frame.box
        if frame.brackets:
            writer.brackets(x + left, y + top, x + right, y + bottom)
        if frame.label:
            runs = [(run.text, _face(run)) for run in text_runs(frame.label)]
            writer.caption(x + (left + right) / 2, y + bottom + 1.3 * size, [runs])
    return writer.document()
