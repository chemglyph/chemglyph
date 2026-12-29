"""Fixed-scale structure drawing (docs/SPEC.md, sections 2 and 5).

RDKit lays out and draws the molecule; this module makes the result obey a
:class:`~chemglyph.profiles.Profile` exactly:

1. Scale. RDKit draws on a canvas large enough for its fixed bond length to
   be honored, at ``UNITS_PER_PT`` resolution, with no padding. The output
   is cropped to the drawn content and its size declared in points, so a
   14.4 pt bond is 14.4 pt on paper for every molecule.
2. Label clearance. RDKit clips bonds against each label's bounding box,
   which removes far too much of a bond that leaves a label diagonally (the
   S-O bonds of sulfate kept 1.4 pt of 14.4 pt). Bond ends next to a label
   are recomputed so that they stop ``margin_width_pt`` from the glyph
   outline itself, the way structure editors do it.
3. Hashed wedges. RDKit draws hashes 0.5 pt apart with hairline strokes.
   They are redrawn at the profile's hash spacing and line width.
4. Stroke floor. No stroke is thinner than the profile's line width.

Measurements from step 1 to 3 are returned so callers can verify them.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from importlib import resources

import numpy as np
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

from .profiles import Profile
from .svg_utils import content_viewbox, inner_content, parse_hex_color

OWN_ELECTRONS = "_ownElectrons"  # atoms whose unpaired electron the caller draws
UNITS_PER_PT = 10.0  # internal SVG user units per point
_STEP_PT = 0.02  # resolution of the label-clearance search
_CURVE_SAMPLES = 8

_BACKGROUND_RECT = re.compile(r"<rect\b[^>]*(?:/>|>.*?</rect>)", re.DOTALL)
_BOND_PATH = re.compile(
    r"<path class='bond-(\d+) atom-(\d+) atom-(\d+)' "
    r"d='M ([-\d.]+),([-\d.]+) L ([-\d.]+),([-\d.]+)'([^>]*)/>"
)
_ATOM_PATH = re.compile(r"<path class='atom-(\d+)' d='([^']+)'")
_STROKE_WIDTH = re.compile(r"stroke-width:([\d.]+)px")
_TOKEN = re.compile(r"[MLQCZ]|-?\d*\.?\d+(?:[eE][-+]?\d+)?")


@dataclass
class Drawing:
    """A fixed-scale SVG plus what was measured while making it."""

    svg: str
    width_pt: float
    height_pt: float
    bond_length_pt: tuple[float, float]  # (min, max) over all bonds
    label_clearance_pt: float | None  # smallest gap from a bond end to a glyph
    shortest_labelled_bond_pt: float | None  # shortest visible bond touching a label
    notes: list[str] = field(default_factory=list)
    # Labels drawn over another label or over a bond they do not belong to:
    # {"atom": a, "other_atom": b} or {"atom": a, "bond": (i, j)}.
    label_overlaps: list[dict] = field(default_factory=list)
    # Do the drawn wedges, read on their own, give the input's stereocentres?
    wedges_match_stereo: bool = True
    # What was drawn: kekulized, wedged, added hydrogens in place, in points.
    mol: Chem.Mol | None = None
    points_per_unit: float = 1.0  # points per unit of the input's coordinates
    # Where the coordinates' (0, 0) lies in the SVG, in points.
    origin_pt: tuple[float, float] = (0.0, 0.0)


def font_file(bold: bool = False) -> str:
    """Path to a bundled font (Liberation Sans, SIL OFL 1.1)."""
    name = "LiberationSans-Bold.ttf" if bold else "LiberationSans-Regular.ttf"
    return str(resources.files("chemglyph") / "fonts" / name)


def draw(
    mol: Chem.Mol,
    profile: Profile,
    *,
    highlight_atoms: list[int] | None = None,
    show_atom_indices: bool = False,
    background: str | None = None,
    number: str | None = None,
) -> Drawing:
    """Draw a molecule that already has 2D coordinates at the profile's scale.

    ``number`` is a compound number set in bold below the structure, centred,
    half a bond length under the lowest ink, at the profile's label size.
    """
    prepared = rdMolDraw2D.PrepareMolForDrawing(mol, wedgeBonds=False)
    _place_added_hydrogens(prepared, mol.GetNumAtoms())
    if prepared.GetNumConformers():
        Chem.WedgeMolBonds(prepared, prepared.GetConformer())
    k = UNITS_PER_PT
    mean = rdMolDraw2D.MeanBondLength(prepared)
    if mean <= 0.0:
        mean = 1.0  # no bonds: coordinates are still in bond-length units
    scale = profile.bond_length_pt * k / mean  # user units per coordinate unit

    conformer = prepared.GetConformer()
    xs = [conformer.GetAtomPosition(i).x for i in range(prepared.GetNumAtoms())]
    ys = [conformer.GetAtomPosition(i).y for i in range(prepared.GetNumAtoms())]
    room = 8 * profile.font_size_pt * k  # labels, charges, and H counts fit inside
    width = int((max(xs) - min(xs)) * scale + 2 * room)
    height = int((max(ys) - min(ys)) * scale + 2 * room)

    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    drawer.SetDrawOptions(_options(profile, mean, scale, show_atom_indices))
    charges = {a.GetIdx(): a.GetFormalCharge() for a in prepared.GetAtoms() if a.GetFormalCharge()}
    drawer.DrawMolecule(_without_charges(prepared, charges), highlightAtoms=highlight_atoms or [])
    drawer.FinishDrawing()
    raw = _BACKGROUND_RECT.sub("", drawer.GetDrawingText(), count=1)

    positions = {
        i: (drawer.GetDrawCoords(i).x, drawer.GetDrawCoords(i).y)
        for i in range(prepared.GetNumAtoms())
    }
    raw = _add_charges(raw, prepared, charges, positions, profile)
    bond_lengths = _bond_lengths_pt(prepared, positions)
    glyphs = _glyph_edges(raw)
    hulls = _glyph_hulls(raw)

    hashed = {
        bond.GetIdx() for bond in prepared.GetBonds() if bond.GetBondDir() == Chem.BondDir.BEGINDASH
    }
    clipper = _Clipper(
        positions,
        glyphs,
        profile.margin_width_pt * k,
        0.75 * profile.bond_spacing * profile.bond_length_pt * k,
        hulls,
    )
    wedged = {
        bond.GetIdx()
        for bond in prepared.GetBonds()
        if bond.GetBondDir() == Chem.BondDir.BEGINWEDGE
    }
    body, hash_segments = _clip_bonds(raw, hashed, clipper)
    body = _redraw_hashes(body, prepared, hashed, hash_segments, clipper, profile)
    body = _redraw_wedges(body, prepared, wedged, clipper)
    floor = profile.line_width_pt * k
    body = _STROKE_WIDTH.sub(lambda m: f"stroke-width:{max(float(m.group(1)), floor):.1f}px", body)

    if number:
        body = _add_number(body, number, profile)
    box = content_viewbox(body, margin=profile.canvas_margin_pt * k)
    rect = ""
    if background is not None:
        rect = (
            f'<rect x="{box.x:.1f}" y="{box.y:.1f}" width="{box.width:.1f}" '
            f'height="{box.height:.1f}" fill="{background}"/>'
        )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{box.width / k:.2f}pt" '
        f'height="{box.height / k:.2f}pt" viewBox="{box.x:.1f} {box.y:.1f} '
        f'{box.width:.1f} {box.height:.1f}">{rect}{inner_content(body)}</svg>'
    )
    return Drawing(
        svg=svg,
        width_pt=box.width / k,
        height_pt=box.height / k,
        bond_length_pt=(min(bond_lengths, default=0.0), max(bond_lengths, default=0.0)),
        label_clearance_pt=(
            clipper.min_clearance / k if clipper.min_clearance is not None else None
        ),
        shortest_labelled_bond_pt=(
            clipper.shortest_visible / k if clipper.shortest_visible is not None else None
        ),
        notes=clipper.notes,
        label_overlaps=_label_overlaps(body, glyphs, 0.5 * k, hulls),
        wedges_match_stereo=_wedges_match_stereo(prepared),
        mol=in_points(prepared, profile.bond_length_pt / mean),
        points_per_unit=profile.bond_length_pt / mean,
        origin_pt=(
            positions[0][0] / k - xs[0] * profile.bond_length_pt / mean,
            positions[0][1] / k + ys[0] * profile.bond_length_pt / mean,
        ),
    )


def in_points(mol: Chem.Mol, scale: float) -> Chem.Mol:
    """A copy with its coordinates multiplied by ``scale``."""
    copy = Chem.Mol(mol)
    conformer = copy.GetConformer()
    for index, (x, y, _) in enumerate(conformer.GetPositions()):
        conformer.SetAtomPosition(index, (float(x * scale), float(y * scale), 0.0))
    return copy


def _without_charges(mol: Chem.Mol, charges: dict[int, int]) -> Chem.Mol:
    """The copy RDKit draws: no charge signs, and no radical dots on metals.

    Hydrogen counts are pinned first, so O- stays "O" and NH3+ stays "H3N".
    RDKit's valence model gives a bracketed transition-metal ion an unpaired
    electron ([Cu+2], [Fe+3]); structure drawings never show it, so metals
    lose the dot in the drawing (the molecule itself is unchanged).
    """
    metals = [
        a.GetIdx()
        for a in mol.GetAtoms()
        if a.GetAtomicNum() not in _NOT_METALS or a.HasProp(OWN_ELECTRONS)
    ]
    if not charges and not any(mol.GetAtomWithIdx(i).GetNumRadicalElectrons() for i in metals):
        return mol
    shown = Chem.Mol(mol)
    for index in charges:
        atom = shown.GetAtomWithIdx(index)
        hydrogens = atom.GetTotalNumHs()
        atom.SetFormalCharge(0)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(hydrogens)
    for index in metals:
        shown.GetAtomWithIdx(index).SetNumRadicalElectrons(0)
    return shown


# Nonmetals, noble gases, and metalloids; every other element is a metal.
_NOT_METALS = {0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36}
_NOT_METALS |= {51, 52, 53, 54, 85, 86}


# Places tried for a charge sign, in order of preference: upper right of the
# label is the usual place (as a superscript), then upper left, then the
# lower corners, then above, right, left, and below. The first place whose
# direction from the atom is at least _CHARGE_ROOM degrees from every bond
# is taken.
_CHARGE_DIRECTIONS = (45, 135, -45, -135, 90, 0, 180, -90)
_CHARGE_ROOM = 40.0
_SUPERSCRIPT = 0.67  # sign size relative to the label font, as RDKit sets it


def _add_charges(
    svg: str,
    mol: Chem.Mol,
    charges: dict[int, int],
    positions: dict[int, tuple[float, float]],
    profile: Profile,
) -> str:
    """Draw each charge sign on the side of its atom farthest from any bond.

    RDKit always puts the sign at the upper right of the label, even when a
    bond leaves the atom that way (the O- of a pyridine N-oxide, the N+ of
    a nitro group), where it reads as part of the bond. The sign is drawn
    as part of the atom's label (class atom-N), so bond ends keep the label
    margin from it too. Negative signs are true minus signs: the bar of the
    plus glyph, as wide as the plus, not RDKit's hyphen.
    """
    k = UNITS_PER_PT
    if not charges:
        return svg
    glyphs = _glyph_edges(svg)
    shapes = []
    for index, charge in charges.items():
        here = np.array(positions[index])
        bond_angles = []
        for neighbour in mol.GetAtomWithIdx(index).GetNeighbors():
            dx, dy = np.array(positions[neighbour.GetIdx()]) - here
            bond_angles.append(math.degrees(math.atan2(-dy, dx)))  # SVG y points down
        sign = _charge_glyphs(charge, profile.font_size_pt * k * _SUPERSCRIPT)
        if not sign:
            continue
        points = np.array([pair for d in sign for pair in _PAIR.findall_floats(d)])
        half = (points.max(axis=0) - points.min(axis=0)) / 2
        centre_now = (points.max(axis=0) + points.min(axis=0)) / 2
        if index in glyphs:
            edges = glyphs[index]
            xs = np.concatenate([edges[:, 0], edges[:, 2]])
            ys = np.concatenate([edges[:, 1], edges[:, 3]])
            box = (xs.min(), ys.min(), xs.max(), ys.max())
        else:  # a bare vertex (carbocation, carbanion): a small box around it
            r = 0.12 * profile.bond_length_pt * k
            box = (here[0] - r, here[1] - r, here[0] + r, here[1] + r)
        ordered = sorted(bond_angles)
        gaps = [
            ((a + (b - a) % 360 / 2), (b - a) % 360 or 360)
            for a, b in zip(ordered, ordered[1:] + ordered[:1], strict=True)
        ]
        target = None
        if gaps and index not in glyphs:
            # A bare vertex: in the middle of the widest gap, far enough that
            # the sign shortens none of the bonds.
            middle, gap = max(gaps, key=lambda item: item[1])
            unit = np.array([math.cos(math.radians(middle)), -math.sin(math.radians(middle))])
            reach = profile.margin_width_pt * k + float(np.linalg.norm(half * unit))
            target = here + unit * (reach / math.sin(math.radians(min(gap / 2, 90.0))) + 0.5 * k)
        for direction in _CHARGE_DIRECTIONS if target is None else ():
            centre = _sign_position(box, half, direction, 0.5 * k)
            dx, dy = centre - here
            angle = math.degrees(math.atan2(-dy, dx))
            room = min((abs((angle - b + 180) % 360 - 180) for b in bond_angles), default=180.0)
            if room >= _CHARGE_ROOM:
                target = centre
                break
        if target is None:  # crowded on every side: the middle of the widest gap
            middle = max(gaps, key=lambda gap: gap[1])[0]
            unit = np.array([math.cos(math.radians(middle)), -math.sin(math.radians(middle))])
            reach = _ray_to_box(here, unit, box)
            target = here + unit * (
                reach + 0.5 * k + abs(unit[0]) * half[0] + abs(unit[1]) * half[1]
            )
        dx, dy = target - centre_now
        colour = _label_colour(svg, index)

        def place(match: re.Match[str], dx=dx, dy=dy) -> str:
            return f"{float(match.group(1)) + dx:.1f},{float(match.group(2)) + dy:.1f}"

        shapes.extend(
            f"<path class='atom-{index}' d='{_PAIR.sub(place, d).strip()}' "
            f"style='fill:{colour};fill-rule:evenodd;stroke:none'/>"
            for d in sign
        )
    return svg.replace("</svg>", "".join(shapes) + "</svg>")


def _sign_position(box: tuple[float, ...], half: np.ndarray, direction: int, gap: float):
    """Centre of a charge sign of half-size ``half`` beside a label box.

    Corners sit like super- and subscripts: beside the label, level with its
    upper or lower part. Axis positions are centred on the label's side.
    """
    x0, y0, x1, y1 = box
    height = y1 - y0
    right, left = x1 + gap + half[0], x0 - gap - half[0]
    upper, lower = y0 + 0.2 * height, y1 - 0.2 * height
    middle_x, middle_y = (x0 + x1) / 2, (y0 + y1) / 2
    return np.array(
        {
            45: (right, upper),
            135: (left, upper),
            -45: (right, lower),
            -135: (left, lower),
            90: (middle_x, y0 - gap - half[1]),
            -90: (middle_x, y1 + gap + half[1]),
            0: (right, middle_y),
            180: (left, middle_y),
        }[direction]
    )


def _ray_to_box(origin: np.ndarray, unit: np.ndarray, box: tuple[float, ...]) -> float:
    """Distance from a point inside a box to its edge along a direction."""
    x0, y0, x1, y1 = box
    hits = []
    if unit[0] > 1e-9:
        hits.append((x1 - origin[0]) / unit[0])
    elif unit[0] < -1e-9:
        hits.append((x0 - origin[0]) / unit[0])
    if unit[1] > 1e-9:
        hits.append((y1 - origin[1]) / unit[1])
    elif unit[1] < -1e-9:
        hits.append((y0 - origin[1]) / unit[1])
    return max(0.0, min(hits, default=0.0))


def _label_colour(svg: str, index: int) -> str:
    match = re.search(rf"<path class='atom-{index}' d='[^']*' fill='(#[0-9A-Fa-f]{{6}})'", svg)
    if match is None:
        match = re.search(rf"<path class='atom-{index}'[^>]*fill:(#[0-9A-Fa-f]{{6}})", svg)
    return match.group(1) if match else "#000000"


_CHARGE_CACHE: dict[tuple[int, float], list[str]] = {}


def _charge_glyphs(charge: int, size: float) -> list[str]:
    """Outline paths of a charge sign ("+", "-", "2+", "3-") at the given em size."""
    key = (charge, round(size, 2))
    if key not in _CHARGE_CACHE:
        count = "" if abs(charge) == 1 else str(abs(charge))
        paths = _label_paths(count + "+", size, font_file())
        if charge < 0 and paths:
            # The minus sign of Arial and Liberation Sans is the horizontal
            # bar of the plus: same width, same thickness.
            plus = np.array(_PAIR.findall_floats(paths[-1]))
            xs, ys = np.unique(np.round(plus[:, 0], 1)), np.unique(np.round(plus[:, 1], 1))
            if len(xs) >= 4 and len(ys) >= 4:
                left, right = xs.min(), xs.max()
                top, bottom = ys[1], ys[-2]  # the bar lies between the inner y values
                paths[-1] = (
                    f"M {left:.1f},{top:.1f} L {right:.1f},{top:.1f} "
                    f"L {right:.1f},{bottom:.1f} L {left:.1f},{bottom:.1f} Z"
                )
        _CHARGE_CACHE[key] = paths
    return list(_CHARGE_CACHE[key])


def _label_paths(text: str, size: float, font: str) -> list[str]:
    """Glyph outlines of plain text, drawn by RDKit as a lone atom's label.

    RDKit's DrawString ignores the font file and caps the size at 40 units;
    atom labels honour both.
    """
    holder = Chem.RWMol()
    holder.AddAtom(Chem.Atom(0))
    holder.GetAtomWithIdx(0).SetProp("atomLabel", text)
    holder.AddConformer(Chem.Conformer(1))
    drawer = rdMolDraw2D.MolDraw2DSVG(int(size * (len(text) + 4)), int(size * 4))
    options = rdMolDraw2D.MolDrawOptions()
    options.fontFile = font
    options.fixedFontSize = int(round(size))
    options.padding = 0.0
    options.clearBackground = False
    options.prepareMolsBeforeDrawing = False
    drawer.SetDrawOptions(options)
    drawer.DrawMolecule(holder.GetMol())
    drawer.FinishDrawing()
    return re.findall(r"<path class='atom-0' d='([^']+)'", drawer.GetDrawingText())


def _add_number(body: str, number: str, profile: Profile) -> str:
    """Append a bold compound number centred under the drawing's ink."""
    k = UNITS_PER_PT
    ink = content_viewbox(body, margin=0.0)
    size = profile.font_size_pt * k
    paths = _label_paths(number, size, font_file(bold=True))
    if not paths:
        return body
    points = np.array([(float(x), float(y)) for d in paths for x, y in _PAIR.findall(d)])
    left, top = points.min(axis=0)
    right = points[:, 0].max()
    dx = ink.x + ink.width / 2 - (left + right) / 2
    dy = ink.y + ink.height + 0.5 * profile.bond_length_pt * k - top

    def place(match: re.Match[str]) -> str:
        return f"{float(match.group(1)) + dx:.1f},{float(match.group(2)) + dy:.1f}"

    shapes = "".join(
        f"<path class='compound-number' d='{_PAIR.sub(place, d).strip()}' "
        "style='fill:#000000;fill-rule:evenodd;stroke:none'/>"
        for d in paths
    )
    return body.replace("</svg>", shapes + "</svg>")


# RDKit writes outline points as "x y" after M and L, and "x y, x y" after Q.
_PAIR_RE = re.compile(r"(-?\d+(?:\.\d+)?)[ ,](-?\d+(?:\.\d+)?)")


class _Pairs:
    """The coordinate pairs of an outline path: findall, findall_floats, and sub."""

    findall = staticmethod(_PAIR_RE.findall)
    sub = staticmethod(_PAIR_RE.sub)

    @staticmethod
    def findall_floats(path: str) -> list[tuple[float, float]]:
        return [(float(x), float(y)) for x, y in _PAIR_RE.findall(path)]


_PAIR = _Pairs()


def _wedges_match_stereo(prepared: Chem.Mol) -> bool:
    """Read the configuration of every stereocentre back from the drawn wedges."""
    if prepared.GetNumConformers() == 0:
        return True
    reread = Chem.Mol(prepared)
    for atom in reread.GetAtoms():
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    Chem.AssignChiralTypesFromBondDirs(reread)
    Chem.AssignStereochemistry(reread, force=True, cleanIt=True)

    def centres(mol: Chem.Mol) -> dict[int, str]:
        heavy = Chem.RemoveHs(mol, sanitize=False)
        heavy.UpdatePropertyCache(strict=False)
        Chem.AssignStereochemistry(heavy, force=True, cleanIt=True)
        return dict(Chem.FindMolChiralCenters(heavy, includeUnassigned=True))

    return centres(reread) == centres(prepared)


_ANY_BOND_PATH = re.compile(r"<path class='bond-\d+ atom-(\d+) atom-(\d+)[^']*' d='([^']+)'")
_POINT = re.compile(r"(-?[\d.]+),(-?[\d.]+)")


def _label_overlaps(
    svg: str, glyphs: dict[int, np.ndarray], inset: float, hulls: dict | None = None
) -> list[dict]:
    """Labels that overlap another label, or a bond not attached to their atom.

    A label is taken as the box around its glyphs, shrunk by ``inset`` on
    each side so that glyph side bearings and a bond that only grazes a
    corner do not count. Labels are horizontal text, so the box is close to
    what a reader sees.
    """
    boxes = {}
    for atom, edges in glyphs.items():
        xs = np.concatenate([edges[:, 0], edges[:, 2]])
        ys = np.concatenate([edges[:, 1], edges[:, 3]])
        box = (xs.min() + inset, ys.min() + inset, xs.max() - inset, ys.max() - inset)
        if box[0] < box[2] and box[1] < box[3]:
            boxes[atom] = box
    found: list[dict] = []
    atoms = sorted(boxes)
    for index, first in enumerate(atoms):
        a = boxes[first]
        for second in atoms[index + 1 :]:
            b = boxes[second]
            if a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]:
                found.append({"atom": first, "other_atom": second})
    seen = set()
    for match in _ANY_BOND_PATH.finditer(svg):
        ends = (int(match.group(1)), int(match.group(2)))
        points = np.array([(float(x), float(y)) for x, y in _POINT.findall(match.group(3))])
        if len(points) < 2:
            continue
        pairs = zip(points, points[1:], strict=False)
        samples = np.vstack([np.linspace(p, q, 12) for p, q in pairs])
        for atom in ends:  # a bond end inside its own label, e.g. in the hole of an O
            if (atom, ends) not in seen and any(
                _inside_hull(samples, hull).any() for hull in (hulls or {}).get(atom, [])
            ):
                seen.add((atom, ends))
                found.append({"atom": atom, "bond": ends})
        for atom, (x0, y0, x1, y1) in boxes.items():
            if atom in ends or (atom, ends) in seen:
                continue
            inside = (samples[:, 0] > x0) & (samples[:, 0] < x1)
            inside &= (samples[:, 1] > y0) & (samples[:, 1] < y1)
            if inside.any():
                seen.add((atom, ends))
                found.append({"atom": atom, "bond": ends})
    return found


def _place_added_hydrogens(mol: Chem.Mol, first_added: int) -> None:
    """Move the stereo hydrogens RDKit adds for drawing to where there is room.

    RDKit adds an explicit H to ring-fusion stereocentres (the steroid
    convention) but can put it on top of another atom (progesterone's C9 H
    landed on C10). Each added H is tried along the bisector of every gap
    between its centre's other bonds, at its RDKit length, and kept where it
    is farthest from other atoms without crossing a bond.
    Wedges are assigned afterwards from the final positions.
    """
    if mol.GetNumConformers() == 0 or mol.GetNumAtoms() <= first_added:
        return
    conformer = mol.GetConformer()
    xy = np.array(conformer.GetPositions())[:, :2]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    for h in range(first_added, mol.GetNumAtoms()):
        atom = mol.GetAtomWithIdx(h)
        if atom.GetAtomicNum() != 1 or atom.GetDegree() != 1:
            continue
        centre = atom.GetNeighbors()[0].GetIdx()
        length = float(np.linalg.norm(xy[h] - xy[centre])) or 1.0
        others = [n.GetIdx() for n in mol.GetAtomWithIdx(centre).GetNeighbors() if n.GetIdx() != h]
        angles = sorted(math.atan2(*(xy[o] - xy[centre])[::-1]) for o in others)
        candidates = [xy[h]]
        for index, angle in enumerate(angles):
            following = angles[(index + 1) % len(angles)] + (
                2 * math.pi if index == len(angles) - 1 else 0
            )
            middle = (angle + following) / 2 if len(angles) > 1 else angle + math.pi
            # Full length only: every bond keeps the profile's fixed length.
            candidates.append(xy[centre] + length * np.array([math.cos(middle), math.sin(middle)]))

        scores = [_room(point, xy, bonds, h, centre, length) for point in candidates]
        choice = int(np.argmax(scores))
        if scores[choice] > scores[0] + 1e-6:  # index 0 is where RDKit put it
            x, y = candidates[choice]
            xy[h] = (x, y)
            conformer.SetAtomPosition(h, (float(x), float(y), 0.0))


def _room(point, xy, bonds, h: int, centre: int, length: float) -> float:
    """Distance from a candidate H position to the nearest other atom; crossings lose."""
    rest = [i for i in range(len(xy)) if i not in (h, centre)]
    nearest = min((float(np.linalg.norm(xy[i] - point)) for i in rest), default=length)
    crossing = any(
        h not in bond
        and centre not in bond
        and _segments_cross(xy[centre], point, xy[bond[0]], xy[bond[1]])
        for bond in bonds
    )
    return nearest - (10.0 * length if crossing else 0.0)


def _segments_cross(p1, p2, q1, q2) -> bool:
    def orient(a, b, c) -> float:
        return float((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))

    return (
        orient(q1, q2, p1) * orient(q1, q2, p2) < 0 and orient(p1, p2, q1) * orient(p1, p2, q2) < 0
    )


def _options(
    profile: Profile, mean: float, scale: float, show_atom_indices: bool
) -> rdMolDraw2D.MolDrawOptions:
    k = UNITS_PER_PT
    options = rdMolDraw2D.MolDrawOptions()
    if hasattr(rdMolDraw2D, "SetACS1996Mode"):
        rdMolDraw2D.SetACS1996Mode(options, mean)  # monochrome and label conventions
    options.padding = 0.0
    options.fixedBondLength = scale
    options.fixedFontSize = int(round(profile.font_size_pt * k))
    options.bondLineWidth = profile.line_width_pt * k
    options.scaleBondWidth = False
    options.multipleBondOffset = profile.bond_spacing
    options.fontFile = font_file()
    options.addAtomIndices = show_atom_indices
    options.prepareMolsBeforeDrawing = False
    # ACS1996 mode sets a highlight multiplier of 32, which at our resolution
    # makes a highlighted bond a 19 pt band, wider than the bond is long.
    # Measured: each unit adds about 2 pt of band at a 0.6 pt line, so 2 gives
    # a band of about 4 pt, a quarter of the bond length.
    options.highlightBondWidthMultiplier = 2
    # RDKit marks atoms that nearly touch with a red box. A figure must not
    # carry that; the layout checks report such atoms instead.
    options.flagCloseContactsDist = -1
    if profile.atom_colours:
        palette = {z: parse_hex_color(colour) for z, colour in profile.atom_colours.items()}
        setter = getattr(options, "setAtomPalette", None)
        if setter is not None:
            setter(palette)
    return options


def _bond_lengths_pt(mol: Chem.Mol, positions: dict[int, tuple[float, float]]) -> list[float]:
    conformer = mol.GetConformer()
    mean = rdMolDraw2D.MeanBondLength(mol) or 1.0
    lengths = []
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        coordinate = (conformer.GetAtomPosition(begin) - conformer.GetAtomPosition(end)).Length()
        if coordinate <= 0.0:
            continue
        drawn = math.dist(positions[begin], positions[end])
        # Report the drawn length of a bond of mean length, in points.
        lengths.append(drawn / coordinate * mean / UNITS_PER_PT)
    return lengths


def _glyph_edges(svg: str) -> dict[int, np.ndarray]:
    """Label outlines per atom as an (n, 4) array of segments x1, y1, x2, y2."""
    edges: dict[int, list[tuple[float, float, float, float]]] = {}
    for match in _ATOM_PATH.finditer(svg):
        atom = int(match.group(1))
        edges.setdefault(atom, []).extend(_flatten(match.group(2)))
    return {atom: np.array(items) for atom, items in edges.items() if items}


def _glyph_hulls(svg: str) -> dict[int, list[np.ndarray]]:
    """Convex hull of each glyph of each label, as counter-clockwise polygons."""
    hulls: dict[int, list[np.ndarray]] = {}
    for match in _ATOM_PATH.finditer(svg):
        segments = _flatten(match.group(2))
        if not segments:
            continue
        points = np.array([(x, y) for x1, y1, x2, y2 in segments for x, y in ((x1, y1), (x2, y2))])
        hull = _convex_hull(points)
        if len(hull) >= 3:
            hulls.setdefault(int(match.group(1)), []).append(hull)
    return hulls


def _convex_hull(points: np.ndarray) -> np.ndarray:
    """Andrew's monotone chain; counter-clockwise in a y-up frame."""
    ordered = sorted({(round(float(x), 3), round(float(y), 3)) for x, y in points})
    if len(ordered) < 3:
        return np.array(ordered)

    def cross(o, a, b) -> float:
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower: list[tuple[float, float]] = []
    for point in ordered:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], point) <= 0:
            lower.pop()
        lower.append(point)
    upper: list[tuple[float, float]] = []
    for point in reversed(ordered):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], point) <= 0:
            upper.pop()
        upper.append(point)
    return np.array(lower[:-1] + upper[:-1])


def _inside_hull(points: np.ndarray, hull: np.ndarray) -> np.ndarray:
    """Boolean mask of the points strictly inside a convex hull."""
    inside = np.ones(len(points), dtype=bool)
    for a, b in zip(hull, np.roll(hull, -1, axis=0), strict=True):
        cross = (b[0] - a[0]) * (points[:, 1] - a[1]) - (b[1] - a[1]) * (points[:, 0] - a[0])
        inside &= cross > 0
    return inside


def _flatten(path: str) -> list[tuple[float, float, float, float]]:
    """Polyline segments of an SVG outline made of M, L, Q, C, and Z commands."""
    tokens = _TOKEN.findall(path)
    segments: list[tuple[float, float, float, float]] = []
    command = "M"
    start = current = (0.0, 0.0)
    index = 0

    def take(count: int) -> list[float]:
        nonlocal index
        values = [float(v) for v in tokens[index : index + count]]
        index += count
        return values

    while index < len(tokens):
        token = tokens[index]
        if token in "MLQCZ":
            command = token
            index += 1
            if command == "Z":
                segments.append((*current, *start))
                current = start
            continue
        if command == "M":
            current = start = tuple(take(2))  # type: ignore[assignment]
            command = "L"  # further pairs after M are line-tos
        elif command == "L":
            point = tuple(take(2))
            segments.append((*current, *point))
            current = point  # type: ignore[assignment]
        elif command == "Q":
            cx, cy, x, y = take(4)
            previous = current
            for step in range(1, _CURVE_SAMPLES + 1):
                t = step / _CURVE_SAMPLES
                px = (1 - t) ** 2 * current[0] + 2 * (1 - t) * t * cx + t**2 * x
                py = (1 - t) ** 2 * current[1] + 2 * (1 - t) * t * cy + t**2 * y
                segments.append((*previous, px, py))
                previous = (px, py)
            current = (x, y)
        elif command == "C":
            c1x, c1y, c2x, c2y, x, y = take(6)
            previous = current
            for step in range(1, _CURVE_SAMPLES + 1):
                t = step / _CURVE_SAMPLES
                u = 1 - t
                px = u**3 * current[0] + 3 * u**2 * t * c1x + 3 * u * t**2 * c2x + t**3 * x
                py = u**3 * current[1] + 3 * u**2 * t * c1y + 3 * u * t**2 * c2y + t**3 * y
                segments.append((*previous, px, py))
                previous = (px, py)
            current = (x, y)
        else:  # pragma: no cover - RDKit emits only the commands above
            index += 1
    return segments


def _distance_to_edges(points: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Distance from each point (n, 2) to the nearest segment in edges (m, 4)."""
    a = edges[:, 0:2]
    b = edges[:, 2:4]
    ab = b - a
    length2 = np.maximum((ab**2).sum(axis=1), 1e-12)
    ap = points[:, None, :] - a[None, :, :]
    t = np.clip((ap * ab[None, :, :]).sum(axis=2) / length2[None, :], 0.0, 1.0)
    closest = a[None, :, :] + t[:, :, None] * ab[None, :, :]
    return np.sqrt(((points[:, None, :] - closest) ** 2).sum(axis=2)).min(axis=1)


class _Clipper:
    """Moves bond ends so they stop a fixed gap away from label glyphs."""

    def __init__(
        self,
        positions: dict[int, tuple[float, float]],
        glyphs: dict[int, np.ndarray],
        margin: float,
        offset_threshold: float,
        hulls: dict[int, list[np.ndarray]] | None = None,
    ) -> None:
        self.positions = positions
        self.glyphs = glyphs
        # The ink of a glyph includes its counters: a point in the hole of an
        # O is inside the label even though it is far from every outline edge.
        self.hulls = hulls or {}
        self.margin = margin
        # A centred double bond's lines sit half a spacing off the atom axis;
        # the inner line of an offset double bond sits a full spacing off.
        self.offset_threshold = offset_threshold
        self.min_clearance: float | None = None
        self.shortest_visible: float | None = None
        self.notes: list[str] = []

    def segment(
        self, p1: tuple[float, float], p2: tuple[float, float], atom_a: int, atom_b: int
    ) -> tuple[tuple[float, float], tuple[float, float]]:
        """Recompute the ends of one drawn line of the bond atom_a-atom_b."""
        labelled = [atom for atom in (atom_a, atom_b) if atom in self.glyphs]
        if not labelled:
            return p1, p2
        direction = np.array(p2) - np.array(p1)
        length = float(np.hypot(*direction))
        if length < 1e-9:
            return p1, p2
        unit = direction / length
        origin = np.array(p1)

        def along(point: tuple[float, float]) -> float:
            return float(np.dot(np.array(point) - origin, unit))

        ta, tb = along(self.positions[atom_a]), along(self.positions[atom_b])
        # The inner line of an offset double bond is shortened on purpose;
        # it may be pulled back from a label but never stretched toward it.
        normal = np.array([-unit[1], unit[0]])
        offset_line = all(
            abs(float(np.dot(np.array(self.positions[atom]) - origin, normal)))
            > self.offset_threshold
            for atom in (atom_a, atom_b)
        )
        # Ends are matched to atoms by order along the line, not by distance:
        # RDKit sometimes places a whole line on one atom's side.
        first, second = (atom_a, atom_b) if ta <= tb else (atom_b, atom_a)
        end_atoms = {0.0: first, length: second}
        window = self._clear_window(origin, unit, ta, tb, labelled, (atom_a, atom_b))
        if window is None:
            self.notes.append(
                f"bond {atom_a}-{atom_b}: no clear room between the labels; "
                "drawn as RDKit placed it"
            )
            return p1, p2
        low, high = window
        new_t = {0.0: 0.0, length: length}
        for t_end, atom in end_atoms.items():
            if atom not in self.glyphs:
                continue
            at_start = t_end == 0.0  # the start end pairs with the window's low side
            clipped = low if at_start else high
            if offset_line:
                # Only move toward the middle, never past RDKit's own end.
                clipped = max(clipped, t_end) if at_start else min(clipped, t_end)
            new_t[t_end] = clipped
        start, end = sorted((new_t[0.0], new_t[length]))
        visible = end - start
        if visible <= 0:
            self.notes.append(
                f"bond {atom_a}-{atom_b}: clipping left no line; drawn as RDKit placed it"
            )
            return p1, p2
        if self.shortest_visible is None or visible < self.shortest_visible:
            self.shortest_visible = visible
        for atom in labelled:
            gap = self._gap(origin + unit * start, origin + unit * end, self.glyphs[atom])
            if self.min_clearance is None or gap < self.min_clearance:
                self.min_clearance = gap
        q1 = origin + unit * start
        q2 = origin + unit * end
        return (float(q1[0]), float(q1[1])), (float(q2[0]), float(q2[1]))

    def _clear_window(
        self,
        origin: np.ndarray,
        unit: np.ndarray,
        ta: float,
        tb: float,
        labelled: list[int],
        atoms: tuple[int, int],
    ) -> tuple[float, float] | None:
        """The stretch of the atom-to-atom line that stays clear of every glyph.

        Distances are taken to the glyphs of both bonded atoms, so a charge
        sign of the far atom is avoided too. The longest clear run wins;
        when two labels crowd each other the margin is relaxed in steps and
        the relaxation is reported, rather than letting a bond touch a glyph.
        """
        step = _STEP_PT * UNITS_PER_PT
        lo, hi = min(ta, tb), max(ta, tb)
        count = max(2, int((hi - lo) / step) + 1)
        ts = np.linspace(lo, hi, count)
        points = origin[None, :] + ts[:, None] * unit[None, :]
        edges = np.vstack([self.glyphs[atom] for atom in labelled])
        distances = _distance_to_edges(points, edges)
        for atom in labelled:
            for hull in self.hulls.get(atom, []):
                distances[_inside_hull(points, hull)] = 0.0
        minimum_run = 1.0 * UNITS_PER_PT  # a visible bond shorter than 1 pt reads as a dot
        for factor in (1.0, 0.75, 0.5):
            clear = distances >= self.margin * factor
            best: tuple[float, float] | None = None
            run_start = None
            for index, ok in enumerate([*clear, False]):
                if ok and run_start is None:
                    run_start = index
                elif not ok and run_start is not None:
                    run = (float(ts[run_start]), float(ts[index - 1]))
                    if best is None or run[1] - run[0] > best[1] - best[0]:
                        best = run
                    run_start = None
            if best is not None and best[1] - best[0] >= minimum_run:
                if factor < 1.0:
                    self.notes.append(
                        f"labels crowd bond {atoms[0]}-{atoms[1]}; label margin reduced to "
                        f"{self.margin * factor / UNITS_PER_PT:.1f} pt"
                    )
                return best
        return None

    def _gap(self, q1: np.ndarray, q2: np.ndarray, edges: np.ndarray) -> float:
        points = np.linspace(q1, q2, 50)
        return float(_distance_to_edges(points, edges).min())


def _clip_bonds(
    svg: str, hashed: set[int], clipper: _Clipper
) -> tuple[str, dict[int, list[tuple[float, float, float, float]]]]:
    """Re-clip every straight bond line; pull hashed-wedge lines out for redrawing.

    Coloured styles draw one bond line as two halves, one per atom colour.
    Halves are joined back into one line, clipped as a whole, and split again
    at the new middle, each keeping its colour.
    """
    hash_segments: dict[int, list[tuple[float, float, float, float]]] = {}
    matches = list(_BOND_PATH.finditer(svg))
    by_bond: dict[int, list[re.Match[str]]] = {}
    for match in matches:
        by_bond.setdefault(int(match.group(1)), []).append(match)

    replacement: dict[int, str] = {}
    for bond, pieces in by_bond.items():
        if bond in hashed:
            for match in pieces:
                hash_segments.setdefault(bond, []).append(_coords(match))
                replacement[match.start()] = ""
            continue
        for line in _join_halves(pieces):
            atom_a, atom_b = int(line[0].group(2)), int(line[0].group(3))
            p1 = _coords(line[0])[:2]
            p2 = _coords(line[-1])[2:]
            q1, q2 = clipper.segment(p1, p2, atom_a, atom_b)
            if len(line) == 1:
                replacement[line[0].start()] = _bond_path(line[0], q1, q2)
                continue
            middle = ((q1[0] + q2[0]) / 2, (q1[1] + q2[1]) / 2)
            replacement[line[0].start()] = _bond_path(line[0], q1, middle)
            replacement[line[-1].start()] = _bond_path(line[-1], middle, q2)
            for extra in line[1:-1]:
                replacement[extra.start()] = ""

    out: list[str] = []
    cursor = 0
    for match in matches:
        out.append(svg[cursor : match.start()])
        out.append(replacement.get(match.start(), match.group(0)))
        cursor = match.end()
    out.append(svg[cursor:])
    return "".join(out), hash_segments


def _coords(match: re.Match[str]) -> tuple[float, float, float, float]:
    x1, y1, x2, y2 = (float(v) for v in match.group(4, 5, 6, 7))
    return x1, y1, x2, y2


def _bond_path(match: re.Match[str], start: tuple[float, float], end: tuple[float, float]) -> str:
    bond, atom_a, atom_b = match.group(1, 2, 3)
    return (
        f"<path class='bond-{bond} atom-{atom_a} atom-{atom_b}' "
        f"d='M {start[0]:.1f},{start[1]:.1f} L {end[0]:.1f},{end[1]:.1f}'{match.group(8)}/>"
    )


def _join_halves(pieces: list[re.Match[str]]) -> list[list[re.Match[str]]]:
    """Chain pieces of one bond whose ends meet and that run in one direction."""
    remaining = list(pieces)
    lines: list[list[re.Match[str]]] = []
    while remaining:
        line = [remaining.pop(0)]
        extended = True
        while extended:
            extended = False
            for other in list(remaining):
                head, tail = _coords(line[0]), _coords(line[-1])
                candidate = _coords(other)
                if _meets(tail[2:], candidate[:2]) and _collinear(tail, candidate):
                    line.append(other)
                elif _meets(candidate[2:], head[:2]) and _collinear(candidate, head):
                    line.insert(0, other)
                else:
                    continue
                remaining.remove(other)
                extended = True
        lines.append(line)
    return lines


def _meets(p: tuple[float, ...], q: tuple[float, ...]) -> bool:
    return math.dist(p, q) < 0.5


def _collinear(a: tuple[float, ...], b: tuple[float, ...]) -> bool:
    ax, ay = a[2] - a[0], a[3] - a[1]
    bx, by = b[2] - b[0], b[3] - b[1]
    norm = math.hypot(ax, ay) * math.hypot(bx, by)
    return norm > 0 and abs(ax * by - ay * bx) / norm < 0.05 and ax * bx + ay * by > 0


def _redraw_hashes(
    svg: str,
    mol: Chem.Mol,
    hashed: set[int],
    original: dict[int, list[tuple[float, float, float, float]]],
    clipper: _Clipper,
    profile: Profile,
) -> str:
    """Hashed wedges at the profile's spacing, narrow end at the stereocentre."""
    k = UNITS_PER_PT
    paths = []
    for index in sorted(hashed):
        bond = mol.GetBondWithIdx(index)
        narrow, wide = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        p_narrow = clipper.positions[narrow]
        p_wide = clipper.positions[wide]
        (q1, q2) = clipper.segment(p_narrow, p_wide, narrow, wide)
        length = math.dist(q1, q2)
        if length <= 0:
            continue
        # Keep RDKit's wedge width at the wide end so solid and hashed wedges match.
        widths = [math.dist((x1, y1), (x2, y2)) for x1, y1, x2, y2 in original.get(index, [])]
        wide_width = max(widths, default=profile.bold_width_pt * k * 2)
        full = math.dist(p_narrow, p_wide)
        ux, uy = (q2[0] - q1[0]) / length, (q2[1] - q1[1]) / length
        nx, ny = -uy, ux
        line_half = profile.line_width_pt * k / 2

        geometry = (q1, (ux, uy), (nx, ny), p_narrow, full, wide_width, profile.line_width_pt * k)

        def hash_lines(span: float, geometry=geometry) -> list[tuple[float, float, float, float]]:
            return _hash_lines(span, profile.hash_spacing_pt * k, *geometry)

        # The axis keeps the margin; the flared hash lines must keep it too,
        # so the wide end is pulled back until every line clears the labels.
        span = length
        labelled = [clipper.glyphs[atom] for atom in (narrow, wide) if atom in clipper.glyphs]
        step_back = _STEP_PT * k
        while labelled:
            samples = np.vstack([np.linspace(line[:2], line[2:], 9) for line in hash_lines(span)])
            nearest = min(float(_distance_to_edges(samples, edges).min()) for edges in labelled)
            if nearest - line_half >= clipper.margin - 1e-6:
                break
            if span - step_back < profile.hash_spacing_pt * k:
                clipper.notes.append(
                    f"hashed bond {narrow}-{wide}: too short to keep the label margin"
                )
                break
            span -= step_back
        lines = [f"M {x1:.1f},{y1:.1f} L {x2:.1f},{y2:.1f}" for x1, y1, x2, y2 in hash_lines(span)]
        colour = profile.atom_colours.get(mol.GetAtomWithIdx(narrow).GetAtomicNum(), "#000000")
        paths.append(
            f"<path class='bond-{index} atom-{narrow} atom-{wide} hash' d='{' '.join(lines)}' "
            f"style='fill:none;stroke:{colour};stroke-width:{profile.line_width_pt * k:.1f}px;"
            "stroke-linecap:butt'/>"
        )
    if not paths:
        return svg
    closing = svg.rfind("</svg>")
    return svg[:closing] + "".join(paths) + svg[closing:]


_WEDGE_PATH = re.compile(r"<path class='bond-(\d+) atom-(\d+) atom-(\d+)' d='(M [^']*Z)'([^>]*)/>")


def _redraw_wedges(svg: str, mol: Chem.Mol, wedged: set[int], clipper: _Clipper) -> str:
    """Solid wedges re-clipped like every other bond end next to a label.

    The tip stays at the stereocentre and the wedge keeps RDKit's flare
    (width per unit length); only where it stops changes.
    """
    if not wedged:
        return svg
    pieces: dict[int, list[tuple[list[tuple[float, float]], str]]] = {}
    for found in _WEDGE_PATH.finditer(svg):
        if int(found.group(1)) in wedged:
            shape = [
                (float(x), float(y)) for x, y in re.findall(r"([-\d.]+),([-\d.]+)", found.group(4))
            ]
            pieces.setdefault(int(found.group(1)), []).append((shape, found.group(5)))
    seen: set[int] = set()

    def replace(match: re.Match[str]) -> str:
        index = int(match.group(1))
        if index not in wedged:
            return match.group(0)
        if index in seen:
            return ""  # a wedge split into coloured halves becomes one shape
        seen.add(index)
        bond = mol.GetBondWithIdx(index)
        narrow, wide = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        p_narrow = clipper.positions[narrow]
        p_wide = clipper.positions[wide]
        full = math.dist(p_narrow, p_wide)
        corners = [point for shape, _ in pieces[index] for point in shape]
        # The whole wedge takes the colour of the piece at the stereocentre.
        style = min(
            pieces[index],
            key=lambda piece: min(math.dist(point, p_narrow) for point in piece[0]),
        )[1]
        if full <= 0 or len(corners) < 3:
            return match.group(0)
        ux, uy = (p_wide[0] - p_narrow[0]) / full, (p_wide[1] - p_narrow[1]) / full
        nx, ny = -uy, ux
        # Flare: half-width per unit distance from the tip, from RDKit's own shape.
        # Corners near the tip give a noisy ratio; a wedge RDKit already cut
        # short at a label may have none beyond a fifth of the bond.
        flares = [
            abs((x - p_narrow[0]) * nx + (y - p_narrow[1]) * ny) / along
            for x, y in corners
            if (along := (x - p_narrow[0]) * ux + (y - p_narrow[1]) * uy) > 0.2 * full
        ]
        if not flares:
            return match.group(0)
        flare = max(flares)
        q1, q2 = clipper.segment(p_narrow, p_wide, narrow, wide)
        t1 = (q1[0] - p_narrow[0]) * ux + (q1[1] - p_narrow[1]) * uy
        t2 = (q2[0] - p_narrow[0]) * ux + (q2[1] - p_narrow[1]) * uy

        def outline(a: float, b: float) -> list[tuple[float, float]]:
            ha, hb = flare * a, flare * b
            pa = (p_narrow[0] + ux * a, p_narrow[1] + uy * a)
            pb = (p_narrow[0] + ux * b, p_narrow[1] + uy * b)
            shape = [
                (pa[0] + nx * ha, pa[1] + ny * ha),
                (pb[0] + nx * hb, pb[1] + ny * hb),
                (pb[0] - nx * hb, pb[1] - ny * hb),
                (pa[0] - nx * ha, pa[1] - ny * ha),
            ]
            return [pa, shape[1], shape[2]] if ha < 0.05 else shape

        # The axis keeps the margin; pull the wide end back until the flared
        # corners keep it too.
        step = _STEP_PT * UNITS_PER_PT
        for atom, at_wide in ((wide, True), (narrow, False)):
            edges = clipper.glyphs.get(atom)
            if edges is None:
                continue
            while t2 - t1 > UNITS_PER_PT:
                shape = np.array(outline(t1, t2))
                ring = np.vstack([shape, shape[:1]])
                samples = np.vstack(
                    [np.linspace(ring[i], ring[i + 1], 12) for i in range(len(shape))]
                )
                if _distance_to_edges(samples, edges).min() >= clipper.margin - 1e-6:
                    break
                if at_wide:
                    t2 -= step
                else:
                    t1 += step
        points = outline(t1, t2)
        d = "M " + " L ".join(f"{x:.1f},{y:.1f}" for x, y in points) + " Z"
        return f"<path class='bond-{index} atom-{narrow} atom-{wide} wedge' d='{d}'{style}/>"

    return _WEDGE_PATH.sub(replace, svg)


def _hash_lines(
    span: float,
    hash_spacing: float,
    start: tuple[float, float],
    unit: tuple[float, float],
    normal: tuple[float, float],
    centre: tuple[float, float],
    full: float,
    wide_width: float,
    line_width: float,
) -> list[tuple[float, float, float, float]]:
    """Hash marks along ``start + t * unit`` for t in (0, span], wide end first.

    Each mark is perpendicular to the bond and as wide as the wedge at that
    point: zero at the stereocentre ``centre``, ``wide_width`` at ``full``.
    """
    count = max(3, round(span / hash_spacing))
    spacing = span / count
    lines = []
    for step in range(count):
        t = span - step * spacing  # from the wide end back toward the centre
        cx, cy = start[0] + unit[0] * t, start[1] + unit[1] * t
        from_centre = math.dist(centre, (cx, cy))
        half = max(wide_width * from_centre / full, line_width) / 2
        lines.append(
            (
                cx - normal[0] * half,
                cy - normal[1] * half,
                cx + normal[0] * half,
                cy + normal[1] * half,
            )
        )
    return lines
