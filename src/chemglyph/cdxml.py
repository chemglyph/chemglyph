"""CDXML output: a drawing that ChemDraw opens as an editable structure.

Written from the published CDXML format description. Atoms, bonds, wedges,
charges, abbreviations (as expandable nicknames), and the compound number are
objects, not pictures, and the document settings are the profile's, so new
bonds drawn in the editor match.
"""

from __future__ import annotations

from xml.sax.saxutils import escape, quoteattr

from rdkit import Chem

from .profiles import Profile

_ORDERS = {
    Chem.BondType.SINGLE: "1",
    Chem.BondType.DOUBLE: "2",
    Chem.BondType.TRIPLE: "3",
    Chem.BondType.QUADRUPLE: "4",
    Chem.BondType.DATIVE: "dative",
}
_DISPLAY = {
    Chem.BondDir.BEGINWEDGE: "WedgeBegin",
    Chem.BondDir.BEGINDASH: "WedgedHashBegin",
    Chem.BondDir.UNKNOWN: "Wavy",
}
_RADICALS = {1: "Doublet", 2: "Triplet"}
_FONT = 3
_FORMULA = 96  # text face: digits become subscripts, charges superscripts
_BOLD = 1
_MARGIN = 36.0  # half an inch from the corner of the page


class _Writer:
    """Collects objects and hands out their ids."""

    def __init__(self, profile: Profile) -> None:
        self.profile = profile
        self.lines: list[str] = []
        self.next_id = 1
        self.colours = {z: index for index, z in enumerate(sorted(profile.atom_colours), start=4)}

    def new_id(self) -> int:
        self.next_id += 1
        return self.next_id

    def tag(self, name: str, close: bool = False, **attributes: object) -> None:
        body = "".join(
            f" {key}={quoteattr(str(value))}" for key, value in attributes.items() if value != ""
        )
        self.lines.append(f"<{name}{body}{'/' if close else ''}>")

    def label(self, text: str, x: float, y: float, west: bool, colour: int | None) -> None:
        """An atom label whose first (or, facing west, last) letter sits on the atom."""
        size = self.profile.font_size_pt
        side = "Right" if west else "Left"
        half = 0.39 * size  # half the width of an O or N
        self.tag(
            "t",
            p=f"{x + (half if west else -half):.2f} {y + 0.36 * size:.2f}",
            LabelJustification=side,
            LabelAlignment=side,
        )
        self.text(text, _FORMULA, colour)
        self.lines.append("</t>")

    def text(self, text: str, face: int, colour: int | None = None) -> None:
        shade = f' color="{colour}"' if colour is not None else ""
        self.lines.append(
            f'<s font="{_FONT}" size="{self.profile.font_size_pt:g}" face="{face}"{shade}>'
            f"{escape(text)}</s>"
        )


def to_cdxml(
    drawn: Chem.Mol,
    full: Chem.Mol,
    groups: list[dict],
    profile: Profile,
    number: str | None = None,
) -> str:
    """A CDXML document for one structure.

    Args:
        drawn: the molecule as drawn, kekulized, wedged, with coordinates in
            points (y up); abbreviated groups are one atom each.
        full: the molecule with every atom, in the same coordinates.
        groups: abbreviations, with ``drawn_atom``, ``atoms`` (in ``full``),
            and the label texts ``east`` and ``west``.
        profile: sizes and colours.
        number: compound number, set in bold below.
    """
    from . import __version__

    writer = _Writer(profile)
    points = [tuple(p) for p in drawn.GetConformer().GetPositions()]
    left = min(p[0] for p in points)
    top = max(p[1] for p in points)

    def place(position) -> tuple[float, float]:
        return position[0] - left + _MARGIN, top - position[1] + _MARGIN

    writer.tag("fragment", id=writer.new_id())
    nicknames = {group["drawn_atom"]: group for group in groups}
    ids = {}
    for atom in drawn.GetAtoms():
        index = atom.GetIdx()
        ids[index] = writer.new_id()
        x, y = place(points[index])
        west = _faces_west(atom, points)
        if index in nicknames:
            _write_nickname(writer, ids[index], nicknames[index], full, x, y, west, place)
        else:
            _write_atom(writer, ids[index], atom, x, y, west)
    _write_bonds(writer, drawn, ids)
    writer.lines.append("</fragment>")
    if number:
        across = (max(p[0] for p in points) - left) / 2 + _MARGIN
        lowest = top - min(p[1] for p in points) + _MARGIN
        writer.tag(
            "t",
            id=writer.new_id(),
            p=f"{across:.2f} {lowest + profile.bond_length_pt + profile.font_size_pt:.2f}",
            CaptionJustification="Center",
            Justification="Center",
        )
        writer.text(number, _BOLD)
        writer.lines.append("</t>")
    return _document(writer, profile, __version__)


def _document(writer: _Writer, profile: Profile, version: str) -> str:
    colours = ['<color r="1" g="1" b="1"/>', '<color r="0" g="0" b="0"/>']
    for z in sorted(profile.atom_colours):
        value = profile.atom_colours[z].lstrip("#")
        r, g, b = (int(value[i : i + 2], 16) / 255 for i in (0, 2, 4))
        colours.append(f'<color r="{r:.4g}" g="{g:.4g}" b="{b:.4g}"/>')
    settings = (
        f'CreationProgram="ChemGlyph {version}" BondLength="{profile.bond_length_pt:g}" '
        f'LineWidth="{profile.line_width_pt:g}" BoldWidth="{profile.bold_width_pt:g}" '
        f'HashSpacing="{profile.hash_spacing_pt:g}" MarginWidth="{profile.margin_width_pt:g}" '
        f'BondSpacing="{100 * profile.bond_spacing:g}" ChainAngle="120" LabelFont="{_FONT}" '
        f'LabelSize="{profile.font_size_pt:g}" LabelFace="{_FORMULA}" CaptionFont="{_FONT}" '
        f'CaptionSize="{profile.font_size_pt:g}" color="0" bgcolor="1"'
    )
    return "\n".join(
        [
            '<?xml version="1.0" encoding="UTF-8" ?>',
            '<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd" >',
            f"<CDXML {settings}>",
            f"<colortable>{''.join(colours)}</colortable>",
            f'<fonttable><font id="{_FONT}" charset="utf-8" name="Arial"/></fonttable>',
            '<page id="1">',
            *writer.lines,
            "</page>",
            "</CDXML>",
            "",
        ]
    )


def _faces_west(atom: Chem.Atom, points: list) -> bool:
    """Whether hydrogens go to the left, because the bonds come from the right."""
    x = points[atom.GetIdx()][0]
    pull = sum(points[n.GetIdx()][0] - x for n in atom.GetNeighbors())
    return pull > 0.1


def _write_atom(
    writer: _Writer, node: int, atom: Chem.Atom, x: float, y: float, west: bool
) -> None:
    number, charge = atom.GetAtomicNum(), atom.GetFormalCharge()
    hydrogens = atom.GetTotalNumHs()
    radicals = atom.GetNumRadicalElectrons()
    attributes: dict[str, object] = {"id": node, "p": f"{x:.2f} {y:.2f}"}
    if number == 0:
        text = atom.GetProp("dummyLabel") if atom.HasProp("dummyLabel") else "R"
        text = "R" if text == "*" else text
        writer.tag("n", **attributes, NodeType="GenericNickname", GenericNickname=text)
        writer.label(text, x, y, west, None)
        writer.lines.append("</n>")
        return
    labelled = number != 6 or charge or radicals or atom.GetIsotope() or atom.GetDegree() == 0
    if labelled:
        attributes["Element"] = number
        attributes["NumHydrogens"] = hydrogens
    if charge:
        attributes["Charge"] = charge
    if atom.GetIsotope():
        attributes["Isotope"] = atom.GetIsotope()
    if radicals:
        attributes["Radical"] = _RADICALS.get(radicals, "Doublet")
    if not labelled:
        writer.tag("n", close=True, **attributes)
        return
    writer.tag("n", **attributes)
    symbol = f"{atom.GetIsotope() or ''}{atom.GetSymbol()}"
    hs = "" if not hydrogens else "H" if hydrogens == 1 else f"H{hydrogens}"
    size = "" if abs(charge) == 1 else str(abs(charge))
    sign = f"{size}{'+' if charge > 0 else '-'}" if charge else ""
    text = f"{hs}{symbol}{sign}" if west else f"{symbol}{hs}{sign}"
    writer.label(text, x, y, west, writer.colours.get(number))
    writer.lines.append("</n>")


def _write_nickname(
    writer: _Writer,
    node: int,
    group: dict,
    full: Chem.Mol,
    x: float,
    y: float,
    west: bool,
    place,
) -> None:
    """An abbreviation that holds its atoms, so the editor can expand it."""
    writer.tag("n", id=node, p=f"{x:.2f} {y:.2f}", NodeType="Fragment")
    writer.tag("fragment", id=writer.new_id())
    inside = set(group["atoms"])
    positions = full.GetConformer().GetPositions()
    points = [tuple(p) for p in positions]
    ids = {}
    for index in group["atoms"]:
        ids[index] = writer.new_id()
        ax, ay = place(points[index])
        atom = full.GetAtomWithIdx(index)
        _write_atom(writer, ids[index], atom, ax, ay, _faces_west(atom, points))
    for bond in full.GetBonds():
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (begin in inside) == (end in inside):
            continue
        inner, outer = (begin, end) if begin in inside else (end, begin)
        joint = writer.new_id()
        ox, oy = place(points[outer])
        writer.tag(
            "n", close=True, id=joint, p=f"{ox:.2f} {oy:.2f}", NodeType="ExternalConnectionPoint"
        )
        writer.tag("b", close=True, id=writer.new_id(), B=ids[inner], E=joint)
    _write_bonds(writer, full, ids)
    writer.lines.append("</fragment>")
    writer.label(group["west"] if west else group["east"], x, y, west, None)
    writer.lines.append("</n>")


def _write_bonds(writer: _Writer, mol: Chem.Mol, ids: dict[int, int]) -> None:
    wavy = _wavy_neighbours(mol)
    for bond in mol.GetBonds():
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if begin not in ids or end not in ids:
            continue
        order = _ORDERS.get(bond.GetBondType(), "1")
        display = _DISPLAY.get(bond.GetBondDir(), "")
        if bond.GetIdx() in wavy and not display:
            display = "Wavy"
        writer.tag(
            "b",
            close=True,
            id=writer.new_id(),
            B=ids[begin],
            E=ids[end],
            Order="" if order == "1" else order,
            Display=display,
        )


def _wavy_neighbours(mol: Chem.Mol) -> set[int]:
    """One single bond next to each double bond of unknown geometry.

    CDXML has no crossed double bond; a wavy bond beside it says the same.
    """
    wavy: set[int] = set()
    for info in Chem.FindPotentialStereo(mol):
        if (
            info.type != Chem.StereoType.Bond_Double
            or info.specified == Chem.StereoSpecified.Specified
        ):
            continue
        double = mol.GetBondWithIdx(info.centeredOn)
        if double.IsInRing():
            continue  # a porphyrin does not get wavy bonds; the ring shows the geometry
        beside = [
            bond
            for atom in (double.GetBeginAtom(), double.GetEndAtom())
            for bond in atom.GetBonds()
            if bond.GetBondType() == Chem.BondType.SINGLE and bond.GetBondDir() == Chem.BondDir.NONE
        ]
        if beside and not any(bond.GetIdx() in wavy for bond in beside):
            wavy.add(min(beside, key=lambda bond: (bond.IsInRing(), bond.GetIdx())).GetIdx())
    return wavy
