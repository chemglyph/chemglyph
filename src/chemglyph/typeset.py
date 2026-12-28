"""Typesetting of formulas, equations, and condition lines at a profile's scale.

Text becomes glyph outlines from the bundled fonts, so a figure looks the
same everywhere and shares its sizes with the structures: letters at the
atom-label size, arrows at the bond line width. Lengths are in points and
the baseline is y = 0, with y pointing down.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources

from fontTools.pens.basePen import BasePen
from fontTools.pens.boundsPen import BoundsPen
from fontTools.ttLib import TTFont

from .errors import ChemGlyphRenderError
from .formula import Arrow, Equation, Formula, Run, text_runs
from .profiles import Profile

# Proportions in em (one em is the font size).
SMALL = 0.72  # sub- and superscripts, condition lines
SUB_DROP = 0.17
SUP_RISE = 0.40
SCRIPT_GAP = 0.03
COEFFICIENT_GAP = 0.18
PLUS_GAP = 0.30
ARROW_GAP = 0.36
ARROW_LENGTH = 2.4
ARROW_PAD = 0.45  # arrow beyond its label, on each side
LABEL_GAP = 0.24  # between an arrow and its label
AXIS = 0.335  # height of the arrow above the baseline: the middle of a plus sign
SLANT = 0.21
LINE_GAP = 0.55  # between wrapped lines

_FONTS = ("LiberationSans-Regular.ttf", "ChemGlyphSC-Regular.ttf")


@dataclass
class Box:
    """Typeset material: its advance width, ink extent, and path data."""

    width: float = 0.0
    top: float = 0.0  # highest ink above the baseline (negative)
    bottom: float = 0.0  # lowest ink below it
    paths: list[str] = field(default_factory=list)

    def add(self, other: Box, dx: float = 0.0, dy: float = 0.0) -> None:
        """Place another box with its origin at (dx, dy)."""
        self.paths += [_shift(path, dx, dy) for path in other.paths]
        self.top = min(self.top, other.top + dy)
        self.bottom = max(self.bottom, other.bottom + dy)
        self.width = max(self.width, dx + other.width)


class _Pen(BasePen):
    """Collects an outline as absolute M, L, Q, C, and Z commands."""

    def __init__(self, glyphs, scale: float, dx: float, slant: float) -> None:
        super().__init__(glyphs)
        self.parts: list[str] = []
        self.scale, self.dx, self.slant = scale, dx, slant

    def _write(self, command: str, *points) -> None:
        pairs = (
            f"{self.dx + (x + self.slant * y) * self.scale:.4f},{-y * self.scale:.4f}"
            for x, y in points
        )
        self.parts.append(f"{command} {' '.join(pairs)}")

    def _moveTo(self, pt) -> None:
        self._write("M", pt)

    def _lineTo(self, pt) -> None:
        self._write("L", pt)

    def _curveToOne(self, pt1, pt2, pt3) -> None:
        self._write("C", pt1, pt2, pt3)

    def _qCurveToOne(self, pt1, pt2) -> None:
        self._write("Q", pt1, pt2)

    def _closePath(self) -> None:
        self.parts.append("Z")


def _shift(path: str, dx: float, dy: float) -> str:
    parts = []
    for token in path.split(" "):
        if "," in token:
            x, y = token.split(",")
            token = f"{float(x) + dx:.4f},{float(y) + dy:.4f}"
        parts.append(token)
    return " ".join(parts)


@lru_cache(maxsize=2)
def _font(name: str):
    path = resources.files("chemglyph") / "fonts" / name
    with path.open("rb") as stream:
        font = TTFont(stream, lazy=False)
    return font.getBestCmap(), font.getGlyphSet(), font["head"].unitsPerEm


def text_box(text: str, size: float, italic: bool = False) -> Box:
    """One line of plain text in the bundled fonts.

    Raises:
        ChemGlyphRenderError: neither font has a character.
    """
    box = Box()
    for character in text:
        for name in _FONTS:
            cmap, glyphs, units = _font(name)
            if ord(character) in cmap:
                break
        else:
            raise ChemGlyphRenderError(
                f"The bundled fonts have no {character!r}. They cover Latin, Greek, symbols, and "
                "the Chinese characters common in reaction conditions"
            )
        glyph = glyphs[cmap[ord(character)]]
        scale = size / units
        pen = _Pen(glyphs, scale, box.width, SLANT if italic else 0.0)
        glyph.draw(pen)
        if pen.parts:
            box.paths.append(" ".join(pen.parts))
            bounds = BoundsPen(glyphs)
            glyph.draw(bounds)
            box.top = min(box.top, -bounds.bounds[3] * scale)
            box.bottom = max(box.bottom, -bounds.bounds[1] * scale)
        box.width += glyph.width * scale
    return box


def _script(text: str, size: float) -> Box:
    """A sub- or superscript: true minus signs, variables in italics."""
    box = Box()
    roman = text.strip("+-•").isupper() and text.isalpha()  # oxidation number III
    for character in text.replace("-", "−"):
        italic = character.isalpha() and not roman
        box.add(text_box(character, size, italic=italic), box.width)
    return box


def runs_box(runs: list[Run], size: float) -> Box:
    """Runs of a formula or a condition line on one baseline."""
    box = Box()
    small = SMALL * size
    for index, run in enumerate(runs):
        after_script = index > 0 and runs[index - 1].role in ("sub", "sup")
        gap = SCRIPT_GAP * size
        if run.role in ("sub", "sup"):
            dy = SUB_DROP * size if run.role == "sub" else -SUP_RISE * size
            box.add(_script(run.text, small), box.width + gap, dy)
        elif run.role == "nuclide":
            mass, number = (_script(part, small) for part in run.text.split("|"))
            width = max(mass.width, number.width)
            start = box.width + (gap if index else 0.0)
            box.add(mass, start + width - mass.width, -SUP_RISE * size)
            box.add(number, start + width - number.width, SUB_DROP * size)
            box.width = start + width + gap
        elif run.role == "dot":
            box.add(text_box("·", size), box.width + 0.04 * size)
            box.width += 0.04 * size
        elif run.role == "bond":
            text = {"-": "–", "=": "=", "#": "≡"}[run.text]
            box.add(text_box(text, size), box.width + (gap if after_script else 0.0))
        else:
            # xH2O has an italic x; the neutron after its numbers is upright.
            particle = index > 0 and runs[index - 1].role == "nuclide"
            variable = run.text in ("n", "x", "m") and len(runs) > 1 and not particle
            box.add(
                text_box(run.text, size, italic=variable),
                box.width + (gap if after_script else 0.0),
            )
    return box


def formula_box(formula: Formula, size: float) -> Box:
    """A species with its coefficient, state, and precipitate or gas arrow."""
    box = Box()
    if formula.coefficient:
        if "/" in formula.coefficient:
            _add_fraction(box, formula.coefficient, size)
        else:
            italic = formula.coefficient.isalpha()
            box.add(text_box(formula.coefficient, size, italic=italic))
        box.width += COEFFICIENT_GAP * size
    box.add(runs_box(formula.runs, size), box.width)
    if formula.state:
        box.add(text_box(f"({formula.state})", size), box.width + SCRIPT_GAP * size)
    if formula.marker:
        arrow = text_box({"down": "↓", "up": "↑"}[formula.marker], size)
        box.add(arrow, box.width + 0.02 * size)
    return box


def _add_fraction(box: Box, text: str, size: float) -> None:
    """A built-up fraction on the axis, as mhchem and textbooks set 1/2."""
    top, bottom = (text_box(part, SMALL * size) for part in text.split("/"))
    width = max(top.width, bottom.width) + 0.12 * size
    axis, rule = AXIS * size, 0.05 * size
    box.add(top, (width - top.width) / 2, -axis - 0.12 * size)
    box.add(bottom, (width - bottom.width) / 2, -axis + 0.12 * size - bottom.top)
    box.paths.append(_bar(0.0, width, -axis, rule))
    box.width = max(box.width, width)


def _bar(x1: float, x2: float, y: float, thickness: float) -> str:
    h = thickness / 2
    return f"M {x1},{y - h} L {x2},{y - h} L {x2},{y + h} L {x1},{y + h} Z"


def arrow_paths(kind: str, length: float, line: float, size: float) -> list[str]:
    """Filled outlines of an arrow along y = 0 from x = 0 to ``length``.

    ``forward``, ``reverse``, ``equilibrium`` (two half-headed arrows, as in
    IUPAC's recommendations), ``resonance`` (one line, two heads), ``equals``,
    and ``retro`` (the open double arrow of retrosynthesis).
    """
    head, half = 0.62 * size, 0.20 * size

    def tip(x: float, y: float, way: int, sides: tuple[int, ...] = (-1, 1)) -> str:
        """A barbed head whose point is at x, facing ``way``."""
        back, notch = x - way * head, x - way * 0.74 * head
        if len(sides) == 2:
            return f"M {x},{y} L {back},{y - half} L {notch},{y} L {back},{y + half} Z"
        side = sides[0]
        edge = y - side * line / 2  # flush with the far edge of the shaft
        return f"M {x},{edge} L {back},{y + side * half} L {notch},{edge} Z"

    inset = 0.7 * head  # the shaft ends inside the head, behind its point
    if kind == "forward":
        return [_bar(0.0, length - inset, 0.0, line), tip(length, 0.0, 1)]
    if kind == "reverse":
        return [_bar(inset, length, 0.0, line), tip(0.0, 0.0, -1)]
    if kind == "resonance":
        return [_bar(inset, length - inset, 0.0, line), tip(length, 0.0, 1), tip(0.0, 0.0, -1)]
    if kind == "equilibrium":
        gap = 0.10 * size
        return [
            _bar(0.0, length - inset, -gap, line),
            tip(length, -gap, 1, (-1,)),
            _bar(inset, length, gap, line),
            tip(0.0, gap, -1, (1,)),
        ]
    if kind == "equals":
        gap = 0.115 * size
        return [_bar(0.0, length, -gap, line), _bar(0.0, length, gap, line)]
    if kind == "retro":
        gap, reach = 0.13 * size, 0.30 * size
        end = length - gap - line / 2
        width = line * 0.7071
        paths = [_bar(0.0, end, -gap, line), _bar(0.0, end, gap, line)]
        for side in (-1, 1):
            y1, x1 = side * reach, length - reach
            paths.append(
                f"M {length},0 L {x1},{y1} L {x1 - width},{y1 - side * width} "
                f"L {length - 2 * width},0 Z"
            )
        return paths
    raise ChemGlyphRenderError(f"Unknown arrow {kind!r}")


def arrow_box(arrow: Arrow, size: float, line: float) -> Box:
    """An arrow, long enough for the conditions set above and below it."""
    small = SMALL * size
    above, below = (runs_box(text_runs(text), small) for text in (arrow.above, arrow.below))
    longest = max(above.width, below.width)
    shortest = 1.5 * size if arrow.kind == "equals" else ARROW_LENGTH * size
    if arrow.kind == "equals" and not longest:
        # Without conditions "=" is the ordinary sign, not a long one.
        return text_box("=", size)
    length = max(shortest, longest + 2 * ARROW_PAD * size)
    box = Box(width=length)
    axis = -AXIS * size
    reach = (0.31 if arrow.kind in ("equilibrium", "retro") else 0.20) * size
    drawn = Box(length, -reach, reach, arrow_paths(arrow.kind, length, line, size))
    box.add(drawn, 0.0, axis)
    gap = max(LABEL_GAP * size, reach + 0.08 * size)
    if arrow.above:
        box.add(above, (length - above.width) / 2, axis - gap - above.bottom)
    if arrow.below:
        box.add(below, (length - below.width) / 2, axis + gap - below.top)
    return box


def equation_box(equation: Equation, profile: Profile, max_width: float | None = None) -> Box:
    """A formula or equation, wrapped before an arrow or plus if it is too wide."""
    size, line = profile.font_size_pt, profile.line_width_pt
    # Each item is (box, gap before it, may start a new line)
    items: list[tuple[Box, float, bool]] = []
    for number, side in enumerate(equation.sides):
        if number:
            arrow = arrow_box(equation.arrows[number - 1], size, line)
            items.append((arrow, ARROW_GAP * size, True))
        for index, formula in enumerate(side):
            if index:
                items.append((text_box("+", size), PLUS_GAP * size, True))
            gap = 0.0 if not items else (PLUS_GAP if index else ARROW_GAP) * size
            items.append((formula_box(formula, size), gap, False))
    # An operator stays with what follows it.
    units: list[Box] = []
    gaps: list[float] = []
    for box, gap, breakable in items:
        if breakable or not units:
            units.append(Box())
            units[-1].add(box)
            gaps.append(gap)
        else:
            units[-1].add(box, units[-1].width + gap)
    indent = 1.5 * size if max_width else 0.0
    lines = [Box()]
    for unit, gap in zip(units, gaps, strict=True):
        current = lines[-1]
        if max_width and current.paths and current.width + gap + unit.width > max_width:
            lines.append(Box(width=indent))
            current, gap = lines[-1], 0.0
        current.add(unit, current.width + gap)
    page = lines[0]
    for extra in lines[1:]:
        page.add(extra, 0.0, page.bottom + LINE_GAP * size - extra.top)
    return page
