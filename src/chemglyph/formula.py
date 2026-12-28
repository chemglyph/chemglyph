"""Chemical formulas and equations written as text: reading, counting, balancing.

The input is a subset of the mhchem notation (``SO4^2-``, ``CuSO4.5H2O``,
``->[heat]``), plus what people type and paste: ``Na+``, ``H₂SO₄``,
``2H2+O2=2H2O``, ``Ca²⁺``. Reading gives the pieces to typeset
(:class:`Run`), the composition, and the charge, so an equation can be checked
before it is drawn. Nothing is corrected silently: a doubtful reading adds a
warning, and :func:`check_equation` suggests coefficients without changing
the equation.
"""

from __future__ import annotations

import math
import re
import unicodedata
from collections.abc import Iterable
from dataclasses import dataclass, field
from fractions import Fraction

from rdkit import Chem

from .errors import ChemGlyphParseError

_TABLE = Chem.GetPeriodicTable()
ELEMENTS = {_TABLE.GetElementSymbol(z) for z in range(1, 119)}
_HYDROGEN_ISOTOPES = {"D": 2.01410178, "T": 3.01604928}
# Groups with a fixed composition. Ac and Ts are also elements (actinium,
# tennessine), which nobody means next to an O or N; reading them adds a note.
GROUPS: dict[str, dict[str, int]] = {
    "Me": {"C": 1, "H": 3},
    "Et": {"C": 2, "H": 5},
    "Bu": {"C": 4, "H": 9},
    "Ph": {"C": 6, "H": 5},
    "Ac": {"C": 2, "H": 3, "O": 1},
    "Bn": {"C": 7, "H": 7},
    "Bz": {"C": 7, "H": 5, "O": 1},
    "Cp": {"C": 5, "H": 5},
    "Ts": {"C": 7, "H": 7, "O": 2, "S": 1},
    "Tf": {"C": 1, "F": 3, "O": 2, "S": 1},
    "Ms": {"C": 1, "H": 3, "O": 2, "S": 1},
    "Boc": {"C": 5, "H": 9, "O": 2},
}
# Ligands and other lowercase names, as in [Co(en)3]^3+ and Pd2(dba)3.
LIGANDS: dict[str, dict[str, int]] = {
    "acac": {"C": 5, "H": 7, "O": 2},
    "bpy": {"C": 10, "H": 8, "N": 2},
    "cod": {"C": 8, "H": 12},
    "dba": {"C": 17, "H": 14, "O": 1},
    "dppe": {"C": 26, "H": 24, "P": 2},
    "dppf": {"C": 34, "H": 28, "Fe": 1, "P": 2},
    "dppp": {"C": 27, "H": 26, "P": 2},
    "edta": {"C": 10, "H": 12, "N": 2, "O": 8},
    "en": {"C": 2, "H": 8, "N": 2},
    "ox": {"C": 2, "O": 4},
    "phen": {"C": 12, "H": 8, "N": 2},
    "pin": {"C": 6, "H": 12, "O": 2},
    "py": {"C": 5, "H": 5, "N": 1},
}
_LIGAND = re.compile("(" + "|".join(sorted(LIGANDS, key=len, reverse=True)) + r")(?![a-z])")
_BRANCHED = re.compile(r"(?:n|i|s|t|sec|tert|iso)-(Pr|Bu)(?![a-z])")
_GENERIC = {"R", "X", "M"}  # any group, halogen, metal; balanced as they stand
_PARTICLES = {"n", "p", "e", "α", "β", "γ"}  # only after mass and charge numbers

_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₙₓₘ", "0123456789+-=()nxm")
_SUPERSCRIPTS = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁽⁾ⁿ", "0123456789+-()n")
_SUB_RUN = re.compile("[₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₙₓₘ]+")
_SUP_RUN = re.compile("[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁽⁾ⁿ]+")
_STATE = re.compile(r"\((aq|s|l|g|cr|am|sln)\)")
_OXIDATION = re.compile(r"\((0|I{1,3}|IV|VI{0,3}|IX)\)(?!\d)")
_OXIDATION_ABOVE = re.compile(r"\^\{(0|I{1,3}|IV|VI{0,3}|IX)\}")
_COEFFICIENT = re.compile(r"(\d+)\s*/\s*(\d+)\s*|(\d+(?:\.\d+)?)\s*|([nmx])(?=\s*[A-Z\[(])\s*")
_CHARGE = re.compile(r"(\d*)([+-])(\d*)")
_ARROW = re.compile(r"<=>|<->|(?<=\s)-->|->|<-|=+")
_ARROW_KINDS = {
    "->": "forward",
    "-->": "forward",
    "<-": "reverse",
    "<=>": "equilibrium",
    "<->": "resonance",
}
ARROW_TEXT = {
    "forward": "->",
    "reverse": "<-",
    "equilibrium": "<=>",
    "resonance": "<->",
    "equals": "=",
}
ARROW_UNICODE = {
    "forward": "→",
    "reverse": "←",
    "equilibrium": "⇌",
    "resonance": "↔",
    "equals": "=",
}


@dataclass(frozen=True)
class Run:
    """A piece of a formula to typeset.

    ``role`` is ``base``, ``sub``, ``sup``, ``nuclide`` (mass number over
    atomic number, ``"14|6"``), ``bond`` (``-``, ``=``, or ``#``), or ``dot``.
    """

    text: str
    role: str = "base"


@dataclass
class Formula:
    """One species: how to write it, what it contains, and its charge.

    ``composition`` is ``None`` when it depends on a variable, as in
    ``C_nH_{2n+2}``. ``coefficient`` is the text before the formula (empty
    for 1) and ``amount`` its value, ``None`` for a variable such as ``n``.
    """

    runs: list[Run] = field(default_factory=list)
    composition: dict[str, Fraction] | None = field(default_factory=dict)
    charge: int = 0
    coefficient: str = ""
    amount: Fraction | None = Fraction(1)
    state: str = ""
    marker: str = ""  # "down" (precipitate) or "up" (gas)
    nuclear: tuple[int, int] | None = None  # mass and charge number of a lone nuclide
    isotopes: list[tuple[int, str, Fraction]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def hill(self) -> str:
        """The molecular formula in the Hill system, without charge."""
        if self.composition is None:
            raise ChemGlyphParseError(f"{self.source} has a variable composition")
        return hill_formula(self.composition)

    @property
    def weight(self) -> float | None:
        """Molar mass in g/mol, or ``None`` for a variable or generic formula."""
        if self.composition is None or _GENERIC & set(self.composition):
            return None
        total = 0.0
        for symbol, count in self.composition.items():
            mass = _HYDROGEN_ISOTOPES.get(symbol) or _TABLE.GetAtomicWeight(symbol)
            total += mass * float(count)
        for mass_number, symbol, count in self.isotopes:
            exact = _TABLE.GetMassForIsotope(symbol, mass_number)
            total += (exact - _TABLE.GetAtomicWeight(symbol)) * float(count)
        return total

    @property
    def source(self) -> str:
        """The formula in mhchem notation, without the coefficient."""
        parts = []
        for index, run in enumerate(self.runs):
            if run.role == "sub":
                plain = run.text.isdigit() and index and self.runs[index - 1].text[-1:] != "'"
                parts.append(run.text if plain else f"_{{{run.text}}}")
            elif run.role == "sup":
                plain = re.fullmatch(r"\d?[+-]", run.text)
                text = run.text.replace("•", ".")
                parts.append(f"^{text}" if plain else f"^{{{text}}}")
            elif run.role == "nuclide":
                mass, number = run.text.split("|")
                parts.append(f"^{{{mass}}}" * bool(mass) + f"_{{{number}}}" * bool(number))
            elif run.role == "dot":
                parts.append("*")
            else:
                parts.append(run.text)
        text = "".join(parts)
        if self.state:
            text += f"({self.state})"
        if self.marker:
            text += " v" if self.marker == "down" else " ^"
        return text

    @property
    def text(self) -> str:
        """The formula in Unicode, for places that take only plain text."""
        parts = [_plain_run(run) for run in self.runs]
        text = "".join(parts) + (f"({self.state})" if self.state else "")
        return text + {"down": "↓", "up": "↑"}.get(self.marker, "")


@dataclass
class Arrow:
    """An arrow or equals sign, with the conditions above and below it."""

    kind: str
    above: str = ""
    below: str = ""


@dataclass
class Equation:
    """Species on two or more sides, joined by arrows; one side for a lone formula."""

    sides: list[list[Formula]]
    arrows: list[Arrow]

    @property
    def species(self) -> list[Formula]:
        return [formula for side in self.sides for formula in side]

    @property
    def warnings(self) -> list[str]:
        return list(dict.fromkeys(w for formula in self.species for w in formula.warnings))

    @property
    def source(self) -> str:
        """The equation in mhchem notation; reading it gives the same equation."""

        def arrow(item: Arrow) -> str:
            below = f"[{item.below}]" if item.below else ""
            above = f"[{item.above}]" if item.above or below else ""
            return f" {ARROW_TEXT[item.kind]}{above}{below} "

        return self._join(lambda f: f"{f.coefficient} {f.source}".strip(), arrow)

    @property
    def latex(self) -> str:
        r"""The equation as ``\ce{...}`` for LaTeX (mhchem), KaTeX, or MathJax."""

        def arrow(item: Arrow) -> str:
            below = f"[{_latex_label(item.below)}]" if item.below else ""
            above = f"[{_latex_label(item.above)}]" if item.above or below else ""
            if item.kind == "equals" and above:
                # mhchem has no labels on "="
                sign = r"=\!=\!="
                if item.below:
                    sign = rf"\underset{{\ce{{{_latex_label(item.below)}}}}}{{{sign}}}"
                if item.above:
                    sign = rf"\overset{{\ce{{{_latex_label(item.above)}}}}}{{{sign}}}"
                return f" ${sign}$ "
            return f" {ARROW_TEXT[item.kind]}{above}{below} "

        body = self._join(lambda f: f"{f.coefficient} {f.source}".strip(), arrow)
        return rf"\ce{{{body.replace('•', _LATEX['•'])}}}"

    @property
    def text(self) -> str:
        """The equation in Unicode."""

        def arrow(item: Arrow) -> str:
            labels = "; ".join(
                "".join(_plain_run(run) for run in text_runs(label))
                for label in (item.above, item.below)
                if label
            )
            return f" {ARROW_UNICODE[item.kind]}{f'[{labels}]' if labels else ''} "

        return self._join(lambda f: f"{f.coefficient} {f.text}".strip(), arrow)

    def _join(self, formula, arrow) -> str:
        sides = [" + ".join(formula(item) for item in side) for side in self.sides]
        text = sides[0]
        for item, side in zip(self.arrows, sides[1:], strict=True):
            text += arrow(item) + side
        return text


@dataclass
class BalanceReport:
    """What :func:`check_equation` found.

    ``status`` is ``balanced``, ``unbalanced``, or ``unchecked`` (variables,
    or no arrow). ``difference`` is left minus right, per element and for
    ``charge``. ``suggestion`` is the equation with the smallest whole-number
    coefficients, given only when atoms and charge determine them.
    """

    status: str
    detail: str
    difference: dict[str, Fraction] = field(default_factory=dict)
    coefficients: list[int] | None = None
    suggestion: str | None = None


def hill_formula(composition: dict[str, Fraction]) -> str:
    """C, then H, then the rest alphabetically; all alphabetical without carbon."""
    order = sorted(composition)
    if "C" in composition:
        first = [s for s in ("C", "H", "D", "T") if s in composition]
        order = first + [symbol for symbol in order if symbol not in first]
    return "".join(
        symbol + (_number(composition[symbol]) if composition[symbol] != 1 else "")
        for symbol in order
    )


def parse_formula(text: str) -> Formula:
    """Read one formula, such as ``"H2SO4"``, ``"SO4^2-"``, or ``"CuSO4.5H2O"``."""
    equation = parse_equation(text)
    if len(equation.sides) != 1 or len(equation.sides[0]) != 1:
        raise ChemGlyphParseError(f"{text!r} is an equation, not one formula")
    return equation.sides[0][0]


def parse_equation(text: str) -> Equation:
    """Read a formula or an equation (mhchem subset, Unicode, or plain typing).

    Raises:
        ChemGlyphParseError: something is not a formula, with its position.
    """
    clean = _normalize(text)
    if not clean:
        raise ChemGlyphParseError("Equation is empty.")
    pieces, arrows = _split_arrows(clean)
    sides = []
    for piece in pieces:
        if not piece.strip():
            raise ChemGlyphParseError(f"Nothing on one side of the arrow in {text!r}")
        sides.append(_Reader(piece).side())
    return Equation(sides, arrows)


def check_equation(equation: str | Equation) -> BalanceReport:
    """Check atoms and charge, and suggest coefficients if they do not balance.

    A suggestion is what conservation allows, not proof that the reaction
    happens. When several independent reactions fit (permanganate with
    hydrogen peroxide), there is none.
    """
    if isinstance(equation, str):
        equation = parse_equation(equation)
    if len(equation.sides) < 2:
        return BalanceReport("unchecked", "a formula, not an equation")
    unknown = [f.source for f in equation.species if f.composition is None or f.amount is None]
    nuclear = all(f.nuclear for f in equation.species)
    if unknown and not nuclear:
        return BalanceReport("unchecked", f"variable amounts in {', '.join(unknown)}")
    contents = [[_content(f, nuclear) for f in side] for side in equation.sides]
    for number, (left, right) in enumerate(zip(contents, contents[1:], strict=False)):
        difference = _difference(
            zip(equation.sides[number], left, strict=True),
            zip(equation.sides[number + 1], right, strict=True),
        )
        if not difference:
            continue
        detail = "left minus right: " + ", ".join(
            f"{key} {'+' if value > 0 else '−'}{_number(abs(value))}"
            for key, value in difference.items()
        )
        if len(equation.sides) > 2:
            return BalanceReport("unbalanced", f"step {number + 1}: {detail}", difference)
        solution, reason = _solve(equation, left, right)
        if solution is None:
            return BalanceReport("unbalanced", f"{detail}; {reason}", difference)
        suggestion = with_coefficients(equation, solution).source
        return BalanceReport("unbalanced", detail, difference, solution, suggestion)
    what = "mass and charge numbers" if nuclear else "atoms and charge"
    return BalanceReport("balanced", f"{what} balance")


def with_coefficients(equation: Equation, coefficients: list[int]) -> Equation:
    """The same equation with other coefficients, in reading order."""
    from dataclasses import replace

    values = iter(coefficients)
    sides = [
        [
            replace(f, coefficient="" if (n := next(values)) == 1 else str(n), amount=Fraction(n))
            for f in side
        ]
        for side in equation.sides
    ]
    return Equation(sides, equation.arrows)


def text_runs(text: str) -> list[Run]:
    """Runs for a line of conditions: formulas in it get their subscripts.

    ``"H2SO4 (cat.), 60 °C"`` gives H₂SO₄ and leaves the rest alone. Only
    words that read completely as a formula with a count or a charge are
    set; a lone element is one only when it exists as such a molecule (O2,
    not C18). Unicode subscripts and ``_{...}``/``^{...}`` always work.
    """
    runs: list[Run] = []
    for word in _words(text):
        found = _word_runs(word)
        if found is None and "·" in word:  # BH3·THF: a formula and a name
            parts = re.split("(·)", word)
            found = [run for part in parts if part for run in _word_runs(part) or [Run(part)]]
        for run in found or [Run(word)]:
            if runs and runs[-1].role == run.role == "base":
                runs[-1] = Run(runs[-1].text + run.text)
            else:
                runs.append(run)
    return runs


def _words(text: str) -> list[str]:
    """Split a line, keeping separators; brackets around a word come off."""
    words = []
    for piece in re.split(r"([\s,;/，；、]+|[\u3000-\u9fff]+)", text):
        lead = trail = ""
        while piece[:1] in ("(", "[") and piece.count(piece[0]) > piece.count(
            ")]"[piece[0] == "["]
        ):
            lead, piece = lead + piece[0], piece[1:]
        while piece[-1:] in (")", "]") and piece.count(piece[-1]) > piece.count(
            "(["[piece[-1] == "]"]
        ):
            trail, piece = piece[-1] + trail, piece[:-1]
        words += [w for w in (lead, piece, trail) if w]
    return words


_MOLECULES = {"H2", "D2", "N2", "O2", "O3", "F2", "Cl2", "Br2", "I2", "P4", "S8", "C60", "C70"}


def _word_runs(word: str) -> list[Run] | None:
    if not re.search(r"[A-Z)\]]", word) or not re.search(r"[\d₀-₉⁺⁻⁰-⁹²³¹+^_-]", word):
        return None
    try:
        side = _Reader(_normalize(word)).side()
    except ChemGlyphParseError:
        return None
    if len(side) != 1 or side[0].coefficient or side[0].composition is None:
        return None
    formula = side[0]
    if not any(run.role in ("sub", "sup", "nuclide") for run in formula.runs):
        return None
    if "T" in formula.composition or any("; write " in w for w in formula.warnings):
        return None  # T3P is a reagent, and Fe3+ is not three iron atoms
    plain = word.isascii() and not re.search(r"[\^_]", word)
    if plain and len(formula.composition) == 1 and not formula.charge and word not in _MOLECULES:
        return None
    runs = [Run("·") if run.role == "dot" else run for run in formula.runs]
    if formula.state:
        runs.append(Run(f"({formula.state})"))
    return runs


_LATEX = {"•": r"$\bullet$", "Δ": r"$\Delta$", "°": r"$^\circ$", "%": r"\%", "−": "-", "·": "*"}


def _latex_label(text: str) -> str:
    """Condition text for mhchem: formulas as they are, other words in braces."""
    parts: list[str] = []
    for word in _words(text):
        special = "".join(_LATEX.get(c, c) for c in word)
        if _word_runs(word):
            parts.append(parse_formula(word).source if word[0].isupper() else special)
        else:
            parts.append(f"{{{special}}}" if "$" not in special else special.replace("%", r"\%"))
    return re.sub(r"\}\{", "", "".join(parts))


def _normalize(text: str) -> str:
    text = _SUB_RUN.sub(lambda m: f"_{{{m.group().translate(_SUBSCRIPTS)}}}", text)
    text = _SUP_RUN.sub(lambda m: f"^{{{m.group().translate(_SUPERSCRIPTS)}}}", text)
    for old, new in (
        ("⇌", "<=>"), ("⇄", "<=>"), ("↔", "<->"), ("→", "->"), ("⟶", "->"), ("←", "<-"),
        ("═", "="), ("−", "-"), ("–", "-"), ("⁄", "/"), ("（", "("), ("）", ")"), ("＋", "+"),
        ("＝", "="), ("［", "["), ("］", "]"), ("【", "["), ("】", "]"), ("↓", " v"),
        ("↑", " ^"), ("≡", "#"),
    ):  # fmt: skip
        text = text.replace(old, new)
    # ½ and the like become 1/2; other compatibility characters stay.
    text = re.sub(
        "[¼-¾⅐-⅞]", lambda m: unicodedata.normalize("NFKC", m.group()).replace("⁄", "/"), text
    )
    return re.sub(r"\s+", " ", text).strip()


def _split_arrows(text: str) -> tuple[list[str], list[Arrow]]:
    """Cut at arrows outside brackets and read their labels."""
    found = []
    depth = 0
    index = 0
    while index < len(text):
        character = text[index]
        if character in "([{":
            depth += 1
        elif character in ")]}":
            depth -= 1
        elif depth == 0 and (match := _ARROW.match(text, index)):
            found.append(match)
            index = match.end()
            continue
        index += 1
    real = [m for m in found if "=" not in m.group().strip("<>") or m.group() == "<=>"]
    equals = [m for m in found if m not in real]
    # "=" is a reaction sign or a double bond. Next to a true arrow, or a
    # spaced "=", an unspaced one is a bond.
    spaced = [m for m in equals if len(m.group()) > 1 or text[m.start() - 1 : m.start()] == " "]
    if real:
        equals = []
    elif spaced:
        equals = spaced
    elif not (len(equals) == 1 and ("+" in text or re.search(r"(^|=)\d", text))):
        equals = [] if not any(text[m.end() : m.end() + 1] == "[" for m in equals) else equals
    pieces, arrows, start = [], [], 0
    for match in sorted(real + equals, key=lambda m: m.start()):
        pieces.append(text[start : match.start()])
        kind = _ARROW_KINDS.get(match.group(), "equals")
        labels, start = _labels(text, match.end())
        arrows.append(Arrow(kind, *labels))
    pieces.append(text[start:])
    return pieces, arrows


def _labels(text: str, index: int) -> tuple[list[str], int]:
    """``[above][below]`` directly after an arrow; ``[Ag(NH3)2]^+`` is a species."""
    labels: list[str] = []
    while len(labels) < 2 and text[index : index + 1] == "[":
        depth, end = 0, index
        for end in range(index, len(text)):
            depth += {"[": 1, "]": -1}.get(text[end], 0)
            if depth == 0:
                break
        if depth:
            raise ChemGlyphParseError(f"Unclosed '[' after the arrow in {text!r}")
        if re.match(r"[\^_\d+-]", text[end + 1 :]) and not labels:
            break
        labels.append(text[index + 1 : end].strip())
        index = end + 1
    return labels + [""] * (2 - len(labels)), index


class _Reader:
    """Reads the species on one side of an equation."""

    def __init__(self, text: str) -> None:
        self.text = text
        self.at = 0

    def side(self) -> list[Formula]:
        species = [self.species()]
        while self.skip():
            if self.text[self.at] != "+":
                self.fail("expected '+' or an arrow")
            self.at += 1
            if not self.skip():
                self.fail("nothing after '+'")
            species.append(self.species())
        return species

    def skip(self) -> bool:
        while self.text[self.at : self.at + 1] == " ":
            self.at += 1
        return self.at < len(self.text)

    def rest(self) -> str:
        return self.text[self.at :]

    def fail(self, reason: str) -> None:
        raise ChemGlyphParseError(
            f"Cannot read {self.text!r} as a formula: {reason} at position {self.at + 1}"
            + (f" ({self.rest()[:12]!r})" if self.rest() else "")
        )

    def match(self, pattern: re.Pattern[str]) -> re.Match[str] | None:
        found = pattern.match(self.text, self.at)
        if found and found.group():
            self.at = found.end()
            return found
        return None

    def number(self) -> tuple[str, Fraction | None]:
        """A coefficient as written and its value; ("", 1) if there is none."""
        found = self.match(_COEFFICIENT)
        if not found:
            return "", Fraction(1)
        top, bottom, plain, variable = found.groups()
        if variable:
            return variable, None
        if top:
            if int(bottom) == 0:
                self.fail("a coefficient over zero")
            return f"{top}/{bottom}", Fraction(int(top), int(bottom))
        if Fraction(plain) == 0:
            self.fail("a coefficient of zero")
        return ("" if plain == "1" else plain), Fraction(plain)

    def species(self) -> Formula:
        formula = Formula()
        self.skip()
        formula.coefficient, formula.amount = self.number()
        begin = self.at
        total: dict[str, Fraction] | None = {}
        factor: Fraction | None = Fraction(1)
        while True:
            part, isotopes, nuclide = self.group(formula, closer="")
            total = _add(total, part, factor)
            if factor is not None:
                formula.isotopes += [(m, s, c * factor) for m, s, c in isotopes]
            dot = re.compile(r" ?[.*·•] ?(?=[\dA-Z(\[]|[nmx][A-Z])")
            if not self.match(dot):
                break
            formula.runs.append(Run(".", "dot"))
            nuclide = None
            written, factor = self.number()
            if written:
                formula.runs.append(Run(written))
        if not formula.runs:
            self.fail("expected a formula")
        formula.composition = total
        formula.nuclear = nuclide
        self.after(formula)
        self.doubt(formula, self.text[begin : self.at])
        return formula

    def after(self, formula: Formula) -> None:
        """State of matter and the precipitate or gas arrow."""
        for _ in range(2):
            held = self.at
            self.skip()
            if not formula.state and (found := self.match(_STATE)):
                formula.state = found.group(1)
            elif not formula.marker and (found := self.match(re.compile(r"[v^](?= |$)"))):
                formula.marker = "down" if found.group() == "v" else "up"
            else:
                self.at = held
                return

    def doubt(self, formula: Formula, written: str) -> None:
        """Warn when plain typing has a second, likelier reading."""
        found = re.match(r"([A-Z][a-z]?)(\d)([+-])$", written)
        if found and found.group(1) in ELEMENTS and written not in ("I3-", "N3-", "H2+", "H3+"):
            symbol, digit, sign = found.groups()
            formula.warnings.append(
                f"{written} is read as {digit} {symbol} atoms with charge 1{sign}; "
                f"write {symbol}^{digit}{sign} for the ion {symbol}{digit}{sign}"
            )
        found = re.search(r"([A-Za-z)\]])(\d)(\d)([+-])$", written)
        if found and found.group(3) not in "01" and "^" not in written:
            head = written[: -len(found.group(3) + found.group(4))]
            formula.warnings.append(
                f"{written} is read with subscript {found.group(2)}{found.group(3)} and charge "
                f"1{found.group(4)}; write {head}^{found.group(3)}{found.group(4)} for "
                f"charge {found.group(3)}{found.group(4)}"
            )

    def group(self, formula: Formula, closer: str):
        """Read up to ``closer``; returns composition, isotopes, lone nuclide."""
        total: dict[str, Fraction] | None = {}
        isotopes: list[tuple[int, str, Fraction]] = []
        nuclide: tuple[int, int] | None = None
        pieces = 0
        while self.at < len(self.text):
            character = self.text[self.at]
            if closer and character == closer:
                return total, isotopes, None
            if character == " ":
                if closer:
                    self.at += 1
                    continue
                break
            if mark := self.nuclide_mark(formula):
                mass, number = mark
                symbol, content = self.symbol(formula, particle=True)
                count, known = self.count(formula)
                pieces += 1
                if number is not None and pieces == 1 and count == 1:
                    nuclide = (mass, number)
                else:
                    nuclide = None
                if symbol in _PARTICLES:
                    if nuclide is None:
                        self.fail(f"particle {symbol!r} needs its mass and charge numbers")
                    content = {}
                elif mass and symbol in ELEMENTS and known:
                    isotopes.append((mass, symbol, count))
                total = _add(total, content, count if known else None)
                continue
            if ligand := self.match(_LIGAND):
                nuclide = None
                pieces += 1
                formula.runs.append(Run(ligand.group(1)))
                count, known = self.count(formula)
                content = {k: Fraction(v) for k, v in LIGANDS[ligand.group(1)].items()}
                total = _add(total, content, count if known else None)
                continue
            if branched := self.match(_BRANCHED):
                nuclide = None
                pieces += 1
                formula.runs.append(Run(branched.group()))
                size = {"Pr": 3, "Bu": 4}[branched.group(1)]
                count, known = self.count(formula)
                content = {"C": Fraction(size), "H": Fraction(2 * size + 1)}
                total = _add(total, content, count if known else None)
                continue
            if character.isalpha() and character.isupper():
                nuclide = None
                pieces += 1
                _, content = self.symbol(formula)
                if found := self.match(_OXIDATION):
                    formula.runs.append(Run(f"({found.group(1)})"))
                elif found := self.match(_OXIDATION_ABOVE):
                    formula.runs.append(Run(found.group(1), "sup"))
                count, known = self.count(formula)
                total = _add(total, content, count if known else None)
                continue
            if character in "([{":
                if not closer and _STATE.match(self.text, self.at):
                    break
                pieces += 1
                nuclide = None
                match = {"(": ")", "[": "]", "{": "}"}[character]
                self.at += 1
                formula.runs.append(Run(character))
                inner, labelled, _ = self.group(formula, match)
                if self.text[self.at : self.at + 1] != match:
                    self.fail(f"missing {match!r}")
                self.at += 1
                formula.runs.append(Run(match))
                count, known = self.count(formula)
                total = _add(total, inner, count if known else None)
                if known:
                    isotopes += [(m, s, c * count) for m, s, c in labelled]
                continue
            if not closer and re.match(r"\^(?= |$)", self.rest()):
                break  # gas
            if self.electron(formula) or self.charge(formula) or self.radical(formula):
                continue
            if character in "-=#" and pieces and re.match(r"[A-Z(\[^_]", self.text[self.at + 1 :]):
                formula.runs.append(Run(character, "bond"))
                self.at += 1
                continue
            if character in "+.*·•" and not closer:
                break
            self.fail("this is not an element, a count, or a charge")
        if closer:
            return total, isotopes, None
        return total, isotopes, nuclide

    def nuclide_mark(self, formula: Formula) -> tuple[int, int | None] | None:
        """``^{14}_{6}`` or ``^14`` before a symbol; also ``_{6}^{14}``."""
        up, down = r"\^(?:\{(\d+)\}|(\d+))", r"_(?:\{(-?\d+)\}|(\d+))"
        for pattern, order in ((f"{up}{down}", 0), (f"{down}{up}", 2), (up, 0)):
            found = re.compile(pattern + r"(?=[A-Zα-ωnpe])").match(self.text, self.at)
            if not found:
                continue
            groups = found.groups() + (None, None)
            first, second = groups[0] or groups[1], groups[2] or groups[3]
            mass, number = (second, first) if order else (first, second)
            if mass is None:
                continue
            self.at = found.end()
            formula.runs.append(Run(f"{mass}|{number or ''}", "nuclide"))
            return int(mass), int(number) if number is not None else None
        return None

    def symbol(self, formula: Formula, particle: bool = False):
        rest = self.rest()
        if particle and rest[:1] in _PARTICLES:
            self.at += 1
            formula.runs.append(Run(rest[0]))
            return rest[0], {}
        for length in (3, 2, 1):
            name = rest[:length]
            if len(name) < length or (length < 3 and name in GROUPS and rest[2:3] == "c"):
                continue
            if name in GROUPS:
                content = {k: Fraction(v) for k, v in GROUPS[name].items()}
                if name in ELEMENTS:
                    full = {"Ac": "acetyl", "Ts": "tosyl"}[name]
                    if not re.search(r"[A-Z]", self.text[: self.at] + rest[2:]):
                        content = {name: Fraction(1)}  # the bare element
                    else:
                        formula.warnings.append(f"{name} is read as {full}, not the element")
            elif name in ELEMENTS or name in _HYDROGEN_ISOTOPES or name in _GENERIC:
                content = {name: Fraction(1)}
            else:
                continue
            self.at += length
            if name == "R":
                while self.text[self.at : self.at + 1] in ("'", "′"):
                    name += "'"
                    self.at += 1
                content = {name: Fraction(1)}
            formula.runs.append(Run(name))
            return name, content
        self.fail(f"{rest[:2].strip()!r} does not start with an element symbol")

    def count(self, formula: Formula) -> tuple[Fraction, bool]:
        """A subscript: its value, and whether it is a number."""
        if found := self.match(re.compile(r"_\{([^{}]*)\}|_([A-Za-z0-9])|(0\.\d+|\d+)")):
            text = next(g for g in found.groups() if g is not None).strip()
            if not text:
                self.fail("empty subscript")
            formula.runs.append(Run(text, "sub"))
            if re.fullmatch(r"\d+(\.\d+)?|\d+/\d+", text):
                value = Fraction(text)
                if value == 0:
                    self.fail("a subscript of zero")
                return value, True
            return Fraction(1), False
        return Fraction(1), True

    def electron(self, formula: Formula) -> bool:
        found = re.compile(r"e(?:\^\{?)?-\}?(?!>)").match(self.text, self.at)
        if not found or formula.runs:
            return False
        self.at = found.end()
        formula.runs += [Run("e"), Run("-", "sup")]
        formula.charge = -1
        return True

    def charge(self, formula: Formula) -> bool:
        rest = self.rest()
        if rest[0] == "^":
            found = re.match(r"\^\{([^{}]*)\}", rest) or re.match(r"\^([.•]?\d*[+-]\d*|[.•])", rest)
            if not found:
                return False
            content = found.group(1).replace(" ", "").replace("•", ".")
            radical = "." in content
            match = _CHARGE.fullmatch(content.replace(".", ""))
            if not match and not (radical and content == "."):
                self.fail(f"{found.group(1)!r} is not a charge (write 2+ or 3-)")
            text = "•" if radical else ""
            if match:
                before, sign, after = match.groups()
                if before and after:
                    self.fail(f"{content!r} is not a charge")
                size = before or after
                formula.charge += (1 if sign == "+" else -1) * int(size or 1)
                text += ("" if size in ("", "1") else size) + sign
            self.at += found.end()
            formula.runs.append(Run(text, "sup"))
            return True
        # a bare sign: a charge when nothing it could join follows
        if rest[0] in "+-" and formula.runs and self.text[self.at - 1] != " ":
            after = rest[1:]
            if rest[0] == "-" and after[:1] == ">":
                return False
            tail = after.lstrip(" ")
            ends = not tail or tail[0] in "+)]}^" or _STATE.match(tail) or tail.startswith("v ")
            if ends or tail == "v":
                formula.runs.append(Run(rest[0], "sup"))
                formula.charge += 1 if rest[0] == "+" else -1
                self.at += 1
                return True
        return False

    def radical(self, formula: Formula) -> bool:
        rest = self.rest()
        lead = not formula.runs and re.match(r"[.·•](?=[A-Z])", rest)
        trail = bool(formula.runs) and re.match(r"•|[.·](?= |$)", rest)
        if not (lead or trail):
            return False
        formula.runs.append(Run("•"))
        self.at += 1
        return True


def _add(total, part, factor):
    """Add ``factor`` times ``part``; ``None`` (unknown) spreads."""
    if total is None or part is None or factor is None:
        return None
    result = dict(total)
    for symbol, count in part.items():
        result[symbol] = result.get(symbol, Fraction(0)) + count * factor
    return result


def _content(formula: Formula, nuclear: bool) -> dict[str, Fraction]:
    if nuclear and formula.nuclear:
        mass, number = formula.nuclear
        return {"mass number": Fraction(mass), "charge number": Fraction(number)}
    content = dict(formula.composition or {})
    if formula.charge:
        content["charge"] = Fraction(formula.charge)
    return content


def _difference(left: Iterable, right: Iterable) -> dict[str, Fraction]:
    total: dict[str, Fraction] = {}
    for sign, side in ((1, left), (-1, right)):
        for formula, content in side:
            for key, count in content.items():
                total[key] = total.get(key, Fraction(0)) + sign * count * formula.amount
    return {key: total[key] for key in sorted(total, key=lambda k: (len(k) > 3, k)) if total[key]}


def _solve(equation: Equation, left: list[dict], right: list[dict]) -> tuple[list[int] | None, str]:
    """Smallest whole coefficients, or why there are none."""
    keys = sorted({key for content in left + right for key in content})
    one_sided = [
        key
        for key in keys
        if key != "charge" and (any(key in c for c in left) != any(key in c for c in right))
    ]
    if one_sided:
        verb = "is" if len(one_sided) == 1 else "are"
        return None, f"{', '.join(one_sided)} {verb} on one side only, so it cannot balance"
    rows = [
        [c.get(key, Fraction(0)) for c in left] + [-c.get(key, Fraction(0)) for c in right]
        for key in keys
    ]
    basis = _null_space(rows, len(left) + len(right))
    if not basis:
        return None, "no coefficients balance it; a substance is missing or wrong"
    if len(basis) > 1:
        return None, "atoms and charge alone do not fix the coefficients"
    vector = basis[0]
    if sum(1 for v in vector if v < 0) > sum(1 for v in vector if v > 0):
        vector = [-v for v in vector]
    names = [f.source for f in equation.species]
    if spare := [name for name, v in zip(names, vector, strict=True) if v == 0]:
        return None, f"it balances only without {', '.join(spare)}"
    if wrong := [name for name, v in zip(names, vector, strict=True) if v < 0]:
        return None, f"it balances only with {', '.join(wrong)} on the other side"
    scale = math.lcm(*(v.denominator for v in vector))
    whole = [int(v * scale) for v in vector]
    shared = math.gcd(*whole)
    return [value // shared for value in whole], ""


def _null_space(rows: list[list[Fraction]], width: int) -> list[list[Fraction]]:
    """Basis of the solutions of ``rows · x = 0``, by exact elimination."""
    rows = [list(row) for row in rows]
    pivots: list[int] = []
    for column in range(width):
        rank = len(pivots)
        pivot = next((r for r in range(rank, len(rows)) if rows[r][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        rows[rank] = [value / rows[rank][column] for value in rows[rank]]
        for r, row in enumerate(rows):
            if r != rank and row[column]:
                rows[r] = [a - row[column] * b for a, b in zip(row, rows[rank], strict=True)]
        pivots.append(column)
    basis = []
    for free in (c for c in range(width) if c not in pivots):
        vector = [Fraction(0)] * width
        vector[free] = Fraction(1)
        for rank, column in enumerate(pivots):
            vector[column] = -rows[rank][free]
        basis.append(vector)
    return basis


def _number(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else f"{float(value):g}"


def _plain_run(run: Run) -> str:
    if run.role == "sub":
        return _to_unicode(run.text, _SUBSCRIPTS, "_")
    if run.role == "sup":
        return _to_unicode(run.text, _SUPERSCRIPTS, "^")
    if run.role == "nuclide":
        mass, number = run.text.split("|")
        return _to_unicode(mass, _SUPERSCRIPTS, "^") + _to_unicode(number, _SUBSCRIPTS, "_")
    if run.role == "dot":
        return "·"
    return "≡" if run.role == "bond" and run.text == "#" else run.text


def _to_unicode(text: str, table: dict[int, int], mark: str) -> str:
    """Sub- or superscript characters, or ``_{...}`` when Unicode lacks one."""
    back = {chr(plain): chr(fancy) for fancy, plain in table.items()}
    if all(c in back or c == "•" for c in text):
        return "".join(back.get(c, c) for c in text)
    return f"{mark}{{{text}}}"
