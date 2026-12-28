"""Rendering of formulas and equations (the public entry points)."""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from html import escape

from .errors import ChemGlyphParseError, ChemGlyphRenderError, ChemGlyphStyleError
from .formula import (
    BalanceReport,
    Equation,
    check_equation,
    parse_equation,
    with_coefficients,
)
from .metadata import NAMESPACE
from .pdf import svg_to_pdf
from .profiles import PROFILES, RENAMED
from .svg_utils import content_viewbox
from .typeset import equation_box

_FORMATS = ("svg", "png", "pdf", "text", "latex")


@dataclass
class EquationResult:
    """A rendered equation and what was checked about it.

    ``text`` is plain Unicode, ``latex`` mhchem's ``\\ce{...}``, and
    ``source`` the equation as it was read, in the input notation.
    """

    data: str | bytes
    fmt: str
    text: str
    latex: str
    source: str
    balance: BalanceReport
    equation: Equation
    width_pt: float
    height_pt: float
    warnings: list[str] = field(default_factory=list)


def render_equation(
    equation: str,
    style: str = "screen",
    fmt: str = "svg",
    *,
    balance: bool = False,
    max_width_pt: float | None = None,
    transparent: bool = True,
    dpi: int = 300,
) -> EquationResult:
    """Typeset a formula or a chemical equation.

    ``"2H2 + O2 -> 2H2O"``, ``"SO4^2- + Ba^2+ -> BaSO4 v"``, and
    ``"N2 + 3 H2 <=>[Fe][450 °C] 2 NH3"`` all work; docs/equations.md has
    the notation. Letters are as large as the atom labels of
    :func:`chemglyph.render_molecule` in the same style.

    Args:
        equation: the formula or equation as text.
        style: ``screen``, ``acs1996``, or ``textbook``.
        fmt: ``svg``, ``png``, ``pdf``, ``text`` (Unicode), or ``latex``
            (mhchem).
        balance: write the suggested coefficients into the equation. By
            default an unbalanced equation is drawn as given, with a warning.
        max_width_pt: break the line before an arrow or plus sign when it is
            wider (240 pt is a journal column).
        transparent: leave out the white background.
        dpi: PNG resolution.

    Raises:
        ChemGlyphParseError: the text is not an equation, or ``balance`` is
            set and atoms and charge do not determine the coefficients.
        ChemGlyphStyleError: unknown ``style``.
        ChemGlyphRenderError: unknown ``fmt``, or a character the bundled
            fonts lack.
    """
    style = RENAMED.get(style, style)
    if style not in PROFILES:
        raise ChemGlyphStyleError(f"Unknown style {style!r}; choose one of: {', '.join(PROFILES)}")
    fmt = fmt.strip().lower()
    if fmt not in _FORMATS:
        raise ChemGlyphRenderError(f"Unknown format {fmt!r}; choose one of: {', '.join(_FORMATS)}")
    if max_width_pt is not None and max_width_pt <= 0:
        raise ChemGlyphRenderError("max_width_pt must be positive")
    parsed = parse_equation(equation)
    report = check_equation(parsed)
    if balance and report.status == "unbalanced":
        if report.coefficients is None:
            raise ChemGlyphParseError(f"Cannot balance {parsed.source}: {report.detail}")
        parsed = with_coefficients(parsed, report.coefficients)
        report = check_equation(parsed)
    warnings = parsed.warnings
    if report.status == "unbalanced":
        hint = f"; balanced: {report.suggestion}" if report.suggestion else ""
        warnings.append(f"the equation does not balance ({report.detail}){hint}")

    profile = PROFILES[style]
    box = equation_box(parsed, profile, max_width_pt)
    svg, width, height = _svg(box.paths, profile.canvas_margin_pt, parsed, transparent)
    data: str | bytes
    if fmt == "text":
        data = parsed.text
    elif fmt == "latex":
        data = parsed.latex
    elif fmt == "svg":
        data = svg
    elif fmt == "png":
        data = _png(svg, dpi)
    else:
        data = svg_to_pdf(svg, {"Title": parsed.text, "ChemGlyphEquation": parsed.source})
    return EquationResult(
        data=data,
        fmt=fmt,
        text=parsed.text,
        latex=parsed.latex,
        source=parsed.source,
        balance=report,
        equation=parsed,
        width_pt=width,
        height_pt=height,
        warnings=warnings,
    )


def _svg(
    paths: list[str], margin: float, equation: Equation, transparent: bool
) -> tuple[str, float, float]:
    from . import __version__
    from .engine import UNITS_PER_PT as k

    def scaled(path: str) -> str:
        return re.sub(r"-?\d+(?:\.\d+)?", lambda m: f"{float(m.group()) * k:.1f}", path)

    shapes = "".join(
        f"<path d='{scaled(path)}' style='fill:#000000;stroke:none'/>" for path in paths
    )
    box = content_viewbox(f"<svg>{shapes}</svg>", margin=margin * k)
    rect = (
        ""
        if transparent
        else f'<rect x="{box.x:.1f}" y="{box.y:.1f}" width="{box.width:.1f}" '
        f'height="{box.height:.1f}" fill="#ffffff"/>'
    )
    record = (
        f'<metadata><chemglyph:equation xmlns:chemglyph="{NAMESPACE}" '
        f'version="{__version__}" source="{escape(equation.source, quote=True)}"/></metadata>'
    )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{box.width / k:.2f}pt" '
        f'height="{box.height / k:.2f}pt" viewBox="{box.x:.1f} {box.y:.1f} '
        f'{box.width:.1f} {box.height:.1f}"><title>{escape(equation.text)}</title>'
        f"{record}{rect}{shapes}</svg>"
    )
    return svg, box.width / k, box.height / k


def _png(svg: str, dpi: int) -> bytes:
    from .molecule import _rasterize_pt_svg

    return _rasterize_pt_svg(svg, dpi)
