"""MCP server exposing ChemGlyph tools over stdio (see §9 of the specification).

Run with the ``chemglyph-mcp`` console script (or ``python -m
chemglyph.mcp_server``) and register it in an MCP client such as Claude
Desktop. The server speaks the official MCP protocol through the ``mcp`` SDK.

Images are returned as PNG whenever possible. Chat clients such as LM Studio
and Claude Desktop display PNG tool results inline but silently drop SVG
``image`` content, so SVG is only used as a fallback or returned as text when
explicitly requested.
"""

from __future__ import annotations

import base64
import os
from dataclasses import asdict
from datetime import datetime
from pathlib import Path
from typing import Any

from mcp.server.mcpserver import MCPServer
from mcp.types import ImageContent, TextContent, ToolAnnotations

from . import (
    __version__,
    render_equation,
    render_molecule,
    render_scheme,
    resolve_name,
    validate_structure,
)
from .errors import ChemGlyphError

server = MCPServer(
    name="chemglyph",
    title="ChemGlyph",
    description="Publication-quality chemical structure & reaction rendering for AI agents",
    version=__version__,
)

# The render tools save each figure as a new file and never replace one.
_WRITES = ToolAnnotations(read_only_hint=False, destructive_hint=False)
_READS = ToolAnnotations(read_only_hint=True, destructive_hint=False)


@server.tool(
    name="render_molecule",
    title="Draw a molecule",
    annotations=_WRITES,
    description=(
        "Draw a single chemical structure as PNG and return it as an image the "
        "chat client can display, plus canonical SMILES, formula, molecular "
        "weight, and warnings. Use this when the user asks to render a molecule "
        "from SMILES, InChI, or a molblock. Example: "
        '{"structure": "CC(=O)Oc1ccccc1C(=O)O", "name": "aspirin"}. '
        "Set fmt to 'svg' to also receive the SVG source as text for saving to "
        "a file, or to 'cdxml' to also save a file that ChemDraw opens as an "
        "editable structure; the PNG preview is always included. The PNG is also written "
        "to the user's Downloads/chemglyph folder and the file path is "
        "returned, because some chat clients do not render tool images. "
        "Set save to false to skip the file. "
        "Styles: 'screen' (default, coloured heteroatoms), 'acs1996' (journal "
        "figures at the ACS Document 1996 sizes, black), 'textbook' (heavier "
        "lines, larger labels); every style draws at a fixed scale. Pass the "
        "compound's name in 'name' when you know it: the structure is checked "
        "against it and a mismatch is reported, which catches a wrong "
        "SMILES before the user sees the figure. Set abbreviate to true to draw "
        "protecting groups as labels (Boc, Ts, TBS, OAc), or to a list such as "
        '["Ph", "t-Bu", "CO2Me"]; the embedded structure keeps every atom. '
        "Set number (e.g. '12a') to put a bold compound number under the structure."
    ),
    structured_output=False,
)
def render_molecule_tool(
    structure: str,
    style: str = "screen",
    fmt: str = "png",
    transparent: bool = True,
    show_atom_indices: bool = False,
    highlight_atoms: list[int] | None = None,
    save: bool = True,
    name: str | None = None,
    abbreviate: bool | list[str] = False,
    number: str | None = None,
) -> list[ImageContent | TextContent]:
    """MCP wrapper for :func:`chemglyph.render_molecule`."""
    try:
        png = render_molecule(
            structure,
            style=style,
            fmt="png",
            transparent=transparent,
            show_atom_indices=show_atom_indices,
            highlight_atoms=highlight_atoms,
            name=name,
            abbreviate=abbreviate,
            number=number,
        )
    except ChemGlyphError as exc:
        return [_error(str(exc))]
    parts: list[ImageContent | TextContent] = [
        ImageContent(
            type="image",
            data=base64.b64encode(png.data).decode("ascii"),
            mime_type="image/png",
        ),
        _metadata(png),
    ]
    if fmt.strip().lower() == "svg":
        try:
            svg = render_molecule(
                structure,
                style=style,
                fmt="svg",
                transparent=transparent,
                show_atom_indices=show_atom_indices,
                highlight_atoms=highlight_atoms,
                abbreviate=abbreviate,
                number=number,
            )
            parts.append(TextContent(type="text", text=f"SVG source:\n{svg.data}"))
        except ChemGlyphError:
            pass  # The PNG already rendered; keep the call successful.
    if save:
        parts.append(
            TextContent(
                type="text",
                text=f"Saved image to {_save_png(png.data)}",
            )
        )
    if fmt.strip().lower() == "cdxml":
        editable = render_molecule(
            structure, style=style, fmt="cdxml", abbreviate=abbreviate, number=number
        )
        if not editable.report["checks"]["cdxml_reads_back"]:
            text = "The CDXML did not read back as the input structure; check it before use."
            parts.append(TextContent(type="text", text=text))
        if save:
            text = f"Saved ChemDraw file to {_save(editable.data.encode(), 'cdxml')}"
        else:
            text = f"CDXML source:\n{editable.data}"
        parts.append(TextContent(type="text", text=text))
    return parts


@server.tool(
    name="render_equation",
    title="Typeset a chemical equation",
    annotations=_WRITES,
    description=(
        "Typeset a chemical formula or equation written as text and check that it "
        "balances. Use this for formulas and equations (H2SO4, 2H2 + O2 -> 2H2O), and "
        "render_reaction for schemes with drawn structures. Notation: SO4^2- or Na+ "
        "for charges, CuSO4.5H2O for hydrates, (aq) (s) (l) (g) for states, ' v' and "
        "' ^' after a formula for precipitate and gas, ^{14}_{6}C for nuclides. "
        "Arrows: ->, <=>, <->, or = as in Chinese textbooks, each with optional "
        "conditions [above][below]. Example: "
        '{"equation": "N2 + 3 H2 <=>[Fe][450 °C] 2 NH3"}. '
        "Returns a PNG, the equation as Unicode and as LaTeX (mhchem), and the balance "
        "of atoms and charge. An unbalanced equation is drawn as given, with suggested "
        "coefficients when they are unique; set balance to true to draw those. Balanced "
        "does not mean that the reaction happens. Conditions may be in Chinese "
        "(=[高温]). Styles: 'screen' (default), 'acs1996', 'textbook'. The PNG is also "
        "saved to Downloads/chemglyph unless save is false."
    ),
    structured_output=False,
)
def render_equation_tool(
    equation: str,
    style: str = "screen",
    balance: bool = False,
    max_width_pt: float | None = None,
    transparent: bool = True,
    save: bool = True,
) -> list[ImageContent | TextContent]:
    """MCP wrapper for :func:`chemglyph.render_equation`."""
    try:
        result = render_equation(
            equation,
            style=style,
            fmt="png",
            balance=balance,
            max_width_pt=max_width_pt,
            transparent=transparent,
        )
    except ChemGlyphError as exc:
        return [_error(str(exc))]
    lines = [
        f"text: {result.text}",
        f"latex: {result.latex}",
        f"balance: {result.balance.status} ({result.balance.detail})",
    ]
    if result.balance.suggestion:
        lines.append(f"suggested: {result.balance.suggestion}")
    lines.append(f"warnings: {result.warnings}")
    if save:
        lines.append(f"Saved image to {_save_png(result.data)}")
    return [
        ImageContent(
            type="image",
            data=base64.b64encode(result.data).decode("ascii"),
            mime_type="image/png",
        ),
        TextContent(type="text", text="\n".join(lines)),
    ]


@server.tool(
    name="render_reaction",
    title="Draw a reaction scheme",
    annotations=_WRITES,
    description=(
        "Draw a reaction scheme or synthesis route with structures, at journal scale, and "
        "return it as a PNG the chat client can display. Each reactant and product is a "
        "SMILES, or an object with 'structure' (or 'text' for a formula such as H2O), and "
        "optionally 'number' (compound number, e.g. '3a'), 'name' (checked against the "
        "structure), and 'coefficient'. Conditions are plain text; formulas in them get "
        "their subscripts, and \\n starts a new line. Arrows: 'forward', 'equilibrium', "
        "'resonance', 'retro'. A step that starts from the products before it continues the "
        "route, and the skeleton keeps its orientation. "
        'Example: {"steps": [{"reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"], '
        '"products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "1"}], '
        '"conditions": {"above": "H2SO4 (cat.)", "below": "rt, 15 min"}, "yield": "89%"}], '
        '"style": "acs1996"}. Set "abbreviate": true for protecting groups (Boc, TBS). '
        "Returns checks for every structure and, per step, the atoms that are on one side "
        "only: compare them with the reagents and byproducts you know. Set fmt to 'cdxml' "
        "to also save a file that ChemDraw opens for editing. The PNG is saved to "
        "Downloads/chemglyph unless save is false."
    ),
    structured_output=False,
)
def render_reaction_tool(
    spec: dict[str, Any], save: bool = True, fmt: str = "png"
) -> list[ImageContent | TextContent]:
    """MCP wrapper for :func:`chemglyph.render_scheme`."""
    raster = not os.environ.get("CHEMGLYPH_MCP_DISABLE_RASTER")
    try:
        result = render_scheme(spec, "png" if raster else "svg")
        editable = render_scheme(spec, "cdxml") if fmt.strip().lower() == "cdxml" else None
    except ChemGlyphError as exc:
        return [_error(str(exc))]
    lines = [f"verified: {result.report['verified']}"]
    for number, step in enumerate(result.report["steps"], start=1):
        lines.append(f"step {number}: {step['smiles']}")
        for side in ("reactants", "products"):
            if step[f"only_in_{side}"]:
                lines.append(f"  atoms only in the {side}: {step[f'only_in_{side}']}")
    lines.append(f"warnings: {result.warnings}")
    if not raster:
        lines.append(f"PNG output is turned off. SVG source:\n{result.data}")
    elif save:
        lines.append(f"Saved image to {_save_png(result.data)}")
    if editable is not None:
        if save:
            lines.append(f"Saved ChemDraw file to {_save(editable.data.encode(), 'cdxml')}")
        else:
            lines.append(f"CDXML source:\n{editable.data}")
    data = result.data if raster else result.data.encode()
    return [
        ImageContent(
            type="image",
            data=base64.b64encode(data).decode("ascii"),
            mime_type="image/png" if raster else "image/svg+xml",
        ),
        TextContent(type="text", text="\n".join(lines)),
    ]


@server.tool(
    name="validate_structure",
    title="Check a structure",
    annotations=_READS,
    description=(
        "Validate a structure string and return errors plus automatic fixes. "
        "Use this when a SMILES may be malformed and you need a repair "
        "suggestion before rendering. Example: "
        '{"structure": "c1cccc1"} returns the fixed SMILES "C1CCCC1".'
    ),
    structured_output=False,
)
def validate_structure_tool(structure: str) -> list[TextContent]:
    """MCP wrapper for :func:`chemglyph.validate_structure`."""
    try:
        report = validate_structure(structure)
    except ChemGlyphError as exc:
        return [_error(str(exc))]
    return [TextContent(type="text", text=str(asdict(report)))]


@server.tool(
    name="parse_name",
    title="Find a structure by name",
    annotations=_READS,
    description=(
        "Convert a chemical name into canonical SMILES. Use this when the user "
        "gives a name like 'caffeine' or '阿司匹林' and you need SMILES: it is "
        "safer than writing the SMILES from memory. Systematic English names "
        "and some common ones resolve offline via OPSIN (needs the "
        "chemglyph[opsin] extra and a Java runtime), Chinese names via the "
        "built-in dictionary; translate other Chinese names to English first. "
        "Trivial names such as geosmin need PubChem, which is only asked when "
        "the user started the server with CHEMGLYPH_ONLINE=1; the answer then "
        "names the PubChem record, so tell the user where the structure came from."
    ),
    structured_output=False,
)
def parse_name_tool(name: str) -> list[TextContent]:
    """MCP wrapper for :func:`chemglyph.resolve_name`."""
    try:
        found = resolve_name(name)
    except NotImplementedError as exc:
        return [_error(str(exc))]
    except ChemGlyphError as exc:
        return [_error(str(exc))]
    parts = [TextContent(type="text", text=found.smiles)]
    if found.source == "pubchem":
        parts.append(TextContent(type="text", text=f"source: {found.origin}"))
    return parts


def _error(message: str) -> TextContent:
    return TextContent(type="text", text=f"ChemGlyph error: {message}")


def _metadata(result: Any) -> TextContent:
    lines = [
        f"canonical_smiles: {result.canonical_smiles}",
        f"formula: {result.mol_formula}",
        f"molecular_weight: {result.mol_weight:.4f}",
        f"format: {result.fmt}",
        f"warnings: {result.warnings}",
    ]
    report = getattr(result, "report", None) or {}
    if report:
        lines.append(f"inchikey: {report['identity']['inchikey']}")
        lines.append(f"verified: {report['verified']} {report['checks']}")
        if report.get("abbreviations"):
            labels = ", ".join(group["label"] for group in report["abbreviations"])
            lines.append(f"abbreviations: {labels}")
        if report.get("name_check"):
            check = report["name_check"]
            lines.append(f"name_check: {check['status']}: {check['detail']}")
    return TextContent(type="text", text="\n".join(lines))


def _save_png(data: bytes) -> str:
    return _save(data, "png")


def _save(data: bytes, suffix: str) -> str:
    directory = Path(
        os.environ.get("CHEMGLYPH_MCP_SAVE_DIR") or (Path.home() / "Downloads" / "chemglyph")
    )
    directory.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    for number in range(1, 1000):  # several images can come within one second
        path = directory / f"chemglyph_{stamp}{f'-{number}' if number > 1 else ''}.{suffix}"
        try:
            with path.open("xb") as stream:
                stream.write(data)
        except FileExistsError:
            continue
        break
    return str(path)


def main() -> None:
    """Entry point for the ``chemglyph-mcp`` console script."""
    server.run(transport="stdio")


if __name__ == "__main__":
    main()
