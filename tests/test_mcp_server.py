"""MCP server integration tests (see §9 of the specification).

Each test spawns the real server over stdio and drives it with the official
MCP client, so the protocol surface (tool list + call results) is exercised.
"""

from __future__ import annotations

import base64
import os
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

import anyio
from mcp import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client

from chemglyph import mcp_server

_SAVE_DIR = Path(tempfile.mkdtemp(prefix="chemglyph-mcp-test-"))


def _call_tool(tool: str, arguments: dict[str, Any], env: dict[str, str] | None = None) -> Any:
    async def run() -> Any:
        merged_env = {**os.environ, "CHEMGLYPH_MCP_SAVE_DIR": str(_SAVE_DIR)}
        if env:
            merged_env.update(env)
        params = StdioServerParameters(
            command=sys.executable,
            args=["-m", "chemglyph.mcp_server"],
            env=merged_env,
        )
        async with stdio_client(params) as (read_stream, write_stream):
            async with ClientSession(read_stream, write_stream) as session:
                await session.initialize()
                return await session.call_tool(tool, arguments)

    return anyio.run(run)


def _tool_names() -> set[str]:
    async def run() -> set[str]:
        params = StdioServerParameters(
            command=sys.executable,
            args=["-m", "chemglyph.mcp_server"],
        )
        async with stdio_client(params) as (read_stream, write_stream):
            async with ClientSession(read_stream, write_stream) as session:
                await session.initialize()
                tools = await session.list_tools()
                return {tool.name for tool in tools.tools}

    return anyio.run(run)


def test_server_exposes_its_tools() -> None:
    assert _tool_names() == {
        "render_molecule",
        "render_reaction",
        "render_mechanism",
        "validate_structure",
        "parse_name",
        "render_equation",
    }


def test_descriptions_say_what_tools_do_not_how_to_behave() -> None:
    """Claude's connector directory rejects instructions to the model."""
    tools = anyio.run(mcp_server.server.list_tools)
    names = {tool.name for tool in tools}
    for tool in tools:
        text = tool.description or ""
        assert not re.search(r"tell the user|give the user|from memory|\byou (know|must)\b", text)
        assert not any(name in text for name in names)


def test_validate_tool_description_example_is_true() -> None:
    """The example in the tool description must describe real behavior."""

    from chemglyph import validate_structure

    async def run() -> str:
        params = StdioServerParameters(command=sys.executable, args=["-m", "chemglyph.mcp_server"])
        async with stdio_client(params) as (read_stream, write_stream):
            async with ClientSession(read_stream, write_stream) as session:
                await session.initialize()
                tools = await session.list_tools()
                return next(t.description for t in tools.tools if t.name == "validate_structure")

    description = anyio.run(run)
    structure, fixed = re.search(
        r'"structure": "([^"]+)"\} returns the fixed SMILES "([^"]+)"', description
    ).groups()
    report = validate_structure(structure)
    assert not report.valid
    assert report.fixes[0].fixed_smiles == fixed


def test_render_molecule_returns_png_image_and_metadata() -> None:
    result = _call_tool("render_molecule", {"structure": "CC(=O)Oc1ccccc1C(=O)O"})
    assert not result.is_error
    contents = result.content
    image = next(item for item in contents if item.type == "image")
    text = next(item for item in contents if item.type == "text")
    assert image.mime_type == "image/png"
    png = base64.b64decode(image.data)
    assert png.startswith(b"\x89PNG\r\n\x1a\n")
    assert "format: png" in text.text
    assert "C9H8O4" in text.text


def test_render_molecule_svg_request_adds_svg_text_after_png() -> None:
    result = _call_tool("render_molecule", {"structure": "CCO", "fmt": "svg"})
    assert not result.is_error
    image = next(item for item in result.content if item.type == "image")
    assert image.mime_type == "image/png"
    texts = [item.text for item in result.content if item.type == "text"]
    assert any("<svg" in item for item in texts)


def test_render_molecule_save_writes_png_and_returns_path(tmp_path) -> None:
    env = {**os.environ, "CHEMGLYPH_MCP_SAVE_DIR": str(tmp_path)}
    result = _call_tool(
        "render_molecule",
        {"structure": "CCO", "save": True},
        env=env,
    )
    assert not result.is_error
    text = next(
        item.text
        for item in result.content
        if item.type == "text" and item.text.startswith("Saved image to")
    )
    saved_path = text.removeprefix("Saved image to ")
    assert saved_path.startswith(str(tmp_path))
    assert Path(saved_path).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_render_reaction_returns_png_image() -> None:
    result = _call_tool(
        "render_reaction",
        {
            "spec": {
                "steps": [
                    {
                        "reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"],
                        "products": ["CC(=O)Oc1ccccc1C(=O)O"],
                        "conditions": {"above": "H2SO4 (cat.)"},
                        "yield": "89%",
                    }
                ]
            }
        },
    )
    assert not result.is_error
    image = next(item for item in result.content if item.type == "image")
    assert image.mime_type == "image/png"
    png = base64.b64decode(image.data)
    assert png.startswith(b"\x89PNG\r\n\x1a\n")


def test_render_reaction_falls_back_to_svg_when_rasterizer_disabled() -> None:
    env = {**os.environ, "CHEMGLYPH_MCP_DISABLE_RASTER": "1"}
    result = _call_tool(
        "render_reaction",
        {
            "spec": {
                "steps": [
                    {
                        "reactants": ["OC(=O)c1ccccc1O"],
                        "products": ["CC(=O)Oc1ccccc1C(=O)O"],
                    }
                ]
            }
        },
        env=env,
    )
    assert not result.is_error
    image = next(item for item in result.content if item.type == "image")
    assert image.mime_type == "image/svg+xml"
    svg = base64.b64decode(image.data).decode("utf-8")
    assert "chemglyph-arrow" in svg
    text = next(item for item in result.content if item.type == "text")
    assert "SVG source:" in text.text


def test_validate_structure_returns_report_text() -> None:
    result = _call_tool("validate_structure", {"structure": "CC(=O)Oc1ccccc1C(=O)O"})
    assert not result.is_error
    text = next(item for item in result.content if item.type == "text")
    assert "'valid': True" in text.text


def test_parse_name_chinese_dictionary_resolves() -> None:
    result = _call_tool("parse_name", {"name": "阿司匹林"})
    assert not result.is_error
    text = next(item for item in result.content if item.type == "text")
    assert text.text == "CC(=O)Oc1ccccc1C(=O)O"


def test_parse_name_unknown_chinese_is_surfaced_as_error_text() -> None:
    result = _call_tool("parse_name", {"name": "某未知化合物"})
    assert not result.is_error
    text = next(item for item in result.content if item.type == "text")
    assert "built-in name table" in text.text


def test_render_molecule_checks_the_name_and_reports_verification() -> None:
    result = _call_tool(
        "render_molecule",
        {"structure": "CC(=O)Oc1ccccc1C(=O)O", "style": "acs1996", "name": "咖啡因"},
    )
    assert not result.is_error
    text = next(item.text for item in result.content if item.type == "text")
    assert "verified: True" in text
    assert "name_check: mismatch" in text
    assert "inchikey: BSYNRYMUTXBXSQ-UHFFFAOYSA-N" in text


def test_render_molecule_abbreviates_on_request() -> None:
    result = _call_tool(
        "render_molecule",
        {"structure": "CC(C)(C)OC(=O)N1CCCCC1", "abbreviate": True, "save": False},
    )
    assert not result.is_error
    assert result.content[0].type == "image"
    text = next(item.text for item in result.content if item.type == "text")
    assert "abbreviations: Boc" in text
    assert "verified: True" in text


def test_render_equation_reports_the_balance() -> None:
    result = _call_tool("render_equation", {"equation": "H2 + O2 -> H2O", "save": False})
    image, text = result.content
    assert image.mime_type == "image/png"
    assert "balance: unbalanced" in text.text
    assert "suggested: 2 H2 + O2 -> 2 H2O" in text.text
    result = _call_tool(
        "render_equation", {"equation": "H2 + O2 -> H2O", "balance": True, "save": False}
    )
    assert "text: 2 H₂ + O₂ → 2 H₂O" in result.content[1].text


def test_images_saved_in_one_second_are_all_kept(tmp_path, monkeypatch) -> None:
    from chemglyph.mcp_server import _save_png

    monkeypatch.setenv("CHEMGLYPH_MCP_SAVE_DIR", str(tmp_path))
    paths = {_save_png(b"image %d" % n) for n in range(5)}
    assert len(paths) == len(list(tmp_path.iterdir())) == 5


def test_cdxml_is_saved_beside_the_image(tmp_path) -> None:
    env = {"CHEMGLYPH_MCP_SAVE_DIR": str(tmp_path)}
    result = _call_tool("render_molecule", {"structure": "CCO", "fmt": "cdxml"}, env)
    assert "Saved ChemDraw file to" in result.content[-1].text
    (saved,) = tmp_path.glob("*.cdxml")
    assert "<CDXML" in saved.read_text()
