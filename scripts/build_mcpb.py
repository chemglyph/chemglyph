"""Build dist/chemglyph.mcpb, the one-click extension for Claude Desktop.

Run from the repository root: python scripts/build_mcpb.py

The bundle holds the package itself and a pyproject.toml with its
dependencies; Claude Desktop installs those with uv, so the user needs
neither Python nor a terminal. The format is documented at
https://github.com/modelcontextprotocol/mcpb.
"""

from __future__ import annotations

import json
import sys
import tomllib
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

SERVER = '''"""Starts the ChemGlyph server from the bundle."""

from chemglyph.mcp_server import main

main()
'''

LONG_DESCRIPTION = """Draws molecules, chemical equations, and reaction schemes at journal \
sizes (ACS Document 1996 settings) and checks each one: every bond drawn, stereochemistry read \
back, the name compared with the structure, equations balanced. Figures are PNG, SVG, or files \
that ChemDraw opens for editing, saved to a folder you choose.

Structures never leave your computer. If you turn on online names, only the name of a compound \
is sent to PubChem."""


def manifest(project: dict, tools: list[dict[str, str]]) -> dict:
    return {
        "manifest_version": "0.4",
        "name": "chemglyph",
        "display_name": "ChemGlyph",
        "version": project["version"],
        "description": "Publication-quality chemical structures, equations, and reactions",
        "long_description": LONG_DESCRIPTION,
        "author": {"name": "random-orbit", "url": "https://github.com/chemglyph"},
        "repository": {"type": "git", "url": "https://github.com/chemglyph/chemglyph"},
        "homepage": "https://github.com/chemglyph/chemglyph",
        "support": "https://github.com/chemglyph/chemglyph/issues",
        "icon": "icon.png",
        "server": {
            "type": "uv",
            "entry_point": "src/server.py",
            "mcp_config": {
                "command": "uv",
                "args": ["run", "--directory", "${__dirname}", "src/server.py"],
                "env": {
                    "CHEMGLYPH_MCP_SAVE_DIR": "${user_config.folder}",
                    "CHEMGLYPH_ONLINE": "${user_config.online}",
                },
            },
        },
        "user_config": {
            "folder": {
                "type": "directory",
                "title": "Folder for figures",
                "description": "Every figure is saved here",
                "default": "${HOME}/Downloads/chemglyph",
                "required": False,
            },
            "online": {
                "type": "boolean",
                "title": "Look up names in PubChem",
                "description": (
                    "Sends the name of a compound (never a structure) to PubChem when it "
                    "cannot be read offline"
                ),
                "default": False,
                "required": False,
            },
        },
        "tools": tools,
        "keywords": ["chemistry", "molecules", "reactions", "chemical equations"],
        "license": "MIT",
        "compatibility": {
            "platforms": ["darwin", "win32", "linux"],
            "runtimes": {"python": project["requires-python"]},
        },
    }


def server_tools() -> list[dict[str, str]]:
    """Names and one-sentence descriptions of the server's tools."""
    import anyio

    from chemglyph.mcp_server import server

    found = anyio.run(server.list_tools)
    return [{"name": t.name, "description": t.description.split(". ")[0] + "."} for t in found]


def icon() -> bytes:
    """A benzene ring in the package's own drawing, white on dark green."""
    import re

    import resvg_py

    import chemglyph

    svg = chemglyph.render_molecule("c1ccccc1", style="textbook").data
    x, y, w, h = map(float, re.search(r'viewBox="([^"]+)"', svg).group(1).split())
    shapes = "".join(re.findall(r"<path[^>]*/>", svg)).replace("#000000", "#ffffff")
    scale = 300 / max(w, h)
    page = (
        '<svg xmlns="http://www.w3.org/2000/svg" width="512" height="512" viewBox="0 0 512 512">'
        '<rect width="512" height="512" rx="112" fill="#14532d"/>'
        f'<g transform="translate({256 - scale * (x + w / 2):.2f} '
        f'{256 - scale * (y + h / 2):.2f}) scale({scale:.4f})">{shapes}</g></svg>'
    )
    return bytes(resvg_py.svg_to_bytes(svg_string=page))


def main(target: Path = ROOT / "dist" / "chemglyph.mcpb") -> None:
    project = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    dependencies = "".join(f"  {json.dumps(d)},\n" for d in project["dependencies"])
    pyproject = (
        f'[project]\nname = "chemglyph-extension"\nversion = "{project["version"]}"\n'
        f'requires-python = "{project["requires-python"]}"\ndependencies = [\n{dependencies}]\n'
    )
    files: dict[str, bytes] = {
        "manifest.json": json.dumps(manifest(project, server_tools()), indent=2).encode(),
        "pyproject.toml": pyproject.encode(),
        "icon.png": icon(),
        "LICENSE": (ROOT / "LICENSE").read_bytes(),
        "src/server.py": SERVER.encode(),
    }
    package = ROOT / "src" / "chemglyph"
    for path in sorted(package.rglob("*")):
        if path.is_file() and "__pycache__" not in path.parts:
            files[f"src/chemglyph/{path.relative_to(package).as_posix()}"] = path.read_bytes()
    target.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as bundle:
        for name, data in files.items():
            entry = zipfile.ZipInfo(name, (2026, 1, 1, 0, 0, 0))
            entry.external_attr = 0o644 << 16
            entry.compress_type = zipfile.ZIP_DEFLATED
            bundle.writestr(entry, data)
    print(f"{target}: {len(files)} files, {target.stat().st_size / 1024:.0f} KB")


if __name__ == "__main__":
    main()
