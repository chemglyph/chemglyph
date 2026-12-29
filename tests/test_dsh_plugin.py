"""The DeepSeek Harness plugin in integrations/dsh names things that exist."""

from __future__ import annotations

import json
import re
from pathlib import Path

import anyio

import chemglyph
from chemglyph import mcp_server

PLUGIN = Path(__file__).parent.parent / "integrations" / "dsh"


def test_files_and_names_agree() -> None:
    package = json.loads((PLUGIN / "package.json").read_text(encoding="utf-8"))
    for name in package["files"] + [package["main"], package["dsh"]["bundle"]["patch"]]:
        assert (PLUGIN / name).exists(), name
    patch = (PLUGIN / "cordis.patch.yml").read_text(encoding="utf-8")
    assert f"name: {package['name']}" in patch and "serverName: chemglyph" in patch


def test_skill_names_real_tools_and_its_example_works() -> None:
    skill = (PLUGIN / "skill" / "chemglyph.md").read_text(encoding="utf-8")
    tools = {tool.name for tool in anyio.run(mcp_server.server.list_tools)}
    named = set(re.findall(r"`((?:render|parse|validate)_\w+)`", skill))
    assert named and named <= tools
    (example,) = re.findall(r"```json\n(.*?)```", skill, re.S)
    report = chemglyph.render_mechanism(json.loads(example)).report
    assert report["steps"][0]["status"] == "agrees"
