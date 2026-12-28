"""The Claude Desktop extension: complete, and in step with the package."""

from __future__ import annotations

import importlib.util
import json
import re
import tomllib
import zipfile
from pathlib import Path

import pytest

import chemglyph

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def bundle(tmp_path_factory) -> zipfile.ZipFile:
    spec = importlib.util.spec_from_file_location("build_mcpb", ROOT / "scripts/build_mcpb.py")
    build = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(build)
    target = tmp_path_factory.mktemp("bundle") / "chemglyph.mcpb"
    build.main(target)
    return zipfile.ZipFile(target)


def test_holds_the_whole_package(bundle: zipfile.ZipFile) -> None:
    names = set(bundle.namelist())
    package = ROOT / "src"
    expected = {
        f"src/{path.relative_to(package).as_posix()}"
        for path in (package / "chemglyph").rglob("*")
        if path.is_file() and "__pycache__" not in path.parts
    }
    assert expected | {"manifest.json", "pyproject.toml", "icon.png", "src/server.py"} <= names


def test_manifest_matches_the_package(bundle: zipfile.ZipFile) -> None:
    manifest = json.loads(bundle.read("manifest.json"))
    assert manifest["version"] == chemglyph.__version__
    assert {tool["name"] for tool in manifest["tools"]} >= {"render_molecule", "render_equation"}
    assert manifest["user_config"]["online"]["default"] is False
    used = set(re.findall(r"\$\{user_config\.(\w+)\}", json.dumps(manifest["server"])))
    assert used == set(manifest["user_config"])


def test_dependencies_match(bundle: zipfile.ZipFile) -> None:
    ours = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]
    theirs = tomllib.loads(bundle.read("pyproject.toml").decode())["project"]
    assert theirs["dependencies"] == ours["dependencies"]
    assert theirs["requires-python"] == ours["requires-python"]
