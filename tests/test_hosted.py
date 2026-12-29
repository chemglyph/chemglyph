"""The hosted server, started for real and used through HTTP."""

from __future__ import annotations

import base64
import json
import os
import re
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import anyio
import pytest
from mcp import ClientSession
from mcp.client.streamable_http import streamable_http_client

from chemglyph.hosted import MAX_ATOMS, pack, unpack
from chemglyph.workers import WorkerError, WorkerPool

SECRET = "CC(=O)Oc1ccccc1C(=O)O"


def _start(tmp_path, **extra: str):
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    base = f"http://127.0.0.1:{port}"
    env = {
        **os.environ,
        "PORT": str(port),
        "CHEMGLYPH_PUBLIC_URL": base,
        "CHEMGLYPH_WORKERS": "1",
        "HOME": str(tmp_path),
        "NO_PROXY": "127.0.0.1",
        "no_proxy": "127.0.0.1",
        **extra,
    }
    env.pop("CHEMGLYPH_ONLINE", None)
    log = (tmp_path / "log.txt").open("w")
    process = subprocess.Popen(
        [sys.executable, "-m", "chemglyph.hosted"], env=env, stdout=log, stderr=log
    )
    for _ in range(150):
        try:
            if _get(f"{base}/health")[0] == 200:
                return process, base
        except OSError:
            time.sleep(0.2)
    process.kill()
    raise RuntimeError((tmp_path / "log.txt").read_text())


def _get(url: str) -> tuple[int, dict[str, str], bytes]:
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        with opener.open(url, timeout=60) as answer:
            return answer.status, dict(answer.headers), answer.read()
    except urllib.error.HTTPError as exc:
        return exc.code, dict(exc.headers), exc.read()


@pytest.fixture(scope="module")
def folder(tmp_path_factory):
    return tmp_path_factory.mktemp("home")


@pytest.fixture(scope="module")
def base(folder):
    process, address = _start(folder)
    yield address
    process.terminate()
    process.wait(20)


def _session(base: str, use):
    async def run():
        async with streamable_http_client(f"{base}/mcp") as streams:
            async with ClientSession(streams[0], streams[1]) as session:
                await session.initialize()
                return await use(session)

    return anyio.run(run)


def _call(base: str, tool: str, arguments: dict):
    return _session(base, lambda session: session.call_tool(tool, arguments)).content


def test_tools_are_marked_for_the_directory(base: str) -> None:
    tools = _session(base, lambda session: session.list_tools()).tools
    assert {t.name for t in tools} == {
        "render_molecule",
        "render_equation",
        "render_reaction",
        "render_mechanism",
        "validate_structure",
        "parse_name",
    }
    for tool in tools:
        assert tool.title and tool.annotations.read_only_hint is True
        assert tool.annotations.destructive_hint is False
        # nothing about the local server's files and settings
        assert not re.search(r"Downloads|\bsave\b|fmt|CHEMGLYPH|Java", tool.description)
        assert not {"save", "fmt"} & set(tool.input_schema["properties"])


def test_molecule_and_its_links(base: str) -> None:
    image, text, links = _call(
        base, "render_molecule", {"structure": SECRET, "style": "acs1996", "number": "1"}
    )
    assert base64.b64decode(image.data).startswith(b"\x89PNG")
    assert "verified: True" in text.text
    urls = dict(re.findall(r"^(\w+): (http\S+)$", links.text, re.M))
    assert set(urls) == {"png", "svg", "pdf", "cdxml"}
    starts = {"png": b"\x89PNG", "svg": b"<svg", "pdf": b"%PDF", "cdxml": b"<?xml"}
    for fmt, url in urls.items():
        status, headers, data = _get(url)
        assert status == 200 and data.startswith(starts[fmt]), fmt
        assert headers["x-content-type-options"] == "nosniff"
        assert ("attachment" in headers["content-disposition"]) == (fmt != "png")
    assert _get(urls["png"])[2] == base64.b64decode(image.data)


def test_equation_and_reaction(base: str) -> None:
    content = _call(base, "render_equation", {"equation": "H2 + O2 -> H2O", "balance": True})
    assert "2 H₂ + O₂ → 2 H₂O" in content[1].text
    assert "cdxml" not in content[2].text
    spec = {"steps": [{"reactants": ["CCO"], "products": ["CC=O"]}], "style": "acs1996"}
    content = _call(base, "render_reaction", {"spec": spec})
    assert "verified: True" in content[1].text
    (url,) = re.findall(r"^cdxml: (\S+)$", content[2].text, re.M)
    assert b"ReactionStepReactants" in _get(url)[2]


SN2 = {
    "frames": [
        {
            "species": ["[OH-:1]", "[CH3:2][Br:3]"],
            "arrows": [{"from": 1, "to": 2}, {"from": [2, 3], "to": 3}],
        },
        {"species": ["CO", "[Br-]"]},
    ],
    "style": "acs1996",
}


def test_mechanism_and_its_links(base: str) -> None:
    content = _call(base, "render_mechanism", {"spec": SN2})
    assert "frame 1: arrows agrees" in content[1].text
    urls = dict(re.findall(r"^(\w+): (http\S+)$", content[2].text, re.M))
    starts = {"png": b"\x89PNG", "svg": b"<svg", "pdf": b"%PDF", "cdxml": b"<?xml"}
    assert set(urls) == set(starts)
    for fmt, url in urls.items():
        assert _get(url)[2].startswith(starts[fmt]), fmt
    one_arrow = {"frames": [{**SN2["frames"][0], "arrows": [{"from": 1, "to": 2}]}]}
    assert "impossible" in _call(base, "render_mechanism", {"spec": one_arrow})[1].text


def test_mechanism_limits(base: str) -> None:
    frame = SN2["frames"][0]
    for spec, word in (
        ({"frames": [frame] * 13}, "frames"),
        ({"frames": [{**frame, "arrows": frame["arrows"] * 7}]}, "arrows"),
        ({"frames": [{"species": ["C" * (3 * MAX_ATOMS + 1)]}]}, "atoms"),
        ({"frames": [1]}, "frame"),
        ({}, "frames"),
    ):
        (part,) = _call(base, "render_mechanism", {"spec": spec})
        assert part.text.startswith("ChemGlyph error") and word in part.text, spec


def test_errors_are_messages(base: str) -> None:
    (part,) = _call(base, "render_molecule", {"structure": "not a molecule"})
    assert part.text.startswith("ChemGlyph error")
    (part,) = _call(base, "render_molecule", {"structure": "C" * (3 * MAX_ATOMS + 1)})
    assert "atoms" in part.text
    step = {"reactants": ["C"], "products": ["C"]}
    (part,) = _call(base, "render_reaction", {"spec": {"steps": [step] * 13}})
    assert "steps" in part.text
    for odd in ({}, {"steps": "x"}, {"steps": [1]}, {"steps": [{"reactants": 1}]}):
        (part,) = _call(base, "render_reaction", {"spec": odd})
        assert part.text.startswith("ChemGlyph error"), odd


@pytest.mark.parametrize(
    "path",
    [
        "/f/nonsense/molecule.png",
        "/f/" + pack("molecule", {"structure": "C"}) + "/molecule.gif",
        "/f/" + pack("equation", {"equation": "H2O"}) + "/equation.cdxml",
        "/f/" + pack("name", {"name": "x"}) + "/name.png",
        "/f/" + pack("molecule", {"structure": "C", "dpi": 90000}) + "/molecule.png",
    ],
)
def test_wrong_links_are_not_found(base: str, path: str) -> None:
    assert _get(base + path)[0] == 404


@pytest.mark.parametrize("arguments", [{}, {"structure": 5}, {"structure": "C(("}])
def test_links_with_wrong_content_do_not_crash(base: str, arguments: dict) -> None:
    status, _, body = _get(f"{base}/f/{pack('molecule', arguments)}/molecule.png")
    assert status in (422, 503) and body.startswith(b"ChemGlyph error")
    assert _get(f"{base}/f/{pack('molecule', {'structure': 'C'})}/molecule.png")[0] == 200


def test_pages(base: str) -> None:
    status, _, home = _get(base + "/")
    assert status == 200 and f"{base}/mcp".encode() in home
    status, _, privacy = _get(base + "/privacy")
    assert status == 200 and b"Nothing you submit is stored" in privacy
    for icon, start in (
        ("favicon.ico", b"\0\0\1\0"),
        ("icon.png", b"\x89PNG"),
        ("icon.svg", b"<svg"),
    ):
        status, _, data = _get(f"{base}/{icon}")
        assert status == 200 and data.startswith(start)
    assert _get(base + "/hosted.py")[0] == 404


def test_nothing_is_stored_or_logged(base: str, folder) -> None:
    """What the privacy page says, checked on the server that ran the tests above."""
    _call(base, "render_molecule", {"structure": SECRET + "X(("})
    _get(f"{base}/f/{pack('molecule', {'structure': SECRET})}/molecule.png")
    assert [path.name for path in folder.rglob("*") if path.is_file()] == ["log.txt"]
    log = (folder / "log.txt").read_text()
    assert SECRET not in log and "/f/" not in log and "not a molecule" not in log


def test_rate_limit(tmp_path) -> None:
    process, address = _start(tmp_path, CHEMGLYPH_RATE="3")
    try:
        codes = [_get(address + "/")[0] for _ in range(8)]
        assert codes.count(429) >= 2 and codes[0] == 200
        assert _get(address + "/health")[0] == 200
    finally:
        process.terminate()
        process.wait(20)


def test_links_hold_the_request() -> None:
    arguments = {"spec": {"steps": [{"reactants": ["CCO"], "conditions": {"above": "高温"}}]}}
    token = pack("reaction", arguments)
    assert re.fullmatch(r"[\w-]+", token)
    assert unpack(token) == ("reaction", arguments)
    bomb = pack("molecule", {"structure": "C" * 50_000_000})
    with pytest.raises(ValueError):
        unpack(bomb)
    for wrong in ("", "abc", pack("shell", {})):
        with pytest.raises(ValueError):
            unpack(wrong)


def _sleep(seconds: float) -> str:
    time.sleep(seconds)
    return "done"


def _die() -> None:
    os._exit(3)


def _slow_setup() -> None:
    time.sleep(2)


def test_starting_a_worker_is_not_counted_as_drawing() -> None:
    pool = WorkerPool(size=1, timeout=1.0, setup=_slow_setup)
    try:
        assert anyio.run(pool.run, _sleep, 0) == "done"
    finally:
        pool.close()


def _load_this_module() -> None:
    """As a setup, it makes the worker import what the calls below need."""


def test_worker_that_hangs_or_dies_is_replaced() -> None:
    pool = WorkerPool(size=1, timeout=1.0, setup=_load_this_module)
    try:

        async def run() -> None:
            with pytest.raises(WorkerError, match="longer than 1 seconds"):
                await pool.run(_sleep, 30)
            with pytest.raises(WorkerError, match="failed"):
                await pool.run(_die)
            pool.timeout = 20.0
            assert await pool.run(_sleep, 0) == "done"

        anyio.run(run)
    finally:
        pool.close()


def test_full_queue_is_refused() -> None:
    pool = WorkerPool(size=1, timeout=20.0, waiting=2)
    try:

        async def run() -> list[str]:
            answers: list[str] = []

            async def one() -> None:
                try:
                    answers.append(await pool.run(_sleep, 0.5))
                except WorkerError as exc:
                    answers.append(str(exc))

            async with anyio.create_task_group() as group:
                for _ in range(4):
                    group.start_soon(one)
            return answers

        answers = anyio.run(run)
        assert answers.count("done") == 2
        assert sum("busy" in answer for answer in answers) == 2
    finally:
        pool.close()


def _json(url: str, **arguments: str) -> tuple[int, dict, dict]:
    status, headers, body = _get(f"{url}?{urllib.parse.urlencode(arguments)}")
    return status, json.loads(body), headers


def test_name_lookup_over_http(base: str) -> None:
    status, found, headers = _json(f"{base}/api/name", name="香豆素")
    assert status == 200 and found["smiles"] == "O=c1ccc2ccccc2o1"
    assert found["formula"] == "C9H6O2" and "PubChem CID 323" in found["source"]
    assert headers["access-control-allow-origin"] == "*"
    status, found, headers = _json(f"{base}/api/name", name="no such compound")
    assert status == 404 and found["error"] and "cache-control" not in headers
    assert _json(f"{base}/api/name")[0] == 400
    assert _json(f"{base}/api/name", name="x" * 1001)[0] == 422


def test_name_check_over_http(base: str) -> None:
    def check(name: str, structure: str) -> tuple[int, dict]:
        return _json(f"{base}/api/check", name=name, structure=structure)[:2]

    assert check("ethanol", "CCO")[1]["match"] is True
    mirror = check("(-)-menthol", "C[C@@H]1CC[C@@H]([C@H](C1)O)C(C)C")[1]
    assert (mirror["match"], mirror["status"]) == (False, "stereo_differs")
    assert mirror["given"]["inchikey"] != mirror["named"]["inchikey"]
    unknown = check("no such compound", "CCO")[1]
    assert unknown["match"] is None and unknown["named"] is None
    assert check("ethanol", "C((")[0] == 422
    assert check("ethanol", "C" * (3 * MAX_ATOMS + 1))[0] == 422
    assert _json(f"{base}/api/check", name="ethanol")[0] == 400


def test_usage_is_counted_without_content(tmp_path) -> None:
    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    process, base = _start(tmp_path, CHEMGLYPH_METRICS_PORT=str(port))
    try:
        _json(f"{base}/api/name", name="aspirin")
        _json(f"{base}/api/name", name="no such compound")
        _call(base, "render_molecule", {"structure": SECRET})
        _call(base, "render_molecule", {"structure": "C(("})
        text = _get(f"http://127.0.0.1:{port}/metrics")[2].decode()
        assert _get(f"{base}/metrics")[0] == 404
    finally:
        process.kill()
    assert text.splitlines()[1:] == [
        'chemglyph_requests_total{kind="api_name",result="error"} 1',
        'chemglyph_requests_total{kind="api_name",result="ok"} 1',
        'chemglyph_requests_total{kind="molecule",result="error"} 1',
        'chemglyph_requests_total{kind="molecule",result="ok"} 1',
    ]


def _post(url: str, body: bytes) -> tuple[int, dict]:
    request = urllib.request.Request(url, body, {"Content-Type": "application/json"})
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    try:
        with opener.open(request, timeout=60) as answer:
            return answer.status, json.loads(answer.read())
    except urllib.error.HTTPError as error:
        return error.code, json.loads(error.read())


def test_drawing_page(base: str) -> None:
    status, headers, body = _get(f"{base}/draw")
    text = body.decode()
    assert status == 200 and "{{" not in text and "羟醛加成" in text
    assert "default-src 'none'" in headers["content-security-policy"]
    assert not re.search(r"""(?:src|href)=["']https?://(?!github\.com)""", text)
    fields = {"kind": "molecule", "style": "acs1996", "structure": "香豆素"}
    status, answer = _post(f"{base}/api/draw", json.dumps(fields).encode())
    assert status == 200 and set(answer["links"]) == {"png", "svg", "pdf", "cdxml"}
    assert _get(base + answer["links"]["png"])[2].startswith(b"\x89PNG")
    fields["structure"] = "no such compound"
    assert _post(f"{base}/api/draw", json.dumps(fields).encode())[1]["error"] == "unknown"
    assert _post(f"{base}/api/draw", b"{")[0] == 400
    assert _post(f"{base}/api/draw", b"[1]")[1]["error"] == "failed"
    assert _post(f"{base}/api/draw", b'"' + b"x" * 100_001 + b'"')[0] == 413
