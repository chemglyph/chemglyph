"""ChemGlyph as a public MCP server over HTTP, for AI apps in the browser.

Run with ``python -m chemglyph.hosted``. It has the tools of the local server
without the file system: figures come back in the chat, with download links
for PNG, SVG, PDF, and ChemDraw files. A link holds the whole request, and
opening it draws the figure again, so nothing anyone submits is stored.

Settings come from the environment: ``PORT`` (8080), ``CHEMGLYPH_PUBLIC_URL``
(the address people reach the server at), ``CHEMGLYPH_WORKERS`` (2),
``CHEMGLYPH_TIMEOUT`` (seconds per drawing, 20), ``CHEMGLYPH_RATE``
(requests a minute per address, 600; all users of claude.ai share a few
addresses), and ``CHEMGLYPH_ONLINE`` (also look names up in PubChem; off).
"""

from __future__ import annotations

import base64
import json
import os
import re
import time
import zlib
from collections import Counter
from importlib import resources
from typing import Any

import anyio
from mcp.server.mcpserver import MCPServer
from mcp.server.transport_security import TransportSecuritySettings
from mcp.types import ImageContent, TextContent, ToolAnnotations
from starlette.requests import Request
from starlette.responses import HTMLResponse, JSONResponse, PlainTextResponse, Response

from . import (
    __version__,
    mcp_server,
    naming,
    render_equation,
    render_mechanism,
    render_molecule,
    render_scheme,
)
from .errors import ChemGlyphError
from .naming import online_default
from .workers import WorkerError, WorkerPool

MAX_ATOMS = 300
MAX_STEPS = 12
MAX_ARROWS = 12  # in one frame of a mechanism
MAX_TEXT = 100_000  # a large molfile
MAX_LINK = 6_000  # longer links break in some browsers and chats
MEDIA = {
    "png": "image/png",
    "svg": "image/svg+xml",
    "pdf": "application/pdf",
    "cdxml": "chemical/x-cdxml",
}
_FORMATS = {
    "molecule": ("png", "svg", "pdf", "cdxml"),
    "equation": ("png", "svg", "pdf"),
    "reaction": ("png", "svg", "pdf", "cdxml"),
    "mechanism": ("png", "svg", "pdf", "cdxml"),
}
_ARGUMENTS = {
    "molecule": {
        "structure",
        "style",
        "name",
        "number",
        "abbreviate",
        "highlight_atoms",
        "show_atom_indices",
    },
    "equation": {"equation", "style", "balance", "max_width_pt"},
    "reaction": {"spec"},
    "mechanism": {"spec"},
}
_DRAWN_IN_STEPS = {
    "reaction": ("steps", ("reactants", "products")),
    "mechanism": ("frames", ("species",)),
}
# What the local tools say about files does not hold here.
_LOCAL_TEXT = [
    re.compile(
        r"Set fmt to 'svg' .*? the PNG preview is always included\. .*?"
        r"Set save to false to skip the file\. "
    ),
    re.compile(r" ?The PNG is also saved to Downloads/chemglyph unless save is false\."),
    re.compile(
        r" ?Set fmt to 'cdxml' to also save a file that ChemDraw opens for editing\. "
        r"The PNG is saved to Downloads/chemglyph unless save is false\."
    ),
    re.compile(
        r"Other systematic English names need the .*? "
        r"started the server with CHEMGLYPH_ONLINE=1\. "
    ),
]
_LINKS = " The result has download links (PNG, SVG, PDF, and CDXML for ChemDraw where it applies)."


# --- run in the workers ---------------------------------------------------------


def _check_size(tool: str, arguments: dict[str, Any]) -> None:
    if len(json.dumps(arguments)) > MAX_TEXT:
        raise ChemGlyphError("the input is too long")
    if tool == "equation" and len(arguments["equation"]) > 2_000:
        raise ChemGlyphError("the equation is too long")
    structures = []
    if tool == "molecule":
        structures = [arguments["structure"]]
    elif tool in _DRAWN_IN_STEPS:
        key, sides = _DRAWN_IN_STEPS[tool]
        steps = arguments["spec"].get(key)
        if isinstance(steps, list):
            if len(steps) > MAX_STEPS:
                raise ChemGlyphError(f"a {tool} can have at most {MAX_STEPS} {key} here")
            for step in steps:
                arrows = step.get("arrows") if isinstance(step, dict) else None
                if isinstance(arrows, list) and len(arrows) > MAX_ARROWS:
                    raise ChemGlyphError(f"a frame can have at most {MAX_ARROWS} arrows here")
                for side in sides:
                    entries = step.get(side) if isinstance(step, dict) else None
                    for entry in entries if isinstance(entries, list) else []:
                        text = entry.get("structure") if isinstance(entry, dict) else entry
                        if isinstance(text, str):
                            structures.append(text)
    if len(structures) > 4 * MAX_STEPS:
        raise ChemGlyphError("the figure has too many structures")
    for text in structures:
        # An upper bound: every atom of a SMILES or a molfile line has a letter.
        atoms = text.count("\n") if "\n" in text else sum(c.isalpha() for c in text)
        if atoms > 3 * MAX_ATOMS:
            raise ChemGlyphError(f"structures can have about {MAX_ATOMS} atoms here")


def _call_tool(tool: str, arguments: dict[str, Any]) -> list[dict]:
    functions = {
        "molecule": mcp_server.render_molecule_tool,
        "equation": mcp_server.render_equation_tool,
        "reaction": mcp_server.render_reaction_tool,
        "mechanism": mcp_server.render_mechanism_tool,
        "validate": mcp_server.validate_structure_tool,
        "name": mcp_server.parse_name_tool,
    }
    if tool in _FORMATS:
        arguments = {**arguments, "save": False}
    try:
        _check_size(tool, arguments)
    except ChemGlyphError as exc:
        return [{"text": f"ChemGlyph error: {exc}"}]
    return [
        {"image": part.data} if isinstance(part, ImageContent) else {"text": part.text}
        for part in functions[tool](**arguments)
    ]


def _draw_file(tool: str, arguments: dict[str, Any], fmt: str) -> bytes | str:
    """The figure as bytes, or a message for the user."""
    try:
        _check_size(tool, arguments)
        if tool == "molecule":
            data = render_molecule(fmt=fmt, **arguments).data
        elif tool == "equation":
            data = render_equation(fmt=fmt, **arguments).data
        elif tool == "mechanism":
            data = render_mechanism(arguments["spec"], fmt).data
        else:
            data = render_scheme(arguments["spec"], fmt).data
    except (ChemGlyphError, TypeError, KeyError) as exc:
        return f"ChemGlyph error: {exc}"
    return data.encode() if isinstance(data, str) else data


def _warm_up() -> None:
    # RDKit writes structures it cannot read to stderr, which hosts keep as logs.
    nowhere = os.open(os.devnull, os.O_WRONLY)
    os.dup2(nowhere, 1)
    os.dup2(nowhere, 2)
    naming.ONLINE_HINT = "not used by this server"
    render_molecule("C", fmt="png", name="methane")
    render_equation("H2O", fmt="png")


# --- links ----------------------------------------------------------------------


def pack(tool: str, arguments: dict[str, Any]) -> str:
    """The request as a URL-safe token."""
    text = json.dumps([tool, arguments], ensure_ascii=False, separators=(",", ":"))
    return base64.urlsafe_b64encode(zlib.compress(text.encode(), 9)).decode().rstrip("=")


def unpack(token: str) -> tuple[str, dict[str, Any]]:
    """The request in a token; ``ValueError`` if it is not one of ours."""
    try:
        packed = base64.urlsafe_b64decode(token + "=" * (-len(token) % 4))
        text = zlib.decompressobj().decompress(packed, 2 * MAX_TEXT)
        tool, arguments = json.loads(text)
    except (ValueError, zlib.error, TypeError) as exc:
        raise ValueError("not a figure link") from exc
    if tool not in _FORMATS or not isinstance(arguments, dict):
        raise ValueError("not a figure link")
    if set(arguments) - _ARGUMENTS[tool]:
        raise ValueError("not a figure link")
    return tool, arguments


def _links(base: str, tool: str, arguments: dict[str, Any]) -> str:
    token = pack(tool, arguments)
    if len(token) > MAX_LINK:
        return "This figure is too large for download links; save the image from the chat."
    lines = [f"{fmt}: {base}/f/{token}/{tool}.{fmt}" for fmt in _FORMATS[tool]]
    return "Download links:\n" + "\n".join(lines)


# --- the server -----------------------------------------------------------------


class RateLimit:
    """ASGI middleware: at most ``rate`` requests a minute from one address."""

    def __init__(self, app, rate: int) -> None:
        self.app, self.rate = app, rate
        self.minute, self.seen = 0, Counter()

    async def __call__(self, scope, receive, send) -> None:
        if scope["type"] == "http" and scope["path"] != "/health":
            minute = int(time.monotonic() // 60)
            if minute != self.minute:
                self.minute, self.seen = minute, Counter()
            headers = dict(scope["headers"])
            client = headers.get(b"fly-client-ip") or (scope.get("client") or ("",))[0]
            self.seen[client] += 1
            if self.seen[client] > self.rate:
                reply = PlainTextResponse(
                    "Too many requests, try again in a minute.\n", 429, {"Retry-After": "60"}
                )
                await reply(scope, receive, send)
                return
        await self.app(scope, receive, send)


def _descriptions() -> dict[str, str]:
    """The local tools' descriptions, without what they say about files."""
    tools = anyio.run(mcp_server.server.list_tools)
    found = {}
    for tool in tools:
        text = tool.description or ""
        for pattern in _LOCAL_TEXT[:3]:
            text = pattern.sub("", text)
        text = _LOCAL_TEXT[3].sub(
            "Other systematic English names are read by OPSIN. ",
            text,
        )
        found[tool.name] = text.strip() + (_LINKS if tool.name.startswith("render") else "")
    return found


def build_server(pool: WorkerPool, base: str) -> MCPServer:
    """The MCP server with its web pages; drawings run in ``pool``."""
    server = MCPServer(
        name="chemglyph",
        title="ChemGlyph",
        description="Publication-quality chemical structures, equations, and reactions",
        website_url="https://github.com/chemglyph/chemglyph",
        version=__version__,
        log_level="WARNING",
    )
    descriptions = _descriptions()

    async def call(tool: str, arguments: dict[str, Any]) -> list[ImageContent | TextContent]:
        arguments = {k: v for k, v in arguments.items() if v not in (None, False)}
        try:
            parts = await pool.run(_call_tool, tool, arguments)
        except WorkerError as exc:
            parts = [{"text": f"ChemGlyph error: {exc}"}]
        content: list[ImageContent | TextContent] = [
            ImageContent(type="image", data=part["image"], mime_type="image/png")
            if "image" in part
            else TextContent(type="text", text=part["text"])
            for part in parts
        ]
        if any("image" in part for part in parts):
            content.append(TextContent(type="text", text=_links(base, tool, arguments)))
        return content

    def tool(name: str, title: str):
        return server.tool(
            name=name,
            title=title,
            description=descriptions[name],
            annotations=ToolAnnotations(
                title=title,
                read_only_hint=True,
                destructive_hint=False,
                idempotent_hint=True,
                open_world_hint=online_default(),
            ),
            structured_output=False,
        )

    @tool("render_molecule", "Draw a molecule")
    async def molecule(
        structure: str,
        style: str = "screen",
        name: str | None = None,
        number: str | None = None,
        abbreviate: bool | list[str] = False,
        highlight_atoms: list[int] | None = None,
        show_atom_indices: bool = False,
    ) -> list[ImageContent | TextContent]:
        return await call(
            "molecule",
            {
                "structure": structure,
                "style": style,
                "name": name,
                "number": number,
                "abbreviate": abbreviate,
                "highlight_atoms": highlight_atoms,
                "show_atom_indices": show_atom_indices,
            },
        )

    @tool("render_equation", "Typeset a chemical equation")
    async def equation(
        equation: str,
        style: str = "screen",
        balance: bool = False,
        max_width_pt: float | None = None,
    ) -> list[ImageContent | TextContent]:
        return await call(
            "equation",
            {
                "equation": equation,
                "style": style,
                "balance": balance,
                "max_width_pt": max_width_pt,
            },
        )

    @tool("render_reaction", "Draw a reaction scheme")
    async def reaction(spec: dict[str, Any]) -> list[ImageContent | TextContent]:
        return await call("reaction", {"spec": spec})

    @tool("render_mechanism", "Draw a reaction mechanism")
    async def mechanism(spec: dict[str, Any]) -> list[ImageContent | TextContent]:
        return await call("mechanism", {"spec": spec})

    @tool("validate_structure", "Check a structure")
    async def validate(structure: str) -> list[ImageContent | TextContent]:
        return await call("validate", {"structure": structure})

    @tool("parse_name", "Find a structure by name")
    async def parse(name: str) -> list[ImageContent | TextContent]:
        return await call("name", {"name": name})

    @server.custom_route("/f/{token}/{file}", methods=["GET"])
    async def figure(request: Request) -> Response:
        fmt = request.path_params["file"].rpartition(".")[2]
        try:
            kind, arguments = unpack(request.path_params["token"])
            if fmt not in _FORMATS[kind]:
                raise ValueError("no such format")
        except ValueError:
            return PlainTextResponse("This is not a ChemGlyph figure link.\n", 404)
        try:
            data = await pool.run(_draw_file, kind, arguments, fmt)
        except WorkerError as exc:
            return PlainTextResponse(f"ChemGlyph error: {exc}\n", 503)
        if isinstance(data, str):
            return PlainTextResponse(data + "\n", 422)
        shown = "inline" if fmt == "png" else "attachment"
        return Response(
            data,
            media_type=MEDIA[fmt],
            headers={
                "Content-Disposition": f'{shown}; filename="chemglyph-{kind}.{fmt}"',
                "Cache-Control": "public, max-age=86400",
                "Content-Security-Policy": "default-src 'none'; style-src 'unsafe-inline'",
                "X-Content-Type-Options": "nosniff",
            },
        )

    @server.custom_route("/health", methods=["GET"])
    async def health(request: Request) -> Response:
        return JSONResponse({"status": "ok", "version": __version__})

    @server.custom_route("/", methods=["GET"])
    async def home(request: Request) -> Response:
        return _page("index.html", base)

    @server.custom_route("/privacy", methods=["GET"])
    async def privacy(request: Request) -> Response:
        return _page("privacy.html", base)

    for name in ICONS:
        server.custom_route(f"/{name}", methods=["GET"])(_icon)

    return server


ICONS = {"favicon.ico": "image/x-icon", "icon.png": "image/png", "icon.svg": "image/svg+xml"}


async def _icon(request: Request) -> Response:
    name = request.url.path.lstrip("/")
    data = (resources.files("chemglyph") / "pages" / name).read_bytes()
    return Response(
        data, media_type=ICONS[name], headers={"Cache-Control": "public, max-age=86400"}
    )


def _page(name: str, base: str) -> HTMLResponse:
    text = (resources.files("chemglyph") / "pages" / name).read_text(encoding="utf-8")
    return HTMLResponse(text.replace("{{base}}", base).replace("{{version}}", __version__))


def build_app(pool: WorkerPool, base: str, rate: int = 600):
    """The ASGI application."""
    server = build_server(pool, base)
    app = server.streamable_http_app(
        stateless_http=True,
        json_response=True,
        max_request_body_size=2 * MAX_TEXT,
        # The check guards servers on localhost against web pages; this one is
        # public, has no accounts, and answers everyone alike.
        transport_security=TransportSecuritySettings(enable_dns_rebinding_protection=False),
    )
    app.add_middleware(RateLimit, rate=rate)
    return app


def main() -> None:
    import uvicorn

    port = int(os.environ.get("PORT", "8080"))
    base = os.environ.get("CHEMGLYPH_PUBLIC_URL", f"http://localhost:{port}").rstrip("/")
    pool = WorkerPool(
        size=int(os.environ.get("CHEMGLYPH_WORKERS", "2")),
        timeout=float(os.environ.get("CHEMGLYPH_TIMEOUT", "20")),
        setup=_warm_up,
    )
    app = build_app(pool, base, int(os.environ.get("CHEMGLYPH_RATE", "600")))
    try:
        # No access log: the links in it would hold what people drew.
        uvicorn.run(app, host="0.0.0.0", port=port, access_log=False, log_level="warning")
    finally:
        pool.close()


if __name__ == "__main__":
    main()
