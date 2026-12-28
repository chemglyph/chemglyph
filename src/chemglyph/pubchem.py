"""Optional name lookup in PubChem, used only when the caller turns it on.

Only the name is sent, never a structure. PubChem collects names from many
depositors and some point to the wrong compound, so callers report the CID
with every result, and a name that leads to several compounds is an error
rather than a guess.
"""

from __future__ import annotations

import json
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from functools import lru_cache

from .errors import ChemGlyphLookupError, ChemGlyphParseError

URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/property/SMILES,InChIKey,Title/JSON"
TIMEOUT = 15.0
_INTERVAL = 0.25  # PubChem allows five requests a second
_lock = threading.Lock()
_last_request = 0.0


@dataclass(frozen=True)
class Compound:
    """One PubChem record."""

    cid: int
    smiles: str
    inchikey: str
    title: str


@lru_cache(maxsize=512)
def lookup(name: str) -> Compound:
    """The one compound PubChem lists under a name.

    Raises:
        ChemGlyphParseError: PubChem has no such name, or several compounds
            carry it.
        ChemGlyphLookupError: PubChem could not be reached or refused.
    """
    try:
        rows = json.loads(_post(name))["PropertyTable"]["Properties"]
        found = [
            Compound(int(r["CID"]), r["SMILES"], r["InChIKey"], r.get("Title", "")) for r in rows
        ]
    except (ValueError, KeyError, TypeError) as exc:
        raise ChemGlyphLookupError(f"PubChem sent an unexpected answer for {name!r}") from exc
    if not found:
        raise ChemGlyphParseError(f"PubChem has no compound named {name!r}")
    if len({compound.inchikey for compound in found}) > 1:
        listed = "; ".join(f"CID {c.cid} {c.title} {c.smiles}" for c in found[:5])
        more = f"; and {len(found) - 5} more" if len(found) > 5 else ""
        raise ChemGlyphParseError(
            f"PubChem lists {len(found)} compounds under {name!r}, choose one: {listed}{more}"
        )
    return found[0]


def _post(name: str) -> bytes:
    """Send the name in the body: names may hold slashes and other URL characters."""
    from . import __version__

    global _last_request
    request = urllib.request.Request(
        URL,
        data=urllib.parse.urlencode({"name": name}).encode(),
        headers={"User-Agent": f"chemglyph/{__version__} (github.com/chemglyph/chemglyph)"},
    )
    with _lock:
        wait = _last_request + _INTERVAL - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_request = time.monotonic()
    try:
        with urllib.request.urlopen(request, timeout=TIMEOUT) as answer:
            return bytes(answer.read())
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise ChemGlyphParseError(f"PubChem has no compound named {name!r}") from exc
        reason = "is busy or refuses this address" if exc.code == 503 else f"answered {exc.code}"
        raise ChemGlyphLookupError(f"PubChem {reason}; {name!r} was not looked up") from exc
    except OSError as exc:  # URLError, timeouts, TLS and connection errors
        raise ChemGlyphLookupError(f"PubChem could not be reached: {exc}") from exc
