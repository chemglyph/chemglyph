"""Built-in table of compound names, read offline.

``data/names.tsv.gz`` holds about 110,000 English and Chinese names of 30,000
compounds. It is built by ``scripts/make_name_table.py`` from Wikidata (CC0)
and, for a short list of common names, PubChem (US government data). Each
line is a record (``Q18216`` or ``CID5793``), a SMILES, and the names.
"""

from __future__ import annotations

import gzip
import re
import unicodedata
from functools import lru_cache
from importlib import resources


def normalize(name: str) -> str:
    """The form in which names are compared: case, spaces, dashes, primes."""
    text = unicodedata.normalize("NFKC", name)
    text = re.sub("[‐‑‒–—−]", "-", text)
    text = re.sub("[’‘′`´]", "'", text)
    text = re.sub("[″“”]", '"', text)
    return re.sub(r"\s+", " ", text).strip().casefold()


@lru_cache(maxsize=1)
def _table() -> dict[str, tuple[str, str]]:
    packed = (resources.files("chemglyph") / "data" / "names.tsv.gz").read_bytes()
    table = {}
    for line in gzip.decompress(packed).decode().splitlines():
        record, smiles, *names = line.split("\t")
        entry = (smiles, record)
        for name in names:
            table[name] = entry
    return table


def lookup(name: str) -> tuple[str, str] | None:
    """The SMILES and the record for a name, or ``None``."""
    return _table().get(normalize(name))
