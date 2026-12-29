"""Build src/chemglyph/data/names.tsv.gz, the offline table of compound names.

Names and structures come from Wikidata (CC0), through the QLever and Wikidata
query services; scripts/common_names.tsv adds and overrides a short list. A
name is kept only if

- the structure gives the InChIKey that Wikidata records for the compound;
- it stands for one compound, or is the main name of one and an alias elsewhere;
- it agrees with the structure on elements, salts, and optical signs;
- OPSIN, where it can read the name, finds the same structure. Systematic names
  without stereodescriptors are left to OPSIN, which leaves them open.

Run with ``python scripts/make_name_table.py WORKDIR``; downloads are kept in
WORKDIR. Needs the dev extra, Java, and ``opencc-python-reimplemented``.
"""

from __future__ import annotations

import collections
import gzip
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import warnings
from pathlib import Path

from opencc import OpenCC
from py2opsin import py2opsin
from rdkit import Chem, RDLogger

from chemglyph.name_table import normalize
from chemglyph.naming import has_open_stereo

HERE = Path(__file__).parent
OUTPUT = HERE.parent / "src" / "chemglyph" / "data" / "names.tsv.gz"
AGENT = "ChemGlyph name table (https://github.com/chemglyph/chemglyph)"
LANGUAGES = '("en","mul","zh","zh-hans","zh-cn","zh-hant","zh-tw","zh-hk")'
PREFIXES = (
    "PREFIX wdt: <http://www.wikidata.org/prop/direct/> "
    "PREFIX wd: <http://www.wikidata.org/entity/> "
    "PREFIX wikibase: <http://wikiba.se/ontology#> "
    "PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#> "
    "PREFIX skos: <http://www.w3.org/2004/02/skos/core#> "
)
# Compounds with an InChIKey and an article in at least one Wikipedia.
ITEMS = "?c wdt:P235 ?key . ?c wikibase:sitelinks ?links . FILTER(?links > 0) "
CJK = re.compile("[\u3400-\u9fff]")
SIGNED = re.compile(r"\((\+|-)\)-|(d|l)-")
RACEMIC = re.compile(r"\(?(±|\+/-|\+-|dl|d,l|rac)\)?-|racemic|外消旋")
SALT = re.compile(
    r"\b(hydrate|monohydrate|dihydrate|hemihydrate|acetate salt|maleate|tartrate|mesylate"
    r"|besylate|tosylate)\b|水合物"
)
ELEMENTS = {
    "Na": "sodium|钠",
    "K": "potassium|钾",
    "Ca": "calcium|钙",
    "Mg": "magnesium|镁",
    "Li": "lithium|锂",
    "Ag": "silver|银",
    "Zn": "zinc|锌",
    "S": "sulfate|sulphate|硫酸",
    "P": "phosphate|磷酸",
    "Cl": "hydrochloride|chlor|氯|盐酸",
    "Br": "brom|溴",
    "F": "fluor|氟",
    "I": "iod(?!op)|碘",
}
NOT_ELEMENTS = re.compile(
    "fluoren|fluoresc|chlorin\\b|fluoran|chlorog|chloroph|bromel|theobrom|荧|叶绿|绿原"
)
to_simplified = OpenCC("t2s").convert


def ask(service: str, query: str) -> list[dict[str, dict[str, str]]]:
    data = urllib.parse.urlencode({"query": PREFIXES + query}).encode()
    headers = {"User-Agent": AGENT, "Accept": "application/sparql-results+json"}
    for attempt in range(8):
        try:
            with urllib.request.urlopen(
                urllib.request.Request(service, data, headers), timeout=180
            ) as answer:
                # An answer cut short by a server timeout is not valid JSON.
                return json.load(answer)["results"]["bindings"]
        except (OSError, ValueError):
            time.sleep(5 * (attempt + 1))
    raise SystemExit(f"no answer from {service}")


def download(folder: Path) -> tuple[list, list]:
    file = folder / "wikidata.json"
    if file.exists():
        return json.loads(file.read_text())
    qlever = "https://qlever.dev/api/wikidata"
    rows = ask(
        qlever,
        f"SELECT ?c ?links ?key ?iso ?flat WHERE {{ {ITEMS} "
        "OPTIONAL { ?c wdt:P2017 ?iso } OPTIONAL { ?c wdt:P233 ?flat } }",
    )
    structures = [
        [row["c"]["value"].rsplit("/", 1)[1], int(row["links"]["value"]), row["key"]["value"]]
        + [row[key]["value"] if key in row else "" for key in ("iso", "flat")]
        for row in rows
    ]
    names = []
    items = sorted({row[0] for row in structures})
    for start in range(0, len(items), 400):
        chosen = " ".join(f"wd:{item}" for item in items[start : start + 400])
        for predicate, main in (("rdfs:label", True), ("skos:altLabel", False)):
            for row in ask(
                "https://query.wikidata.org/sparql",
                f"SELECT ?c ?name WHERE {{ VALUES ?c {{ {chosen} }} ?c {predicate} ?name . "
                f"FILTER(LANG(?name) IN {LANGUAGES}) }}",
            ):
                names.append([row["c"]["value"].rsplit("/", 1)[1], row["name"]["value"], main])
    file.write_text(json.dumps([structures, names], ensure_ascii=False))
    return structures, names


class Compound:
    def __init__(self, smiles: str, key: str, links: int) -> None:
        mol = Chem.MolFromSmiles(smiles)
        self.smiles, self.key, self.links = smiles, key, links
        self.open = has_open_stereo(mol)
        self.stereo = "@" in smiles or "/" in smiles
        self.elements = {atom.GetSymbol() for atom in mol.GetAtoms()}
        self.salt = "." in smiles


def compounds(structures: list) -> tuple[dict[str, Compound], dict[str, int]]:
    rows = collections.defaultdict(list)
    for item, links, key, isomeric, flat in structures:
        rows[item].append((links, key, isomeric, flat))
    found = {}
    for item, records in rows.items():
        if len({record[1] for record in records}) != 1:
            continue
        links, key = records[0][:2]
        for smiles in [r[2] for r in records] + [r[3] for r in records]:
            mol = Chem.MolFromSmiles(smiles) if smiles else None
            if mol is None or not mol.GetNumAtoms() or mol.GetNumHeavyAtoms() > 150:
                continue
            if Chem.MolToInchiKey(mol) == key:
                canonical = Chem.MolToSmiles(mol)
                if Chem.MolFromSmiles(canonical) is not None:
                    found[item] = Compound(canonical, key, links)
                break
    return found, {item: records[0][0] for item, records in rows.items()}


def usable(name: str, written: str, compound: Compound, main: bool) -> bool:
    if (len(name) < 3 and not CJK.search(name)) or len(name) > 200:
        return False
    if re.fullmatch(r"[\d\W]+", name):  # includes registry numbers
        return False
    if written.startswith(("InChI", "1S/")) or re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", written):
        return False
    if (
        re.fullmatch(r"(?:[A-Z][a-z]?[\d₀-₉]*|[()\[\]·.+⁺⁻²³⁴\d])+", written)
        and re.search(r"[\d₀-₉]", written)
        and re.search("[CHONSPF]", written)
    ):
        return False  # a formula
    if not main:
        for element, pattern in ELEMENTS.items():
            if element not in compound.elements and re.search(pattern, name):
                if not NOT_ELEMENTS.search(name):
                    return False
        if SALT.search(name) and not compound.salt:
            return False
    if SIGNED.match(name) and (compound.open or not compound.stereo):
        return False
    return not (RACEMIC.search(name) and compound.stereo and not compound.open)


def assign(names: list, found: dict[str, Compound], links: dict[str, int]) -> dict[str, str]:
    candidates = collections.defaultdict(dict)
    unusable = collections.defaultdict(dict)
    of_item = collections.defaultdict(set)
    for item, written, main in names:
        name = normalize(written)
        if not name:
            continue
        forms = {name, to_simplified(name)} if CJK.search(name) else {name}
        if item not in found:
            for form in forms:
                unusable[form][item] = unusable[form].get(item, False) or main
        elif usable(name, written, found[item], main):
            of_item[item].add(name)
            for form in forms:
                candidates[form][item] = candidates[form].get(item, False) or main
    for item, own in of_item.items():  # both hands of a compound on one record
        for name in own:
            for plus, minus in (("(+)-", "(-)-"), ("d-", "l-"), ("(r)-", "(s)-")):
                other = minus + name.removeprefix(plus)
                if name.startswith(plus) and other in own:
                    candidates[name].pop(item, None)
                    candidates[other].pop(item, None)
    chosen = {}
    for name, items in candidates.items():
        if not items:
            continue
        best = max(items, key=lambda item: links[item])
        if any(
            links[item] * 3 >= links[best] and (main or not items[best])
            for item, main in unusable[name].items()
        ):
            continue
        if len({found[item].key for item in items}) > 1:
            mains = [item for item, main in items.items() if main]
            if len({found[item].key for item in mains}) != 1:
                continue
            famous = links[best]
            best = max(mains, key=lambda item: links[item])
            if famous > 5 * links[best]:
                continue
        chosen[name] = best
    return chosen


def agree_with_opsin(chosen: dict[str, str], found: dict[str, Compound], folder: Path) -> None:
    english = [n for n in chosen if not re.search("[^\x00-\x7f\u0370-\u03ff]", n)]
    warnings.simplefilter("ignore")
    for start in range(0, len(english), 5000):
        batch = english[start : start + 5000]
        for name, smiles in zip(
            batch, py2opsin(batch, tmp_fpath=str(folder / "opsin.txt")), strict=True
        ):
            mol = Chem.MolFromSmiles(smiles) if smiles else None
            if mol is None:
                continue
            key, compound = Chem.MolToInchiKey(mol), found[chosen[name]]
            if key == compound.key:
                continue
            # A trivial or signed name says more than OPSIN reads from it.
            says_more = not re.search(r"\d", name) or re.match(r"\(?[+-]\)?-", name)
            same = key[:14] == compound.key[:14] and key[-1] == compound.key[-1]
            if not (same and has_open_stereo(mol) and says_more):
                del chosen[name]


def main() -> None:
    folder = Path(sys.argv[1])
    folder.mkdir(parents=True, exist_ok=True)
    RDLogger.DisableLog("rdApp.*")
    structures, names = download(folder)
    found, links = compounds(structures)
    chosen = assign(names, found, links)
    agree_with_opsin(chosen, found, folder)
    table = {name: (item, found[item].smiles) for name, item in chosen.items()}
    for line in (HERE / "common_names.tsv").read_text(encoding="utf-8").splitlines():
        if not line.startswith("#"):
            record, smiles, *own = line.split("\t")
            table.update((normalize(name), (record, smiles)) for name in own)
    entries = collections.defaultdict(list)
    for name, entry in table.items():
        entries[entry].append(name)
    ordered = sorted(
        entries.items(), key=lambda e: (e[0][0][0], int(re.sub(r"\D", "", e[0][0])), e[0][1])
    )
    text = "".join("\t".join([*entry, *sorted(own)]) + "\n" for entry, own in ordered)
    packed = io.BytesIO()
    with gzip.GzipFile(filename="", fileobj=packed, mode="wb", mtime=0) as file:
        file.write(text.encode())
    OUTPUT.write_bytes(packed.getvalue())
    print(f"{len(table)} names, {len(entries)} structures, {len(packed.getvalue())} bytes")


if __name__ == "__main__":
    main()
