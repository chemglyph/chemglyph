# ChemGlyph

Publication-quality chemical structure and reaction rendering for AI agents.
ChemGlyph is the KaTeX of chemistry: a rendering layer, a validation layer,
and an MCP interface on top of [RDKit](https://www.rdkit.org).

[![CI](https://github.com/chemglyph/chemglyph/actions/workflows/ci.yml/badge.svg)](https://github.com/chemglyph/chemglyph/actions/workflows/ci.yml)

## Install

```bash
pip install chemglyph
```

## Render a molecule

```python
import chemglyph

result = chemglyph.render_molecule("c1ccccc1")  # benzene
open("benzene.svg", "w").write(result.data)
```

`render_molecule` takes SMILES, InChI, or molblock and returns SVG (or PNG)
plus `canonical_smiles`, `mol_formula`, `mol_weight`, and `warnings`.

## Styles

Three styles, same molecules (benzoic acid, caffeine, (S)-ibuprofen):

![ChemGlyph style gallery](https://raw.githubusercontent.com/chemglyph/chemglyph/main/docs/images/gallery_3x3.png)

```python
chemglyph.render_molecule(smiles)  # screen: coloured O, N, S, Cl for screens and chat
chemglyph.render_molecule(smiles, style="acs1996")  # black, ACS journal sizes
chemglyph.render_molecule(smiles, style="textbook")  # heavier lines for teaching
```

Every style draws at one physical scale. `acs1996` follows the ACS Document
1996 settings: 14.4 pt bonds, 0.6 pt lines, 10 pt labels, and bond ends that
stop 1.6 pt from each label. Two structures drawn with the same style have
the same bond length and label size, so they line up in a paper. `screen`
keeps that geometry and colours O, N, S, and Cl (classic CPK); `textbook`
uses 0.8 pt lines and 12 pt labels.

The SVG size is given in points and the background is transparent unless
`transparent=False`. `fmt="png"` takes a `dpi`, `fmt="pdf"` gives a vector
PDF for LaTeX, `fmt="cdxml"` a file that ChemDraw opens as an editable
structure with the same settings, and `fmt="mol"` a molfile with the drawn
coordinates for other editors.

```python
result = chemglyph.render_molecule("CC(=O)Oc1ccccc1C(=O)O", style="acs1996")
result.report  # {'bond_length_pt': [14.4, 14.4], 'label_clearance_pt': 1.6, ...}
png = chemglyph.render_molecule(smiles, style="acs1996", fmt="png", dpi=600)
```

The style names from 0.1 (`acs`, `modern`, `textbook-cn`) still work, map to
`acs1996`, `screen`, and `textbook`, and give a deprecation warning; they go
in 1.0.

These numbers are measured in the rendered output by the test suite
(`tests/test_profiles.py`).

### Compound numbers

```python
chemglyph.render_molecule(smiles, style="acs1996", number="12a")
```

The number is set in bold at the label size, centred half a bond length
under the structure, as in ACS journals. It is also stored with the
embedded structure (the molfile title line), so a figure still says which
compound it shows when it is read back.

### Abbreviations

```python
chemglyph.render_molecule(smiles, abbreviate=True)  # Boc, Ts, TBS, OAc, NHBoc, ...
chemglyph.render_molecule(smiles, abbreviate=["Ph", "t-Bu", "CO2Me"])
```

`abbreviate=True` draws protecting and activating groups as labels, with
the spellings of the J. Org. Chem. list of standard abbreviations. Acyl,
carbamate, and benzyl groups are abbreviated only on heteroatoms, so a
benzyl side chain stays a CH2 and a ring; silyl and sulfonyl groups also on
carbon. A group on a terminal O or NH joins its label (OTs, BocHN). A label
that would run into another label or a bond is drawn in full instead.

Only the drawing changes. The embedded structure, the identity, and the
name check use every atom, and `fmt="mol"` keeps the abbreviations as SUP
groups, which structure editors show as labels and can expand.

### Checked figures

Figures from these profiles check themselves and carry their structure:

```python
result = chemglyph.render_molecule(smiles, style="acs1996", name="cholesterol")
result.report["verified"]  # bonds and labels drawn, wedges right, structure reads back
result.report["name_check"]["status"]  # match, stereo_differs, mismatch, or unchecked
chemglyph.read_structure(result.data)  # the RDKit molecule embedded in the SVG or PNG
```

A name that belongs to another structure produces a warning, which catches a
wrong SMILES from an AI model before the figure reaches a manuscript. Names
resolve offline through a built-in table or OPSIN, and in PubChem if you
[turn that on](#naming).

## Formulas and equations

```python
result = chemglyph.render_equation("N2 + H2 <=>[Fe][450 °C] NH3", style="acs1996")
result.balance.status  # 'unbalanced'
result.balance.suggestion  # 'N2 + 3 H2 <=>[Fe][450 °C] 2 NH3'
result.text, result.latex  # Unicode, and \ce{...} for LaTeX
chemglyph.render_equation("CaCO3 =[高温] CaO + CO2↑", fmt="pdf")
```

Letters match the atom labels of the structures. An unbalanced equation is
drawn as you wrote it, with a warning and, when atoms and charge determine
them, the coefficients that balance it; `balance=True` writes those in.
Charges, hydrates, states, nuclides, ligands, radicals, and Chinese
conditions are in [docs/equations.md](docs/equations.md).

## Reactions

![Aspirin from phenol in two steps, ACS style](https://raw.githubusercontent.com/chemglyph/chemglyph/main/docs/images/aspirin_route.png)

```python
spec = {
    "steps": [
        {
            "reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"],
            "products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "1"}],
            "conditions": {"above": "H2SO4 (cat.)", "below": "rt, 15 min"},
            "yield": "89%",
        }
    ],
    "style": "acs1996",
}
scheme = chemglyph.render_scheme(spec, "pdf")  # or svg, png, cdxml
scheme.report["steps"][0]["only_in_reactants"]  # 'C2H4O2', the acetic acid left out
```

All structures of a scheme have the same bond length and letter size, and a
skeleton keeps its orientation along a route. Formulas in conditions get
their subscripts. Routes, equilibrium, resonance, and retrosynthetic arrows,
and the layout options are in
[docs/reaction_schema.md](docs/reaction_schema.md).

The aspirin demo writes a two-step route:

```bash
python examples/aspirin_synthesis.py  # writes examples/aspirin_synthesis.svg
```

## Mechanisms

![Base-catalysed aldol addition with curved arrows, ACS style](https://raw.githubusercontent.com/chemglyph/chemglyph/main/docs/images/aldol_mechanism.png)

```python
sn2 = {
    "frames": [
        {
            "species": ["[OH-:1]", "[CH3:2][Br:3]"],
            "arrows": [{"from": 1, "to": 2}, {"from": [2, 3], "to": 3}],
        },
        {"species": ["CO", "[Br-]"]},
    ],
    "style": "acs1996",
}
mechanism = chemglyph.render_mechanism(sn2, "pdf")  # or svg, png, cdxml
mechanism.report["steps"][0]["status"]  # 'agrees'
```

Curved arrows run between any atoms and bonds, addressed by the map numbers in
the SMILES. ChemGlyph follows them electron by electron: if the second arrow
above were missing, it would warn that carbon 2 has ten electrons, and if the
arrows give something other than the next step, it says what they give.
Fishhooks, cyclic steps, and the full format are in
[docs/mechanisms.md](docs/mechanisms.md).

## Validation

`validate_structure` reports parse errors and applies four quick fixes:
unmatched brackets and ring closures (reported, not guessed), kekulization
failures of lowercase aromatic atoms, and nitrogen valence errors via a
formal `[N+]`. Anything else passes RDKit's message through unchanged.

```python
report = chemglyph.validate_structure("c1cccc1")
report.fixes[0].description  # 'lowercase aromatic atoms could not be kekulized...'
report.fixes[0].fixed_smiles  # 'C1CCCC1'
```

## Naming

```python
chemglyph.parse_name("2-acetoxybenzoic acid")  # 'CC(=O)Oc1ccccc1C(=O)O'
```

Common names resolve offline, in English and Chinese, from a built-in table of
110,000 names for 30,000 compounds, compiled from
[Wikidata](https://www.wikidata.org/) (CC0) and checked against the structures
and OPSIN. Any other systematic English name is read by OPSIN
(`pip install 'chemglyph[opsin]'`, plus a Java runtime).

```python
found = chemglyph.resolve_name("(-)-menthol")
found.smiles, found.origin  # the structure, and the record it came from
chemglyph.parse_name("阿司匹林")  # 'CC(=O)Oc1ccccc1C(=O)O'
chemglyph.parse_name("4-乙基-3-硝基苯甲酸", translator=to_english)  # your own function
```

For names that neither knows, PubChem can be asked. That sends the name over
the network, so it is off unless you turn it on, per call (`online=True`) or
with the environment variable `CHEMGLYPH_ONLINE=1` (also for the MCP server).
Only the name is sent, never a structure. PubChem gathers names from many
depositors and some are wrong, so the record is always reported; when a name
belongs to several compounds you get the list, not a guess.

`chemglyph.check_name(structure, name)` compares a structure with a name
without drawing it. The hosted server answers the same questions to any
program, in JSON: see [docs/http_api.md](docs/http_api.md).

## MCP server

**Without an AI app.** Open <https://chemglyph.fly.dev/draw> (中文 / English),
type a name, an equation, or a reaction, and download the figure.

**In the browser, nothing to install.** In Claude, open the connector
directory, search for ChemGlyph, and connect it. Other apps that accept a
remote MCP server use the address `https://chemglyph.fly.dev/mcp`. There is
no account, and nothing you submit is stored ([privacy](https://chemglyph.fly.dev/privacy)). For unpublished
structures, use one of the local versions below.

**Claude Desktop, one click.** Download
`chemglyph.mcpb` from the
[releases page](https://github.com/chemglyph/chemglyph/releases) and open it.
It needs neither Python nor a terminal, and its settings hold the folder for
figures and the PubChem switch. To build it yourself:
`python scripts/build_mcpb.py`.

**DeepSeek Harness.** `dsh plugin --profile web add
"github:chemglyph/chemglyph#path:/integrations/dsh"`, then restart dsh. See
[integrations/dsh](integrations/dsh/README.md), also for a setup that keeps
everything on your computer.

**Any other client.** Run the console script (stdio transport):

<!-- mcp-name: io.github.random-orbit/chemglyph -->

```bash
chemglyph-mcp
```

Claude Desktop registration (macOS:
`~/Library/Application Support/Claude/claude_desktop_config.json`):

```json
{
  "mcpServers": {
    "chemglyph": {
      "command": "chemglyph-mcp"
    }
  }
}
```

| Tool | Use it when | Returns |
|---|---|---|
| `render_molecule` | the user asks to draw one structure from SMILES/InChI/molblock | PNG image plus formula, MW, warnings (SVG source on request) |
| `render_equation` | the user asks for a formula or an equation in text | PNG image, Unicode, LaTeX, and the balance |
| `render_reaction` | the user asks for a reaction or synthesis route | PNG image of the scheme, checks, optional ChemDraw file |
| `render_mechanism` | the user asks for a mechanism with curved arrows | PNG image, whether the arrows give the next step, optional ChemDraw file |
| `validate_structure` | a SMILES may be malformed and you need a repair | validation report JSON |
| `parse_name` | the user gives a name like "caffeine" instead of SMILES | canonical SMILES or an error |

One thing to know about clients. Some MCP clients, LM Studio included, only
pass the text part of a tool result to the model and never display the
attached image. The render tools write their PNG to `~/Downloads/chemglyph/`
and return that path in the text, so you can always open the file yourself.
If a model claims it rendered a figure but nothing shows up, ask it for the
saved path rather than having it redraw the structure by hand.

## Benchmarks

`benchmarks/` holds the fixed 20-molecule blind test and a generator that
writes shuffled, numbered PNG/SVG figures plus `answer_key.json`:

```bash
python benchmarks/generate_blind_test.py --seed 1234
```

The protocol, the A/B deck generator, the runbook, and the scorer are all
in [benchmarks/](benchmarks/); the pass threshold and procedure are in
[benchmarks/RUNBOOK.md](benchmarks/RUNBOOK.md). Anyone can run it and
contribute results.

No blind test against ChemDraw has been run yet, so no comparison is
claimed. Every render is instead checked as it is made (see "Checked
figures"), and `tests/test_corpus.py` renders a 416-structure corpus
on every commit.

## Known limitations

- 10 of the 416 corpus structures have a layout problem that is reported
  with a warning: helicene and fullerene (no planar drawing); BINAP,
  morphine, codeine, paclitaxel, vinblastine, tetrodotoxin (crowded
  polycycles); and the alpha and beta cyclodextrins (labels in crowded
  places). Passing a molfile with your own coordinates avoids them. The
  list is in `tests/test_corpus.py`.
- Full automatic Chinese name-to-structure parsing is not implemented;
  Chinese names resolve through the built-in table plus an optional
  translator hook.

## Roadmap

Work proceeds in phases, and each phase ships as a minor version once its
exit criteria pass. The plan, the standards ChemGlyph follows, and the
quality gates are in [docs/SPEC.md](docs/SPEC.md); release notes are in
[CHANGELOG.md](CHANGELOG.md).

- 0.1.3: fixes and release hygiene.
- 0.2 (released): molecules done right. One fixed physical scale for every
  drawing, style profiles measured against published standards (ACS
  Document 1996 settings first), a verification report with every render,
  automated layout checks, abbreviations, compound numbers, PDF and MOL
  output.
- 0.3 (released): formulas and equations with balance
  checks, reaction schemes on the shared scale, CDXML for ChemDraw, and
  optional PubChem name lookup.
- 0.4 (released): mechanisms with curved arrows, checked by electron count,
  110,000 compound names offline, and a hosted server.
- 0.5: an object API for compounds and figures, visual regression tests, and
  reactions read from RXN files and reaction SMILES.

## Non-goals

No structure editor GUI (Ketcher/ChemDraw competition), no 3D visualization,
no retrosynthesis or property prediction, no database search beyond the
optional name lookup, and no automatic mechanism generation. The full list
is in the project specification.

## Development

```bash
python -m venv .venv
.venv/bin/pip install -e ".[dev]"
.venv/bin/ruff check . && .venv/bin/ruff format . && .venv/bin/pytest
```

Python 3.11+, RDKit 2024.9+, MIT license. All errors derive from
`chemglyph.errors.ChemGlyphError`.
