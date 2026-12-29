# Names and structures over HTTP

The hosted server answers two questions in JSON. There is no key and no
account. AI apps should use the MCP server at `/mcp` instead, which has the
same lookup and draws as well.

## What structure does a name stand for?

```bash
curl "https://chemglyph.fly.dev/api/name?name=geosmin"
curl -G "https://chemglyph.fly.dev/api/name" --data-urlencode "name=香豆素"
```

```json
{
 "name": "geosmin",
 "smiles": "C[C@H]1CCC[C@@]2(C)CCCC[C@]12O",
 "inchikey": "JLPUXFOGCDVKGO-TUAOUCFPSA-N",
 "formula": "C12H22O",
 "source": "the built-in name table (Wikidata Q420233)"
}
```

A name that is not known gives status 404 and an `error`.

## Is this structure the one that the name stands for?

```bash
curl -G "https://chemglyph.fly.dev/api/check" \
  --data-urlencode "name=(-)-menthol" \
  --data-urlencode "structure=C[C@@H]1CC[C@@H]([C@H](C1)O)C(C)C"
```

`structure` is a SMILES or an InChI. Encode it: SMILES use `+`, `#`, and `=`,
which mean something else in an address.

| Field | |
|---|---|
| `match` | `true`, `false`, or `null` if it could not be decided |
| `status` | `match`; `mismatch`: another compound; `stereo_differs`: the same connectivity with another configuration or charge state; `stereo_unchecked`: the name leaves a stereocentre open; `unchecked`: the name is not known |
| `detail` | the same in a sentence |
| `given`, `named` | SMILES, InChIKey, and formula of the two structures; `named` also says where the name was found |

The example gives `"match": false` and `"status": "stereo_differs"`: it is the
mirror image, (+)-menthol. A structure that cannot be read gives status 422.

## What it knows

A table of 110,000 names for 30,000 compounds, about half of which have a
Chinese name, and any systematic English name that
[OPSIN](https://opsin.ch.cam.ac.uk/) reads. The table comes from Wikidata and
a short PubChem list. It is small next to PubChem: a name that is not found
here may well exist. CAS numbers are not looked up.

## Limits

600 requests a minute from one address, names up to 1,000 characters, and
structures up to about 300 atoms. The server sleeps when nobody uses it, so
the first request can take a few seconds. It is one small machine without a
guarantee; for many names, or for confidential structures, run the same
functions yourself:

```python
import chemglyph

chemglyph.resolve_name("香豆素").smiles
chemglyph.check_name("CCO", "ethanol")["match"]
```

`check_name` needs a ChemGlyph release after 0.4.0. Names and structures are
not stored ([privacy](https://chemglyph.fly.dev/privacy)).
