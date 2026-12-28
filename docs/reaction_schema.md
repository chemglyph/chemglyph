# Reaction schemes

`chemglyph.render_scheme(spec, fmt)` draws a reaction or a route as SVG, PNG,
PDF, or CDXML and returns the drawing with its checks and warnings.
`chemglyph.render_reaction(spec)` returns only the SVG.

```json
{
  "steps": [
    {
      "reactants": ["OC(=O)c1ccccc1O", "CC(=O)OC(C)=O"],
      "products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "1"}],
      "conditions": {"above": "H2SO4 (cat.)", "below": "rt, 15 min"},
      "yield": "89%",
      "arrow": "forward"
    }
  ],
  "style": "acs1996"
}
```

## Fields

- `steps` (required): one object per reaction step.
  - `reactants`, `products` (required, non-empty lists). Each entry is a
    structure string, as for `render_molecule`, or an object:
    - `structure`: SMILES, InChI, or molblock; or
    - `text`: a formula or name to set as text, such as `"H2O"`;
    - `number`: compound number, set in bold below;
    - `name`: checked against the structure;
    - `coefficient`: written before it.
  - `conditions`: text `above` and `below` the arrow. Formulas get their
    subscripts (`H2SO4`, `Pd(PPh3)4`); other words stay as written. `\n`
    starts a new line, and long lines break after a comma. Chinese works for
    common conditions.
  - `yield`: the last line below the arrow.
  - `arrow`: `forward` (default), `equilibrium`, `resonance`, or `retro` (the
    open arrow, from the target to its precursors).
- `style`: `screen` (default), `acs1996`, or `textbook`. All structures in a
  scheme share the style's bond length and letter size.
- `abbreviate`: as for `render_molecule`.
- `online`: allow the `name` checks to ask PubChem.
- `layout`:
  - `max_width_pt` (default 504, a two-column journal page; one column is
    240). Rows break after an arrow or a plus sign. The 0.1 option
    `max_width`, in units of 0.36 pt, still works.
  - `align`: `"arrow"` starts the first arrow of every row at the same place.
  - `orient` (default true): keep the skeleton's orientation along the route.
    Structures given as molblocks with coordinates are never turned.

## Routes

A step whose reactants are the products of the step before goes on from them,
so an intermediate is drawn once. Any other step starts a new row.

## Report

- `result.report["verified"]`: every structure passed the checks of
  `render_molecule`.
- `result.report["steps"]`: for each step the reaction SMILES and the atoms
  that are on one side only (`only_in_reactants`, `only_in_products`).
  Schemes leave out reagents and byproducts, so a difference is information,
  not an error; an atom that no reagent explains is worth a second look.

## Output

One SVG in points, with plain paths and no fonts needed. Groups have the
classes `chemglyph-species`, `chemglyph-plus`, and `chemglyph-arrow`; shapes
in them `chemglyph-arrow-forward` (and so on) and `chemglyph-condition`. Each
structure carries its record, as in single figures. In CDXML the steps are
declared as reactions, so ChemDraw knows reactants, products, and conditions.
