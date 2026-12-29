# Mechanisms

`chemglyph.render_mechanism(spec, fmt)` draws a mechanism step by step, with
curved arrows between any atoms and bonds, as SVG, PNG, PDF, or CDXML. It also
follows the arrows electron by electron and says whether they give the next
step.

```json
{
  "frames": [
    {
      "species": ["[OH-:1]", "[CH3:2][Br:3]"],
      "arrows": [{"from": 1, "to": 2}, {"from": [2, 3], "to": 3}]
    },
    {"species": ["CO", "[Br-]"]}
  ],
  "style": "acs1996"
}
```

## Frames

One object per stage, joined by reaction arrows:

- `species` (required): the structures. Each entry is a SMILES, or an object
  with `structure` or `text`, and optionally `number` and `name`, as in a
  [reaction scheme](reaction_schema.md).
- `arrows`: the curved arrows of this step.
- `arrow`: the arrow to the next frame: `forward` (default), `equilibrium`,
  `resonance`, or `retro`, with `conditions` `above` and `below`.
- `label`: text below the frame. `brackets`: square brackets around it;
  `superscript` writes a mark such as `‡` beside them.

## Curved arrows

Atoms are addressed by the atom-map numbers in the SMILES (`[OH-:1]`). The
numbers are handles and are not drawn; each may occur once in a frame, and
frames are numbered independently. A hydrogen that takes part is written out
with a number: `[H:2][O:1]C`.

- `from`: an atom number, for a lone pair or an unpaired electron, or a pair
  `[2, 3]`, for the electrons of a bond.
- `to`: an atom number, or a pair for a bond, which may be there already (a
  double bond forms) or not yet (a new bond).
- `electrons`: 2 (default), or 1 for a fishhook.

| Step | Arrow |
|---|---|
| a nucleophile attacks carbon | `{"from": 1, "to": 2}` |
| a leaving group takes the electrons of its bond | `{"from": [2, 3], "to": 3}` |
| a lone pair forms a double bond | `{"from": 3, "to": [2, 3]}` |
| a double bond picks up a proton | `{"from": [1, 2], "to": 3}` |
| one bond of a cycloaddition | `{"from": [3, 4], "to": [4, 5]}` |
| homolysis | two fishhooks from the bond, one to each atom |

The lone pair or electron an arrow starts from is drawn; `"lone_pairs": false`
at the top level leaves lone pairs out. Arrows are routed around labels, bonds,
and each other.

## Layout

Reacting atoms face each other, leaving groups point away, eliminations are
drawn anti, cyclic steps (cycloadditions, sigmatropic shifts) are laid out as
the ring they go through, and a skeleton keeps its orientation from frame to
frame. Structures given as molblocks with coordinates are left as they are.
`style` and `layout.max_width_pt` work as in schemes; a frame is never split.

## What the check says

`result.report["steps"]` has one entry per frame, with `gives`, the products of
the arrows:

- `agrees`: the next frame shows what the arrows give. `detail` lists products
  that are left out and structures that are new.
- `differs`: it shows something else. `detail` says what the arrows give.
- `impossible`: the arrows break the count, for example five bonds to carbon,
  an arrow from an atom without a lone pair, or a single fishhook.
- `unchecked`: a metal takes part, which the count does not cover.
- `no arrows`, and `last` for the last frame.

`differs` and `impossible` are also warnings. The figure is drawn as asked in
any case. The check follows electrons only: it does not know whether a step is
fast, likely, or observed, and it does not compare stereochemistry.

An arrow from a bond to an atom does not say which end of the bond makes the
new one. If either end gives the next frame, the step agrees; if the next
frame is not given, both are possible.

## Not covered

Partial charges, partial (dotted) bonds of transition states, abbreviations
inside mechanisms, and one pair of brackets around several resonance forms.
