# ChemGlyph

The tools are named `mcp__chemglyph__<tool>`.

| Figure | Tool |
|---|---|
| one molecule | `render_molecule` |
| a formula or an equation | `render_equation` |
| a reaction or a synthesis route | `render_reaction` |
| a mechanism with curved arrows | `render_mechanism` |
| only the SMILES of a name (English or Chinese) | `parse_name` |

- For papers use `"style": "acs1996"`; for slides `"screen"`; for teaching `"textbook"`.
- When the user names a compound, get its SMILES from `parse_name` instead of writing it from memory, and pass the name to `render_molecule` as `name`, so that the structure is checked against it.
- Read the checks in the answer (`verified`, `name_check`, `balance`, `warnings`). If one fails, correct the input and draw again. Tell the user about anything that is still open.
- Each answer has links for PNG, SVG, PDF, and CDXML (editable in ChemDraw). Give them to the user.
- Structures are sent to the ChemGlyph server, which does not store them. Do not send structures that the user calls confidential; the README of this plugin says how to run everything on the user's own computer.

## Mechanisms

Number the atoms that arrows touch with atom maps, the same number for the same atom.

- `from`: an atom (a lone pair or an unpaired electron) or a bond `[a, b]`.
- `to`: an atom, or a bond `[a, b]` that exists or is being formed.
- A hydrogen that moves needs a number of its own: `[H:2][O:1]C`.
- `"electrons": 1` draws a fishhook for radicals.

Every step needs all of its arrows. SN2 has two, one that makes a bond and one that breaks a bond:

```json
{"frames": [
  {"species": ["[OH-:1]", "[CH3:2][Br:3]"],
   "arrows": [{"from": 1, "to": 2}, {"from": [2, 3], "to": 3}]},
  {"species": ["CO", "[Br-]"]}],
 "style": "acs1996"}
```

The answer has a status for each frame. `agrees`: the arrows give the next frame. `differs`: they give something else, which is named. `impossible`: an atom would get too many electrons, usually because an arrow is missing. The check counts electrons; it does not say whether the mechanism is the real one.
