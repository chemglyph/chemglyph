# Formulas and equations

`render_equation(text)` typesets a formula or an equation, and
`check_equation(text)` checks it without drawing. The notation is a subset
of mhchem (the `\ce{...}` of LaTeX, KaTeX, and MathJax) plus what people
type and paste.

| You write | You get |
|---|---|
| `H2SO4`, `H₂SO₄` | H₂SO₄ |
| `SO4^2-`, `SO4^{2-}`, `SO₄²⁻` | SO₄²⁻ |
| `Na+`, `NH4+`, `[Ag(NH3)2]+` | a sign at the end is a charge of one |
| `2 H2O`, `1/2 O2`, `n CH2=CH2` | coefficients |
| `CuSO4.5H2O`, `CuSO4*5H2O`, `CuSO4·5H2O` | CuSO₄·5H₂O |
| `NaCl(aq)`, `H2O(l)` | states: `aq`, `s`, `l`, `g`, `cr`, `am`, `sln` |
| `BaSO4 v`, `BaSO4↓`, `CO2 ^`, `CO2↑` | precipitate and gas |
| `^14C`, `^{235}_{92}U`, `^1_0n` | nuclides and particles |
| `C_nH_{2n+2}`, `Fe_{0.95}O` | any subscript |
| `Fe(III)Cl3`, `Fe^{III}2O3` | oxidation numbers |
| `HO•`, `O2^{.-}` | radicals |
| `CH2=CH2`, `HC#CH`, `CH3-CH3` | bonds |
| `[Co(en)3]^3+`, `Pd2(dba)3` | ligands: acac, bpy, cod, dba, dppe, dppf, dppp, edta, en, ox, phen, pin, py |
| `PhMgBr`, `AcOH`, `TsOH` | groups: Me, Et, Bu, Ph, Ac, Bn, Bz, Cp, Ts, Tf, Ms, Boc; R, X, and M stand for anything |

Arrows: `->`, `<-`, `<=>`, `<->` (resonance), and `=` (the reaction sign of
Chinese textbooks), or the characters → ← ⇌ ↔. Conditions follow directly in
brackets, above and then below: `->[H2SO4 (cat.)][60 °C]`, `=[高温]`.
Formulas in conditions get their subscripts; other words stay as written.

`max_width_pt=240` breaks an equation at the width of a journal column.

## Two readings

Some plain typing is ambiguous, and ChemGlyph says so instead of guessing:

- `Ca2+` is two calcium atoms with one charge. The ion is `Ca^2+`. You get a
  warning.
- `SO42-` has the subscript 42. Sulfate is `SO4^2-`. You get a warning.
- `=` without spaces is a reaction sign in `2H2+O2=2H2O` and a double bond
  in `CH2=CH2`. Next to an arrow or a spaced ` = ` it is always a bond.
- `Ac` and `Ts` are acetyl and tosyl when something is attached to them.

## Balance

Atoms and charge are counted on both sides (mass and charge numbers in
nuclear equations). `report.status` is `balanced`, `unbalanced`, or
`unchecked` when a variable such as *n* is involved.

- If one set of coefficients balances the equation, `report.suggestion` has
  it. The equation itself is changed only with `balance=True`.
- If a substance is missing, on the wrong side, or not needed, the detail
  says which.
- If several independent reactions fit, as for permanganate with hydrogen
  peroxide, there is no suggestion: atoms and charge do not decide it.

A balanced equation conserves atoms and charge. That does not show that the
reaction happens.
