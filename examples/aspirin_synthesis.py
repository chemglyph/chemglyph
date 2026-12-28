"""Aspirin from phenol: Kolbe-Schmitt carboxylation, then acetylation.

Run from the repository root::

    python examples/aspirin_synthesis.py

Writes ``examples/aspirin_synthesis.svg``.
"""

from __future__ import annotations

from pathlib import Path

import chemglyph

SPEC = {
    "steps": [
        {
            "reactants": ["Oc1ccccc1"],
            "products": [{"structure": "OC(=O)c1ccccc1O", "number": "1"}],
            "conditions": {"above": "1) NaOH, CO2, 125 °C, 100 atm", "below": "2) H3O+"},
        },
        {
            "reactants": ["OC(=O)c1ccccc1O"],
            "products": [{"structure": "CC(=O)Oc1ccccc1C(=O)O", "number": "2"}],
            "conditions": {"above": "Ac2O", "below": "H2SO4 (cat.)"},
        },
    ],
    "style": "acs1996",
}


def main() -> None:
    svg = chemglyph.render_reaction(SPEC)
    output = Path(__file__).with_suffix(".svg")
    output.write_text(svg)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
