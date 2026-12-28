"""ChemGlyph: publication-quality chemical structure & reaction rendering for AI agents."""

from .equation import EquationResult, render_equation
from .formula import check_equation, parse_equation, parse_formula
from .metadata import read_structure
from .molecule import RenderResult, render_molecule
from .naming import ResolvedName, parse_name, resolve_name
from .reaction import render_reaction
from .validate import ValidationReport, validate_structure

__version__ = "0.2.0"

__all__ = [
    "check_equation",
    "parse_equation",
    "parse_formula",
    "parse_name",
    "read_structure",
    "render_equation",
    "render_molecule",
    "render_reaction",
    "resolve_name",
    "validate_structure",
    "EquationResult",
    "RenderResult",
    "ResolvedName",
    "ValidationReport",
    "__version__",
]
