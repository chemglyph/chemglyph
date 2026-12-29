"""ChemGlyph: publication-quality chemical structure & reaction rendering for AI agents."""

from .equation import EquationResult, render_equation
from .formula import check_equation, parse_equation, parse_formula
from .mechanism import render_mechanism
from .metadata import read_structure
from .molecule import RenderResult, check_name, render_molecule
from .naming import ResolvedName, parse_name, resolve_name
from .reaction import ReactionResult, render_reaction, render_scheme
from .validate import ValidationReport, validate_structure

__version__ = "0.4.0"

__all__ = [
    "check_equation",
    "check_name",
    "parse_equation",
    "parse_formula",
    "parse_name",
    "read_structure",
    "render_equation",
    "render_mechanism",
    "render_molecule",
    "render_reaction",
    "render_scheme",
    "resolve_name",
    "validate_structure",
    "EquationResult",
    "ReactionResult",
    "RenderResult",
    "ResolvedName",
    "ValidationReport",
    "__version__",
]
