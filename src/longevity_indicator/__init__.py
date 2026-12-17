"""Research implementation of a mortality-equivalent age with intervention scenarios.

Intended for research, teaching and reproduction of published models; not for
decisions about individual persons. See README.md and docs/METHOD.md.
"""
from .model import equivalent_age, evaluate, h_ref, life_expectancy, relative_risk
from .phenoage import phenoage
from .validation import InputError, parse_person

__version__ = "0.3.0"
__all__ = ["equivalent_age", "evaluate", "h_ref", "life_expectancy", "relative_risk",
           "phenoage", "InputError", "parse_person", "__version__"]
