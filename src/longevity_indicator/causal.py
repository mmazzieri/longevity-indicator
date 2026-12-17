"""Strategy -> mediator -> hazard.

A strategy (statin, blood-pressure drug, weight loss, diet, fitness, quitting smoking)
changes mediators or acts through a total effect. The hazard model then applies the
trial-based effect of each mediator change. Intervening on the node, not adding up
hazard ratios, avoids counting the same benefit twice.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from . import params as P

MG_DL_PER_MMOL = 38.67
GRADE_ORDER = "ABCD"


@dataclass
class Effects:
    delta_ldl_mmol: float = 0.0
    delta_sbp_mmhg: float = 0.0
    total: dict = field(default_factory=dict)   # key of P.TOTAL_EFFECTS -> dose
    grades: set = field(default_factory=set)


def _draw(rng, point, sd):
    return point if rng is None else rng.gauss(point, sd)


def validate_strategy(strategy: dict, person) -> None:
    unknown = [k for k in strategy if k not in P.STRATEGY_KEYS]
    if unknown:
        raise ValueError(f"unknown strategy keys {unknown}; known: {', '.join(P.STRATEGY_KEYS)}")
    statin = strategy.get("statin")
    if statin is not None:
        if statin not in P.STATIN_LDL_REDUCTION:
            raise ValueError("statin must be 'moderate' or 'high'")
        if person.ldl_mmol is None:
            raise ValueError("a statin scenario needs ldl_cholesterol_mg_dl or triglycerides_mg_dl in the input")
    for key, lo, hi in (("antihypertensive_sbp_mmhg", 0, 40), ("weight_loss_kg", 0, 40),
                        ("mediterranean_diet", 0, 1), ("fitness_met", 0, 5)):
        value = strategy.get(key)
        if value is not None and not (isinstance(value, (int, float)) and lo <= value <= hi):
            raise ValueError(f"{key} must be a number between {lo} and {hi}")
    if strategy.get("quit_smoking") and not person.smoker:
        raise ValueError("quit_smoking applies only to current smokers")


def effects(strategy: dict, person, rng=None) -> Effects:
    validate_strategy(strategy, person)
    out = Effects()
    statin = strategy.get("statin")
    if statin:
        frac = min(0.8, max(0.0, _draw(rng, *P.STATIN_LDL_REDUCTION[statin])))
        out.delta_ldl_mmol -= frac * person.ldl_mmol
        out.grades.add(P.STATIN_GRADE)
    drop = strategy.get("antihypertensive_sbp_mmhg")
    if drop:
        out.delta_sbp_mmhg -= drop
        out.grades.add(P.ANTIHYPERTENSIVE_GRADE)
    kg = strategy.get("weight_loss_kg")
    if kg:
        point, lo, hi = P.WEIGHT_LOSS_SBP_PER_KG
        per_kg = _draw(rng, point, (hi - lo) / 3.92)
        out.delta_sbp_mmhg += per_kg * kg
        out.delta_ldl_mmol += _draw(rng, *P.WEIGHT_LOSS_LDL_PER_KG_MG_DL) * kg / MG_DL_PER_MMOL
        out.grades.add(P.WEIGHT_LOSS_GRADE)
    for key in ("mediterranean_diet", "fitness_met"):
        if strategy.get(key):
            out.total[key] = float(strategy[key])
            out.grades.add(P.TOTAL_EFFECTS[key]["grade"])
    if strategy.get("quit_smoking"):
        out.total["quit_smoking_cvd"] = 1.0
        out.total["quit_smoking_non_cvd"] = 1.0
        out.grades.add("B")
    return out


def worst_grade(grades) -> str:
    return max(grades, key=GRADE_ORDER.index) if grades else "-"
