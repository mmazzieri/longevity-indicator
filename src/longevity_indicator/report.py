"""Plain-text report: every number comes with its interval and its limits."""
from __future__ import annotations

from .causal import effects, worst_grade
from .model import evaluate, life_expectancy
from .clinical_clock import clinical_age
from .phenoage import missing_inputs, phenoage

LIMITS = (
    "Limits: population estimate for people with this profile, not an individual prediction "
    "and not a diagnosis. Intervals cover parameter uncertainty, measurement variability "
    "(assumed) and the share of cardiovascular deaths (+/-25%); they do not cover model "
    "structure error. Each scenario shows the weakest evidence grade along its causal path: "
    "A trials with clinical outcomes, B trials on the mediator or effects used in LIFE-CVD2, "
    "C cohort associations that may overstate the causal effect. See docs/METHOD.md."
)


def build_report(person, scenarios=(), n_draws: int = 2000, seed: int = 1) -> str:
    lines = []
    w = lines.append
    age_now, exp_now = evaluate(person, n_draws=n_draws, seed=seed)
    ref_exp = life_expectancy(person.age, lambda x: 1.0, person.sex)
    w("Longevity indicator (research version)")
    w("")
    who = "man" if person.sex == "M" else "woman"
    w(f"Age: {person.age:.1f} years. Reference: average Italian {who}, ISTAT life table 2021.")
    w(f"Mortality-equivalent age: {age_now.point:.1f} years (80% interval {age_now.low:.1f}-{age_now.high:.1f}), "
      f"{age_now.point - person.age:+.1f} years from chronological age.")
    w(f"Residual life expectancy: {exp_now.point:.1f} years (80% interval {exp_now.low:.1f}-{exp_now.high:.1f}); "
      f"reference {who} of the same age: {ref_exp:.1f}.")
    pheno = phenoage(person.labs, person.age)
    if pheno is None:
        w(f"PhenoAge: not computed, missing {', '.join(missing_inputs(person.labs))} (values are never imputed). "
          "The non-cardiovascular share of the hazard is adjusted only for blood pressure, lipids and smoking.")
    else:
        w(f"PhenoAge: {pheno:.1f} years ({pheno - person.age:+.1f}).")
        own = clinical_age(person.labs, person.age)
        w(f"Cross-check, clinical clock refitted on NHANES 1999-2010: {own:.1f} years ({own - person.age:+.1f}).")
    if person.bmi is not None or person.waist_cm is not None:
        parts = []
        if person.bmi is not None:
            parts.append(f"BMI {person.bmi:.1f}")
        if person.waist_cm is not None:
            parts.append(f"waist {person.waist_cm:.0f} cm")
        w(f"Body size: {', '.join(parts)}. Not in the hazard model as a status variable (only weight loss "
          "acts, through blood pressure and LDL-C), so excess adiposity is not penalised.")
    for warning in person.warnings:
        w(f"Warning: {warning}.")
    if scenarios:
        w("")
        w("Scenarios: equivalent age in 5 years and residual life expectancy from today (80% intervals); "
          "the gain is the change in median residual life expectancy against no change")
        base_age, base_exp = evaluate(person, horizon=5, n_draws=n_draws, seed=seed)
        w(f"- unchanged: {base_age.median:.1f} ({base_age.low:.1f}-{base_age.high:.1f}); "
          f"{base_exp.median:.1f} ({base_exp.low:.1f}-{base_exp.high:.1f})")
        for name, strategy in scenarios:
            grade = worst_grade(effects(strategy, person).grades)
            a, e = evaluate(person, strategy, horizon=5, n_draws=n_draws, seed=seed)
            w(f"- {name} [grade {grade}]: {a.median:.1f} ({a.low:.1f}-{a.high:.1f}); "
              f"{e.median:.1f} ({e.low:.1f}-{e.high:.1f}); median gain {e.median - base_exp.median:+.1f} years")
    w("")
    w(LIMITS)
    return "\n".join(lines) + "\n"
