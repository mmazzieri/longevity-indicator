"""Own clinical clock refitted on public NHANES data (calibration/nhanes_clock.py).

Same nine biomarkers and construction as PhenoAge, coefficients re-estimated on
NHANES 1999-2006 (n = 17045, 4068 deaths) with public-use linked
mortality to 31/12/2019; validated on NHANES 2007-2010 (n = 10921, 1666 deaths).
Test-set 10-year C-index: this clock 0.860, PhenoAge 0.860,
age alone 0.838. Correlation with PhenoAge on the test set 0.97.
It is a cross-check of PhenoAge built only from public data and published methods; the
indicator keeps using PhenoAge, whose mortality hazard ratio per year is the published one.
"""
from __future__ import annotations

import math

from .phenoage import missing_inputs

COEF = {
    "intercept": -15.81875916855757,
    "gamma": 0.008643181731864326,
    "albumin_g_l": -0.04130126344367266,
    "creatinine_umol_l": 0.0019039326948268865,
    "glucose_mmol_l": 0.04195526646846887,
    "ln_crp_mg_dl": 0.039413533932542134,
    "lymphocyte_pct": -0.012242639461701356,
    "mcv_fl": 0.03504313055655425,
    "rdw_pct": 0.12170308027688172,
    "alp_u_l": 0.0038394236653097815,
    "wbc_1e3_ul": 0.03004114877448346,
    "age": 0.08263000540355775
}
AGE_MODEL = {
    "intercept": -12.54360361003943,
    "gamma": 0.007804248395455284,
    "age": 0.0882347718946319
}


def clinical_age(labs: dict, age: float) -> float | None:
    """Return the clock age in years, or None if any input is missing (never imputed)."""
    if missing_inputs(labs):
        return None
    x = {
        "albumin_g_l": labs["albumin_g_dl"] * 10,
        "creatinine_umol_l": labs["creatinine_mg_dl"] * 88.4,
        "glucose_mmol_l": labs["glucose_mg_dl"] / 18.016,
        "ln_crp_mg_dl": math.log(labs["crp_mg_l"] / 10),
        "lymphocyte_pct": labs["lymphocyte_pct"],
        "mcv_fl": labs["mcv_fl"],
        "rdw_pct": labs["rdw_pct"],
        "alp_u_l": labs["alkaline_phosphatase_u_l"],
        "wbc_1e3_ul": labs["white_cells_per_mm3"] / 1000,
        "age": age,
    }
    xb = COEF["intercept"] + sum(COEF[k] * v for k, v in x.items())
    g = COEF["gamma"]
    cum = math.exp(xb) * (math.exp(120 * g) - 1) / g          # 10-year cumulative hazard
    ga = AGE_MODEL["gamma"]
    return (math.log(cum * ga / (math.exp(120 * ga) - 1)) - AGE_MODEL["intercept"]) / AGE_MODEL["age"]
