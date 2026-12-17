"""Phenotypic age (Levine et al., Aging 2018, doi:10.18632/aging.101414).

Published constants as implemented in the BioAge R package. Note: a patent
application on phenotypic age is pending in the United States (NIH, US 2020/0347461 A1);
check its status before any commercial use.
"""
from __future__ import annotations

import math

PHENOAGE_INPUTS = ("albumin_g_dl", "creatinine_mg_dl", "glucose_mg_dl", "crp_mg_l", "lymphocyte_pct",
                   "mcv_fl", "rdw_pct", "alkaline_phosphatase_u_l", "white_cells_per_mm3")


def missing_inputs(labs: dict) -> list:
    return [k for k in PHENOAGE_INPUTS if labs.get(k) is None]


def phenoage(labs: dict, age: float) -> float | None:
    """Return phenotypic age in years, or None if any input is missing (never imputed)."""
    if missing_inputs(labs):
        return None
    albumin_g_l = labs["albumin_g_dl"] * 10
    creatinine_umol_l = labs["creatinine_mg_dl"] * 88.4
    glucose_mmol_l = labs["glucose_mg_dl"] / 18.016
    ln_crp_mg_dl = math.log(labs["crp_mg_l"] / 10)
    wbc_1e3_ul = labs["white_cells_per_mm3"] / 1000
    xb = (-19.90667 - 0.03359355 * albumin_g_l + 0.009506491 * creatinine_umol_l
          + 0.1953192 * glucose_mmol_l + 0.09536762 * ln_crp_mg_dl
          - 0.01199984 * labs["lymphocyte_pct"] + 0.02676401 * labs["mcv_fl"]
          + 0.3306156 * labs["rdw_pct"] + 0.001868778 * labs["alkaline_phosphatase_u_l"]
          + 0.05542406 * wbc_1e3_ul + 0.08035356 * age)
    mortality = 1 - math.exp(-1.51714 * math.exp(xb) / 0.007692696)
    return math.log(-0.0055305 * math.log(1 - mortality)) / 0.09165 + 141.50225
