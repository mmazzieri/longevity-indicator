"""Model parameters, each with its source and status.

Status labels: "verified" = checked against the source on 2026-12-17;
"literature" = published value not re-checked on that date;
"assumption" = modelling choice to be replaced by a verified value.
"""

# --- Reference life table ------------------------------------------------------
# ISTAT, life tables of the Italian population 2021, Italy, MALES, q(x) per 1,000,
# ages 40-105 (via the Human Life-Table Database, file ITA000020212021CU1).
# Verified. 2021 still carries COVID-19 excess mortality: replace with the
# latest ISTAT table.
QX_MALES_ITALY_2021 = {
    40: 0.95692, 41: 1.07256, 42: 1.19642, 43: 1.32249, 44: 1.45234,
    45: 1.54439, 46: 1.66219, 47: 1.80972, 48: 1.98003, 49: 2.24427,
    50: 2.51879, 51: 2.80336, 52: 3.12791, 53: 3.42358, 54: 3.79675,
    55: 4.20802, 56: 4.56065, 57: 5.07373, 58: 5.58462, 59: 6.17065,
    60: 6.91908, 61: 7.7343, 62: 8.52387, 63: 9.4957, 64: 10.46052,
    65: 11.44447, 66: 12.57103, 67: 13.89891, 68: 15.43465, 69: 17.05307,
    70: 19.00185, 71: 20.7648, 72: 23.12212, 73: 24.47811, 74: 26.8674,
    75: 29.96527, 76: 34.20647, 77: 38.38012, 78: 44.03623, 79: 48.49112,
    80: 53.69202, 81: 59.30076, 82: 64.581, 83: 72.20352, 84: 81.98744,
    85: 94.48942, 86: 107.63625, 87: 122.49595, 88: 138.29945, 89: 155.2208,
    90: 172.02513, 91: 191.11763, 92: 210.09538, 93: 231.69338, 94: 255.59323,
    95: 282.32657, 96: 304.13315, 97: 326.8304, 98: 349.42455, 99: 373.17253,
    100: 403.80255, 101: 441.01902, 102: 474.7458, 103: 508.91786,
    104: 543.23577, 105: 577.38499,
}
EX_CHECK_MALES_ITALY_2021 = {40: 41.232, 50: 31.777, 60: 22.876, 70: 14.953, 80: 8.401}

# Same source, FEMALES (verified).
QX_FEMALES_ITALY_2021 = {
    40: 0.56158, 41: 0.62991, 42: 0.6977, 43: 0.76408, 44: 0.85781,
    45: 0.92978, 46: 1.03129, 47: 1.13153, 48: 1.2125, 49: 1.34844,
    50: 1.4946, 51: 1.66358, 52: 1.86998, 53: 2.04018, 54: 2.21003,
    55: 2.38639, 56: 2.5413, 57: 2.81197, 58: 3.12454, 59: 3.44823,
    60: 3.80871, 61: 4.20201, 62: 4.61377, 63: 5.05833, 64: 5.52648,
    65: 6.09156, 66: 6.69774, 67: 7.46918, 68: 8.35802, 69: 9.12232,
    70: 10.20176, 71: 11.42894, 72: 12.91547, 73: 13.93632, 74: 15.28901,
    75: 17.13898, 76: 19.70586, 77: 22.40061, 78: 26.24585, 79: 29.50773,
    80: 33.26956, 81: 37.82607, 82: 42.47823, 83: 49.07406, 84: 57.29639,
    85: 66.76971, 86: 77.54623, 87: 88.90758, 88: 102.90244, 89: 117.52973,
    90: 131.82967, 91: 149.46643, 92: 166.96785, 93: 187.14133, 94: 208.68436,
    95: 230.89351, 96: 250.66468, 97: 273.38301, 98: 298.1074, 99: 325.60722,
    100: 355.88208, 101: 388.7535, 102: 420.37212, 103: 452.66613, 104: 485.37231,
    105: 518.21349,
}
EX_CHECK_FEMALES_ITALY_2021 = {40: 45.352, 50: 35.717, 60: 26.434, 70: 17.738, 80: 10.096}

LIFE_TABLES = {"M": QX_MALES_ITALY_2021, "F": QX_FEMALES_ITALY_2021}

# --- Share of deaths from circulatory diseases by age -------------------------------
# ISTAT, causes of death 2023 (both sexes; used for men and women alike, an assumption): <50 years 12%; 50-64 about 18% (ratio of
# standardised rates); 80+ 36%. 65-79: assumption, 28% (consistent with the 28.5%
# overall share among men); the ISTAT 2023 report gives this age band only as a chart.
def cvd_death_share(age: float) -> float:
    if age < 50:
        return 0.12
    if age < 65:
        return 0.18
    if age < 80:
        return 0.28
    return 0.36

# --- Risk-factor effects: LIFE-CVD2 (Hageman et al., Eur J Prev Cardiol 2024, Table 2) --
# Hazard ratio (point, 95% CI low, high) for the main term and for the interaction with
# age (per 5 years from age 60). Verified. Units: SBP per 20 mmHg, total cholesterol per
# 1 mmol/L, HDL per 0.5 mmol/L, current smoking yes/no. The diabetes coefficient is not
# used (the authors advise ignoring it for clinical use).
LIFECVD2_MEN = {
    "cvd": {
        "smoking": ((1.90, 1.83, 1.97), (0.94, 0.92, 0.96)),
        "sbp": ((1.34, 1.31, 1.36), (0.96, 0.96, 0.97)),
        "total_chol": ((1.16, 1.15, 1.18), (0.97, 0.96, 0.98)),
        "hdl": ((0.76, 0.74, 0.78), (1.04, 1.03, 1.06)),
    },
    "non_cvd": {
        "smoking": ((2.22, 2.14, 2.30), (0.93, 0.92, 0.95)),
        "sbp": ((1.08, 1.06, 1.10), (0.96, 0.96, 0.97)),
        "total_chol": ((0.92, 0.90, 0.93), (1.00, 0.99, 1.01)),
        "hdl": ((1.10, 1.08, 1.13), (0.98, 0.97, 0.99)),
    },
}
LIFECVD2_WOMEN = {
    "cvd": {
        "smoking": ((2.27, 2.17, 2.38), (0.90, 0.88, 0.93)),
        "sbp": ((1.40, 1.37, 1.43), (0.95, 0.94, 0.96)),
        "total_chol": ((1.11, 1.09, 1.13), (0.97, 0.96, 0.98)),
        "hdl": ((0.78, 0.76, 0.80), (1.04, 1.03, 1.05)),
    },
    "non_cvd": {
        "smoking": ((2.18, 2.10, 2.27), (0.98, 0.97, 1.00)),
        "sbp": ((1.06, 1.04, 1.08), (0.98, 0.97, 0.99)),
        "total_chol": ((0.95, 0.94, 0.97), (0.98, 0.98, 0.99)),
        "hdl": ((0.95, 0.93, 0.97), (1.01, 1.00, 1.03)),
    },
}
LIFECVD2 = {"M": LIFECVD2_MEN, "F": LIFECVD2_WOMEN}
UNITS = {"smoking": 1.0, "sbp": 20.0, "total_chol": 1.0, "hdl": 0.5}

# --- Average Italian man and woman (the population behind the reference tables) ----------------
# SBP 131 mmHg and 23% current smokers: ISS, Progetto CUORE, Health Examination Survey
# 2018-2019, men 35-74 (verified). Total and HDL cholesterol: assumptions (5.2 and
# 1.25 mmol/L): the 2018-2019 survey published no national lipid means, because blood
# was not analysed centrally (ISS, BEN 2021;4). Sensitivity in docs/ASSUMPTIONS.md.
REFERENCE_PROFILE = {
    "M": {"sbp": 131.0, "total_chol": 5.2, "hdl": 1.25, "smoking": 0.23},
    # Women 35-74, same survey: SBP 122 mmHg, 17% smokers (verified, preliminary
    # survey figures). Total and HDL cholesterol: assumptions (5.4 and 1.55 mmol/L).
    "F": {"sbp": 122.0, "total_chol": 5.4, "hdl": 1.55, "smoking": 0.17},
}

# --- PhenoAge (Levine et al., Aging 2018) ------------------------------------------
# HR 1.09 per year of PhenoAge above chronological age (NHANES IV, verified); the CI is
# an assumption. Applied to the non-CVD share of the hazard only.
PHENOAGE_HR_PER_YEAR = (1.09, 1.08, 1.10)

# --- Causal graph: strategy -> mediator -> hazard ---------------------------------
# Each strategy acts on mediators (LDL-C, systolic blood pressure) or, when only a
# total effect is known, directly on the hazard. Effects on the hazard of a mediator
# change come from trials of that mediator; the grade of a path is the weakest link.

# Mediator -> hazard (per unit of mediator change).
OUTCOME_EFFECTS = {
    "ldl_per_mmol": dict(
        hr=(0.78, 0.76, 0.80), cause="cvd", grade="A", first_year=0.5,
        source="CTT meta-analysis of statin trials (point estimate verified as used in LIFE-CVD2; CI literature)"),
    "sbp_per_10_mmhg": dict(
        hr=(0.80, 0.77, 0.83), cause="cvd", grade="A", first_year=0.7,
        source="Ettehad et al., Lancet 2016 (point estimate verified as used in LIFE-CVD2; CI literature)"),
}

# Strategies with a total effect on the hazard (no mediator modelled).
TOTAL_EFFECTS = {
    "mediterranean_diet": dict(
        hr=(0.70, 0.55, 0.89), cause="cvd", grade="A", first_year=0.5, dose="adoption, 0-1",
        source="PREDIMED, NEJM 2018 republication (literature); Spanish high-risk population; "
               "LDL-C barely changed in the trial, so no overlap with the LDL path is assumed"),
    "fitness_met": dict(
        hr=(0.87, 0.84, 0.90), cause="all", grade="C", first_year=0.5, dose="MET gained",
        source="Kodama et al., JAMA 2009, meta-analysis of cohorts (literature)"),
    "quit_smoking_cvd": dict(
        hr=(0.60, 0.55, 0.66), cause="cvd", grade="B", first_year=0.5, dose="current smokers only",
        source="HR 0.60 as used in LIFE-CVD2 (verified); CI assumption"),
    "quit_smoking_non_cvd": dict(
        hr=(0.73, 0.68, 0.79), cause="non_cvd", grade="B", first_year=0.5, dose="current smokers only",
        source="HR 0.73 as used in LIFE-CVD2 (verified); CI assumption"),
}

# Strategy -> mediator: (point, SD) of the change.
STATIN_LDL_REDUCTION = {  # fraction of current LDL-C (literature: moderate 30-49%, high >= 50%)
    "moderate": (0.35, 0.05),
    "high": (0.50, 0.05),
}
STATIN_GRADE = "A"
WEIGHT_LOSS_SBP_PER_KG = (-1.05, -1.43, -0.66)   # mmHg per kg; Neter et al., Hypertension 2003 (verified)
WEIGHT_LOSS_LDL_PER_KG_MG_DL = (-0.8, 0.2)       # mg/dL per kg (point, SD); Dattilo and Kris-Etherton 1992 (literature)
WEIGHT_LOSS_GRADE = "B"   # trials on the mediator, trial-based mediator effects on outcome
ANTIHYPERTENSIVE_GRADE = "A"

STRATEGY_KEYS = {
    "statin": "'moderate' or 'high' intensity",
    "antihypertensive_sbp_mmhg": "systolic blood pressure reduction from drug treatment, mmHg",
    "weight_loss_kg": "sustained weight loss, kg (acts through blood pressure and LDL-C)",
    "mediterranean_diet": "adoption of a Mediterranean diet, 0-1",
    "fitness_met": "cardiorespiratory fitness gained, MET (grade C)",
    "quit_smoking": "true for a current smoker who quits",
}
