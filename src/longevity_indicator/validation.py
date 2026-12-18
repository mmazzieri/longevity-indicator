"""Input validation: explicit units, plausible ranges, no silent guessing.

Every numeric field carries its unit in its name. Values outside the plausible
range are rejected, because the most common error with laboratory values is a
unit mix-up (for example C-reactive protein in mg/dL entered as mg/L), which a
model would otherwise turn into a confident but wrong result.
"""
from __future__ import annotations

import datetime as _dt
from dataclasses import dataclass, field

# field name -> (min, max, description). Ranges are wide on purpose: they catch
# unit errors, not clinically unusual values.
REQUIRED_FIELDS = {
    "sbp_mmhg": (70, 250, "systolic blood pressure, mmHg"),
    "total_cholesterol_mg_dl": (80, 500, "total cholesterol, mg/dL"),
    "hdl_cholesterol_mg_dl": (15, 150, "HDL cholesterol, mg/dL"),
}
OPTIONAL_FIELDS = {
    "ldl_cholesterol_mg_dl": (20, 400, "LDL cholesterol, mg/dL"),
    "triglycerides_mg_dl": (20, 2000, "triglycerides, mg/dL"),
    "weight_kg": (30, 250, "body weight, kg"),
    "height_cm": (120, 220, "height, cm"),
    "waist_cm": (50, 200, "waist circumference, cm"),
}
PHENOAGE_FIELDS = {
    "albumin_g_dl": (2.0, 6.0, "serum albumin, g/dL"),
    "creatinine_mg_dl": (0.2, 15.0, "serum creatinine, mg/dL"),
    "glucose_mg_dl": (40, 500, "fasting glucose, mg/dL"),
    "crp_mg_l": (0.01, 300, "C-reactive protein (high sensitivity), mg/L"),
    "lymphocyte_pct": (1, 80, "lymphocytes, % of white cells"),
    "mcv_fl": (50, 130, "mean corpuscular volume, fL"),
    "rdw_pct": (9, 30, "red cell distribution width, %"),
    "alkaline_phosphatase_u_l": (10, 1000, "alkaline phosphatase, U/L"),
    "white_cells_per_mm3": (1000, 50000, "white blood cells, cells/mm3 (e.g. 7130, not 7.13)"),
}
MIN_AGE, MAX_AGE = 40.0, 90.0
MAX_LAB_AGE_YEARS = 2.0


class InputError(ValueError):
    """Raised when the input cannot be used safely."""


@dataclass
class Person:
    age: float
    sex: str
    smoker: bool
    sbp_mmhg: float
    sbp_readings: int
    total_chol_mmol: float
    hdl_mmol: float
    labs: dict
    ldl_mmol: float | None = None
    bmi: float | None = None
    waist_cm: float | None = None
    warnings: list = field(default_factory=list)


def _number(data: dict, name: str, lo: float, hi: float, desc: str, errors: list):
    value = data.get(name)
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        errors.append(f"{name}: expected a number ({desc}), got {value!r}")
        return None
    if not lo <= value <= hi:
        errors.append(f"{name} = {value} is outside the plausible range {lo}-{hi} for {desc}: "
                      "check the unit of measure")
        return None
    return float(value)


def parse_person(data: dict) -> Person:
    """Validate a raw input dictionary and return a Person, or raise InputError listing every problem."""
    errors, warnings = [], []
    known = set(REQUIRED_FIELDS) | set(OPTIONAL_FIELDS) | set(PHENOAGE_FIELDS) | {
        "birth_date", "assessment_date", "sex", "smoker", "sbp_readings", "lab_date", "scenarios", "note",
        "dbp_mmhg"}
    unknown = sorted(k for k in data if k not in known and not k.startswith("_"))
    if unknown:
        errors.append(f"unknown fields (typo or wrong unit suffix?): {', '.join(unknown)}")

    try:
        birth = _dt.date.fromisoformat(str(data["birth_date"]))
        when = _dt.date.fromisoformat(str(data.get("assessment_date") or _dt.date.today()))
        age = (when - birth).days / 365.2425
        if not MIN_AGE <= age <= MAX_AGE:
            errors.append(f"age {age:.1f} is outside the supported range {MIN_AGE:.0f}-{MAX_AGE:.0f} years")
    except (KeyError, ValueError):
        errors.append("birth_date (and assessment_date, if given) must be ISO dates, e.g. 1970-06-15")
        age, when = float("nan"), None

    sex = data.get("sex")
    if sex not in ("M", "F"):
        errors.append("sex: 'M' or 'F'")
    smoker = data.get("smoker")
    if not isinstance(smoker, bool):
        errors.append("smoker: required, true or false")

    values = {}
    for name, (lo, hi, desc) in REQUIRED_FIELDS.items():
        if data.get(name) is None:
            errors.append(f"{name}: required ({desc})")
        values[name] = _number(data, name, lo, hi, desc, errors)
    optional = {name: _number(data, name, lo, hi, desc, errors) for name, (lo, hi, desc) in OPTIONAL_FIELDS.items()}
    labs = {}
    for name, (lo, hi, desc) in PHENOAGE_FIELDS.items():
        labs[name] = _number(data, name, lo, hi, desc, errors)

    readings = data.get("sbp_readings", 1)
    if not isinstance(readings, int) or readings < 1:
        errors.append("sbp_readings: number of blood pressure readings averaged, integer >= 1")
        readings = 1
    if readings < 4:
        warnings.append(f"blood pressure from {readings} reading(s): the result carries extra "
                        "uncertainty; an average of several home readings is better")

    hdl, tc = values.get("hdl_cholesterol_mg_dl"), values.get("total_cholesterol_mg_dl")
    if hdl is not None and tc is not None and hdl >= tc:
        errors.append("hdl_cholesterol_mg_dl must be lower than total_cholesterol_mg_dl")

    if data.get("lab_date") and when is not None:
        try:
            lab_str = str(data["lab_date"])
            if len(lab_str) == 7:  # year and month only: take the 15th
                lab_str += "-15"
            lab_age = (when - _dt.date.fromisoformat(lab_str)).days / 365.2425
            if lab_age > MAX_LAB_AGE_YEARS:
                warnings.append(f"laboratory values are {lab_age:.1f} years old: the result describes "
                                "the past, not the present")
        except ValueError:
            errors.append("lab_date must be an ISO date (YYYY-MM-DD) or year and month (YYYY-MM)")

    if data.get("dbp_mmhg") is not None:
        warnings.append("dbp_mmhg (diastolic pressure) is accepted but not used by the model")
    crp = data.get("crp_mg_l")
    if isinstance(crp, (int, float)) and crp < 1:
        warnings.append(f"crp_mg_l = {crp}: values below 1 are normal in mg/L, but if the report gives "
                        "CRP in mg/dL multiply by 10")

    ldl, tg = optional["ldl_cholesterol_mg_dl"], optional["triglycerides_mg_dl"]
    if ldl is None and tg is not None and hdl is not None and tc is not None:
        if tg < 400:
            ldl = tc - hdl - tg / 5  # Friedewald
            warnings.append(f"LDL cholesterol estimated with the Friedewald formula: {ldl:.0f} mg/dL")
        else:
            warnings.append("triglycerides >= 400 mg/dL: LDL cholesterol cannot be estimated, measure it directly")
    if ldl is not None and tc is not None and ldl >= tc:
        errors.append("ldl_cholesterol_mg_dl must be lower than total_cholesterol_mg_dl")
    bmi = None
    if optional["weight_kg"] is not None and optional["height_cm"] is not None:
        bmi = optional["weight_kg"] / (optional["height_cm"] / 100) ** 2

    if errors:
        raise InputError("input rejected:\n- " + "\n- ".join(errors))
    return Person(age=age, sex=sex, smoker=smoker, sbp_mmhg=values["sbp_mmhg"], sbp_readings=readings,
                  total_chol_mmol=tc / 38.67, hdl_mmol=hdl / 38.67, labs=labs,
                  ldl_mmol=None if ldl is None else ldl / 38.67, bmi=bmi,
                  waist_cm=optional["waist_cm"], warnings=warnings)
