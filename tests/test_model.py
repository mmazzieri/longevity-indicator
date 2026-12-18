import json
import math
from pathlib import Path

import pytest

from longevity_indicator import InputError, equivalent_age, h_ref, life_expectancy, parse_person, phenoage
from longevity_indicator import params as P
from longevity_indicator.model import evaluate, relative_risk
from longevity_indicator.cli import main

EXAMPLE = Path(__file__).parent.parent / "examples" / "synthetic_person.json"


def example():
    return json.loads(EXAMPLE.read_text(encoding="utf-8"))


@pytest.mark.parametrize("sex,age,expected",
                         [("M", a, e) for a, e in sorted(P.EX_CHECK_MALES_ITALY_2021.items())]
                         + [("F", a, e) for a, e in sorted(P.EX_CHECK_FEMALES_ITALY_2021.items())])
def test_reference_life_expectancy_matches_istat(sex, age, expected):
    assert abs(life_expectancy(age, lambda x: 1.0, sex) - expected) < 0.1


def test_equivalent_age_inverts_reference_hazard():
    for age in (45.0, 55.3, 70.0, 88.0):
        assert abs(equivalent_age(h_ref(age)) - age) < 1e-6


def test_reference_profile_has_unit_relative_risk_at_60():
    person = parse_person(dict(example(), sbp_mmhg=131, total_cholesterol_mg_dl=5.2 * 38.67,
                               hdl_cholesterol_mg_dl=1.25 * 38.67, smoker=False))
    person.labs = {}
    rr = relative_risk(person, {})
    p = P.REFERENCE_PROFILE["M"]["smoking"]
    expected = sum(
        share * 1 / (1 - p + p * P.LIFECVD2_MEN[c]["smoking"][0][0])
        for c, share in (("cvd", P.cvd_death_share(60)), ("non_cvd", 1 - P.cvd_death_share(60))))
    assert abs(rr(60) - expected) < 1e-9


def test_women_reference_profile_and_table():
    ref = P.REFERENCE_PROFILE["F"]
    person = parse_person(dict(example(), sex="F", sbp_mmhg=ref["sbp"], total_cholesterol_mg_dl=ref["total_chol"] * 38.67,
                               hdl_cholesterol_mg_dl=ref["hdl"] * 38.67, smoker=False))
    person.labs = {}
    rr = relative_risk(person, {})
    p = ref["smoking"]
    expected = sum(
        share / (1 - p + p * P.LIFECVD2["F"][c]["smoking"][0][0])
        for c, share in (("cvd", P.cvd_death_share(60)), ("non_cvd", 1 - P.cvd_death_share(60))))
    assert abs(rr(60) - expected) < 1e-9


def test_phenoage_reference_value_and_missing_inputs():
    labs = dict(albumin_g_dl=4.5, creatinine_mg_dl=80 / 88.4, glucose_mg_dl=5 * 18.016, crp_mg_l=1.0,
                lymphocyte_pct=30, mcv_fl=90, rdw_pct=13, alkaline_phosphatase_u_l=70, white_cells_per_mm3=6000)
    value = phenoage(labs, 50)
    assert 40 < value < 48  # healthy profile: younger than chronological age
    assert phenoage(dict(labs, rdw_pct=None), 50) is None


def test_crp_unit_error_is_rejected():
    with pytest.raises(InputError, match="crp_mg_l"):
        parse_person(dict(example(), crp_mg_l=500))


def test_white_cells_in_thousands_is_rejected():
    with pytest.raises(InputError, match="white_cells_per_mm3"):
        parse_person(dict(example(), white_cells_per_mm3=6.2))


def test_cholesterol_in_mmol_is_rejected():
    with pytest.raises(InputError, match="total_cholesterol_mg_dl"):
        parse_person(dict(example(), total_cholesterol_mg_dl=5.5))


def test_missing_required_and_unknown_fields_are_reported_together():
    data = example()
    del data["sbp_mmhg"]
    data["crp_mg_dl"] = 0.1
    with pytest.raises(InputError) as exc:
        parse_person(data)
    assert "sbp_mmhg: required" in str(exc.value) and "unknown fields" in str(exc.value)


def test_unknown_sex_and_out_of_range_age_are_rejected():
    with pytest.raises(InputError, match="sex"):
        parse_person(dict(example(), sex="X"))
    with pytest.raises(InputError, match="age"):
        parse_person(dict(example(), birth_date="2000-01-01"))


def test_old_labs_and_single_reading_warn():
    person = parse_person(dict(example(), lab_date="2023-01-01", sbp_readings=1))
    text = " ".join(person.warnings)
    assert "years old" in text and "1 reading" in text


def test_strategies_reduce_hazard_and_bad_strategies_are_rejected():
    person = parse_person(example())
    base = relative_risk(person, {})(60)
    for strategy in ({"statin": "moderate"}, {"weight_loss_kg": 5}, {"antihypertensive_sbp_mmhg": 10},
                     {"mediterranean_diet": 1}, {"fitness_met": 1}):
        assert relative_risk(person, strategy)(60) < base
    assert relative_risk(person, {"statin": "high"})(60) < relative_risk(person, {"statin": "moderate"})(60)
    for bad in ({"vitamin_x": 1}, {"statin": "maximal"}, {"weight_loss_kg": 80}, {"quit_smoking": True}):
        with pytest.raises(ValueError):
            relative_risk(person, bad)


def test_statin_needs_ldl_or_triglycerides():
    data = example()
    data.pop("triglycerides_mg_dl")
    person = parse_person(data)
    with pytest.raises(ValueError, match="ldl"):
        relative_risk(person, {"statin": "moderate"})


def test_friedewald_estimate_and_warning():
    person = parse_person(example())
    assert abs(person.ldl_mmol * 38.67 - (215 - 48 - 120 / 5)) < 1e-9
    assert any("Friedewald" in w for w in person.warnings)


def test_weight_loss_acts_through_mediators():
    from longevity_indicator.causal import effects
    eff = effects({"weight_loss_kg": 10}, parse_person(example()))
    assert eff.delta_sbp_mmhg == pytest.approx(-10.5) and eff.delta_ldl_mmol < 0 and eff.grades == {"B"}


def test_quit_smoking_for_smoker():
    person = parse_person(json.loads((EXAMPLE.parent / "synthetic_woman.json").read_text()))
    assert relative_risk(person, {"quit_smoking": True})(60) < relative_risk(person, {})(60)


def test_intervals_bracket_point_estimate():
    person = parse_person(example())
    age_est, exp_est = evaluate(person, n_draws=200)
    assert age_est.low <= age_est.median <= age_est.high
    assert exp_est.low <= exp_est.point <= exp_est.high


def test_cli_rejects_bad_input(tmp_path, capsys):
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(dict(example(), hdl_cholesterol_mg_dl=1.2)), encoding="utf-8")
    assert main([str(bad)]) == 2
    assert "hdl_cholesterol_mg_dl" in capsys.readouterr().err


def test_cli_report_contains_limits(capsys):
    assert main([str(EXAMPLE), "--draws", "100"]) == 0
    out = capsys.readouterr().out
    assert "Limits:" in out and "80% interval" in out


def test_clinical_clock_close_to_phenoage_and_monotone():
    from longevity_indicator.clinical_clock import clinical_age
    from longevity_indicator.phenoage import phenoage
    labs = {"albumin_g_dl": 4.4, "creatinine_mg_dl": 0.9, "glucose_mg_dl": 90, "crp_mg_l": 1.0,
            "lymphocyte_pct": 30, "mcv_fl": 89, "rdw_pct": 12.8, "alkaline_phosphatase_u_l": 65,
            "white_cells_per_mm3": 6000}
    own, ph = clinical_age(labs, 50), phenoage(labs, 50)
    assert abs(own - ph) < 6
    worse = dict(labs, rdw_pct=15.0, crp_mg_l=8.0)
    assert clinical_age(worse, 50) > own
    assert clinical_age({**labs, "rdw_pct": None}, 50) is None


def _person(**kw):
    from longevity_indicator.validation import parse_person
    base = {"birth_date": "1968-03-12", "assessment_date": "2026-12-18", "sex": "M", "smoker": False,
            "sbp_mmhg": 138, "total_cholesterol_mg_dl": 228, "hdl_cholesterol_mg_dl": 46}
    base.update(kw)
    out = parse_person(base)
    return out


def test_higher_blood_pressure_never_lowers_risk_at_any_age():
    from longevity_indicator.model import relative_risk
    low = _person(sbp_mmhg=118); high = _person(sbp_mmhg=158)
    low = low[0] if isinstance(low, tuple) else low
    high = high[0] if isinstance(high, tuple) else high
    r_low, r_high = relative_risk(low), relative_risk(high)
    for x in range(59, 100, 5):
        assert r_high(x) >= r_low(x) - 1e-12


def test_higher_blood_pressure_shortens_life_expectancy():
    from longevity_indicator.model import evaluate
    p1 = _person(sbp_mmhg=128); p2 = _person(sbp_mmhg=148)
    p1 = p1[0] if isinstance(p1, tuple) else p1
    p2 = p2[0] if isinstance(p2, tuple) else p2
    assert evaluate(p1, n_draws=2)[1].point - evaluate(p2, n_draws=2)[1].point > 0.3


def test_diastolic_accepted_and_year_month_lab_date():
    from longevity_indicator.validation import parse_person
    out = parse_person({"birth_date": "1968-03-12", "assessment_date": "2026-12-18", "sex": "M",
                        "smoker": False, "sbp_mmhg": 138, "dbp_mmhg": 86, "lab_date": "2026-10",
                        "total_cholesterol_mg_dl": 228, "hdl_cholesterol_mg_dl": 46, "crp_mg_l": 0.25})
    text = repr(out)
    assert "dbp_mmhg" in text and "multiply by 10" in text
