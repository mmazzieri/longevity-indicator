# longevity-indicator

Research implementation of a **mortality-equivalent age**: the age at which the average
man or woman of a reference population (ISTAT life tables, Italy) has the same mortality
hazard as a given risk profile. From the same model it derives residual life expectancy and
**strategy scenarios** (statins, blood-pressure drugs, weight loss, Mediterranean diet,
cardiorespiratory fitness, quitting smoking), propagated through a small causal graph
(strategy, then mediator, then hazard), each with its evidence grade and an 80% uncertainty
interval.

**Intended purpose.** Research, teaching and reproduction of published models (ISTAT
life tables, LIFE-CVD2 coefficients, PhenoAge, trial effect sizes). It is not a medical
device and is not intended for diagnosis, prognosis or treatment decisions about
individual persons. Results are population estimates; see [docs/METHOD.md](docs/METHOD.md)
for the model, its sources and its limits.

## Install and run

Python 3.10 or later; the library has no runtime dependencies.

```bash
git clone <repository-url>
cd longevity-indicator
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
python -m pip install ".[test]"
python -m pytest                     # all tests should pass
longevity-indicator examples/synthetic_person.json
```

Without installing: `PYTHONPATH=src python -m longevity_indicator examples/synthetic_person.json`
(Windows PowerShell: `$env:PYTHONPATH="src"; python -m longevity_indicator examples\synthetic_person.json`).

To try your own values, copy [examples/template.json](examples/template.json) to a file whose
name ends in `.local.json` (ignored by git), fill it in and delete the optional fields you do not have. Option `--draws N` sets the number of Monte Carlo draws
(default 2000).

### Converting units from a laboratory report

| Report gives | Field expects | Conversion |
|---|---|---|
| CRP in mg/dL | `crp_mg_l` | multiply by 10 (0.25 mg/dL = 2.5 mg/L) |
| White cells in 10^3/µL or 10^9/L | `white_cells_per_mm3` | multiply by 1000 (6.8 = 6800) |
| Cholesterol (total, HDL, LDL) in mmol/L | `..._mg_dl` | multiply by 38.67 |
| Triglycerides in mmol/L | `triglycerides_mg_dl` | multiply by 88.57 |
| Glucose in mmol/L | `glucose_mg_dl` | multiply by 18.02 |
| Creatinine in µmol/L | `creatinine_mg_dl` | divide by 88.4 |
| Albumin in g/L | `albumin_g_dl` | divide by 10 |

Low CRP values in mg/dL pass the range check, so the program warns for any CRP below 1 mg/L.

### Reading the output

- **Mortality-equivalent age**: the age at which the average Italian man or woman has the same
  mortality hazard today.
- **Residual life expectancy**: compared with the average person of the same sex and age.
- **Scenarios**: equivalent age 5 years from now with and without the strategy, residual life
  expectancy from today, and the **gain**: the change in median residual life expectancy against
  no change. Each scenario carries the weakest evidence grade on its causal path.
- All figures come with 80% intervals.

### Common errors

| Message | Cause | What to do |
|---|---|---|
| `... is outside the plausible range ...: check the unit of measure` | value in another unit (cholesterol in mmol/L, CRP in mg/dL, white cells in thousands) | convert to the unit in the field name |
| `unknown fields (typo or wrong unit suffix?): ...` | misspelt field or wrong unit suffix | use the names in the Input table |
| `PhenoAge: not computed, missing ...` | one of the nine PhenoAge values is absent | add it, or ignore: the rest of the result is still computed |
| `age ... outside the supported range 40-90` | the model is calibrated for ages 40-90 only | no workaround |
| warning on fewer than four blood-pressure readings | a single reading is noisy | average several readings on different days |

The program exits with code 2 when the input is rejected and prints every problem found.

## Input

A JSON file; see [examples/synthetic_person.json](examples/synthetic_person.json). Every
numeric field carries its unit in its name.

| Field | Unit | Required |
|---|---|---|
| `birth_date`, `assessment_date` | ISO date | birth date yes; assessment date defaults to today |
| `sex` | `"M"` or `"F"` | yes |
| `smoker` | true / false | yes |
| `sbp_mmhg`, `sbp_readings` | mmHg (average), number of readings averaged | SBP yes |
| `total_cholesterol_mg_dl`, `hdl_cholesterol_mg_dl` | mg/dL | yes |
| `ldl_cholesterol_mg_dl`, `triglycerides_mg_dl` | mg/dL | one of them for statin scenarios (LDL-C is otherwise estimated with Friedewald) |
| `weight_kg`, `height_cm`, `waist_cm` | kg, cm | optional, reported only |
| `lab_date` | date of the blood test, `YYYY-MM-DD` or `YYYY-MM` | recommended |
| `albumin_g_dl`, `creatinine_mg_dl`, `glucose_mg_dl`, `crp_mg_l`, `lymphocyte_pct`, `mcv_fl`, `rdw_pct`, `alkaline_phosphatase_u_l`, `white_cells_per_mm3` | as named | for PhenoAge only; all nine or none is used |
| `dbp_mmhg` | mmHg | optional, accepted but not used by the model |
| `scenarios` | list of `{"name", "strategy": {key: value}}` | optional |

Strategy keys: `statin` (`"moderate"` or `"high"`), `antihypertensive_sbp_mmhg`, `weight_loss_kg`,
`mediterranean_diet` (0-1), `fitness_met`, `quit_smoking` (smokers only). Effects and sources are
in `src/longevity_indicator/params.py`.

## Safety checks

- **Plausible ranges** for every value: out-of-range values are rejected with the field
  name and the expected unit, because unit mix-ups (CRP in mg/dL instead of mg/L, white
  cells in thousands, cholesterol in mmol/L) are the most likely error.
- **Unknown fields are rejected**, so a misspelt or wrongly suffixed field is never ignored.
- **No imputation**: PhenoAge is computed only when all nine inputs are present.
- **Warnings** for blood pressure from fewer than four readings and for laboratory values
  older than two years.
- **Supported range** only: men and women aged 40 to 90.
- **Strategies are checked**: unknown keys, implausible doses, a statin without LDL-C data, or
  quitting smoking for a non-smoker are rejected.
- **Every result is printed with its interval and the limits of the model.**

## Sources

Each parameter in `params.py` states its source and status (verified, literature value,
or assumption); assumptions and their effect are listed in
[docs/ASSUMPTIONS.md](docs/ASSUMPTIONS.md). Main sources: ISTAT life tables 2021; ISTAT causes of death 2023;
Hageman et al., LIFE-CVD2, *Eur J Prev Cardiol* 2024; Levine et al., *Aging* 2018
(PhenoAge; a related patent application by the NIH is pending in the United States);
CTT Collaboration; Ettehad et al., *Lancet* 2016; Neter et al., *Hypertension* 2003; PREDIMED;
Kodama et al., *JAMA* 2009;
ISS Progetto CUORE, Health Examination Survey 2018-2019.


## Calibration on public data

`calibration/` refits the clinical clock on NHANES 1999-2010 with linked mortality and
compares it with PhenoAge on held-out cycles. See `calibration/README.md`.

## Citation and license

See [CITATION.cff](CITATION.cff). Apache License 2.0; see [LICENSE](LICENSE).
Changes are listed in [CHANGELOG.md](CHANGELOG.md).
