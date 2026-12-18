# Changelog

## 0.4.0
- LIFE-CVD2 age interactions no longer reverse the sign of an effect at old ages (for men, higher systolic pressure lowered non-cardiovascular mortality after about 69, which flattened the effect of blood pressure on life expectancy).
- Unit conversion table, guide to reading the output and a fill-in template in the README; warning for CRP below 1 mg/L (possible mg/dL value).
- Diastolic pressure accepted and ignored with a warning; `lab_date` may be year and month.
- METHOD.md updated for both sexes and renumbered.

## 0.3.0
- Clinical clock refitted on public NHANES 1999-2010 data with linked mortality, validated on held-out cycles; printed next to PhenoAge as a cross-check (`calibration/`).
- Continuous integration on Python 3.10-3.13, with tests of the calibration code on synthetic data.
- Assumptions listed with their sensitivity (`docs/ASSUMPTIONS.md`); install instructions and common errors in the README.

## 0.2.0
- Women: ISTAT female life table, LIFE-CVD2 female coefficients, average Italian woman.
- Causal graph: strategies act through LDL cholesterol and systolic pressure where trial evidence allows; weight loss and quitting smoking added.

## 0.1.0
- Mortality-equivalent age and residual life expectancy anchored to ISTAT life tables, LIFE-CVD2 risk factors, PhenoAge, intervention scenarios with evidence grades and Monte Carlo intervals; input validation with explicit units.
