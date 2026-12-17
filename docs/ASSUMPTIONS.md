# Assumptions

Every value below is a modelling choice, not a verified figure. Each is marked
"assumption" in `src/longevity_indicator/params.py`. The sensitivity column shows the
change in mortality-equivalent age for the two synthetic examples (man aged 50, woman
aged 62) when the value is moved across the stated range; other profiles can differ.

| Value | Used | Why it is an assumption | Range tested | Effect on equivalent age |
|---|---|---|---|---|
| Mean total cholesterol, reference man / woman | 5.2 / 5.4 mmol/L | ISS Health Examination Survey 2018-2019 published no national lipid means (blood not analysed centrally) | ±0.3 mmol/L | ±0.05 years |
| Mean HDL cholesterol, reference man / woman | 1.25 / 1.55 mmol/L | as above | ±0.15 mmol/L | man ±0.04, woman ±0.35 years |
| Share of deaths from circulatory diseases, ages 65-79 | 28% | ISTAT 2023 shows this band only as a chart | 22-34% | none on the current age below 65; enters life expectancy and scenarios. Also covered by the ±25% band in the uncertainty intervals |
| Same circulatory share for women and men | ISTAT both sexes | no sex-specific share by age band published in the report | not tested | to be replaced (planned) |
| Confidence intervals of the quit-smoking hazard ratios | HR 0.60 (CVD), 0.73 (non-CVD) as in LIFE-CVD2; CIs set by hand | LIFE-CVD2 does not publish them | not tested | widens or narrows the scenario interval only |
| Measurement variability | SD 8 mmHg per blood-pressure reading, 6% CV on lipids | typical values, not from a single source | not tested | widens or narrows intervals only |
| PhenoAge hazard ratio interval | 1.09 per year, CI set by hand | point value verified, interval not published in this form | not tested | intervals only |

The 2021 ISTAT life tables still include excess mortality from COVID-19; a later table is planned.

Reproduce the sensitivity figures by changing `REFERENCE_PROFILE` or `cvd_death_share`
in `params.py` and rerunning the examples.
