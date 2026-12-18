# Method

## 1. Problem

For a person with observed state x(t) (age, sex, biomarkers, behaviours, treatments) we want
(1) a scalar indicator that is monotone in mortality risk and interpretable, (2) its value under
alternative sustained strategies g (lower LDL-C, lower blood pressure, diet, fitness), i.e. a
counterfactual quantity, and (3) the uncertainty of both. Point (2) is a causal-inference problem
with sustained treatments, not a regression problem.

## 2. Indicator

Let h_ref(a) be the mortality hazard of the reference population at age a (ISTAT life tables
for the person's sex, Italy) and h_i(t) the hazard estimated for the profile. The indicator is the
**mortality-equivalent age**

    L_i(t) = h_ref^{-1}( h_i(t) ),

the age at which the average man or woman of the reference population has the same hazard. Residual life
expectancy e_i(t) = integral of the survival function is reported alongside.

Under a Gompertz law (h proportional to exp(beta * a), beta about 0.085-0.09 per year in adults),
a hazard ratio HR shifts the indicator by about ln(HR)/beta years: HR 0.80 is about -2.5 years.
Published effect sizes are therefore directly readable on the indicator's scale.

## 3. Model

    h_i(x) = h_ref(x) * [ f(x) * RR_cvd(x) + (1 - f(x)) * RR_noncvd(x) ] * RR_all(x)

- **h_ref**: ISTAT 2021 life tables, men and women, ages 40-105, log-linear interpolation of the hazard
  centred on each one-year interval, Gompertz extrapolation beyond 105. Check: the residual life
  expectancy recomputed from q(x) matches the ISTAT values within 0.05 years at ages 40-80
  (unit test).
- **f(x)**: share of deaths from circulatory diseases by age (ISTAT, causes of death 2023).
- **RR_cvd, RR_noncvd**: LIFE-CVD2 log hazard ratios (systolic blood pressure, total and HDL
  cholesterol, smoking, each with an interaction with age), applied as differences from the
  average profile of the reference population (blood pressure and smoking prevalence from the
  ISS Health Examination Survey 2018-2019; mean cholesterol values are assumptions).
- **PhenoAge** (optional, all nine inputs required): HR 1.09 per year of phenotypic age above
  chronological age, applied to the non-CVD share only, to limit double counting with the
  lipid and blood-pressure terms.
- **Strategies** act through a causal graph (section 3a), with a reduced effect in the first year.

## 3a. Causal graph

    statin ---------------> LDL-C ----\
    weight loss --+-------> LDL-C      +--> CVD hazard
                  +-------> SBP   ----/
    BP drug --------------> SBP
    Mediterranean diet ------------------> CVD hazard (total effect)
    quitting smoking --------------------> CVD and non-CVD hazard (total effects)
    fitness (MET) -----------------------> all-cause hazard (total effect, grade C)

- Mediator changes: statin intensity moderate -35% and high -50% of current LDL-C (SD 5 points);
  weight loss -1.05 mmHg SBP per kg (Neter et al. 2003, meta-analysis of 25 trials) and -0.8 mg/dL
  LDL-C per kg (literature value).
- Mediator to hazard: HR 0.78 per mmol/L of LDL-C (CTT) and 0.80 per 10 mmHg of SBP (Ettehad 2016),
  both from randomised trials and largely independent of how the change is obtained.
- The intervention is applied to the node, never by adding hazard ratios for the same pathway:
  diet acts by its total effect (LDL-C barely changed in PREDIMED), weight loss only through its
  mediators.
- Each scenario reports the weakest grade along its paths.
- Body weight and waist are reported but are not status variables of the hazard model.

## 4. Uncertainty

Monte Carlo (default 2,000 draws): log hazard ratios sampled from normal distributions derived
from the published 95% confidence intervals; measurement variability (assumption: SD 8 mmHg per
blood-pressure reading, 6% coefficient of variation on lipids); share of cardiovascular deaths
+/-25%. Reported: point estimate and 10th-90th percentile interval. Structural model error is not
included.

## 5. Evidence grades

| Grade | Source of the effect | Use |
|---|---|---|
| A | randomised trials with clinical outcomes, or meta-analyses of them | scenarios |
| B | g-formula or target-trial emulation on cohorts, Mendelian randomisation | scenarios, flagged |
| C | conditional hazard ratios from observational cohorts | scenarios, read as an upper bound |
| D | surrogate markers (epigenetic clocks), animal studies, popular books | not simulated |

Included now: statins via LDL-C (A), blood-pressure drugs via SBP (A), weight loss via SBP and
LDL-C (B), Mediterranean diet (A, PREDIMED, Spanish high-risk population), quitting smoking
(B, effects used in LIFE-CVD2), fitness per MET (C, Kodama 2009).

## 6. State of the art used

- **PhenoAge** (Levine et al., *Aging* 2018): Gompertz model of 10-year mortality from nine
  routine biomarkers and age, trained on NHANES III, HR 1.09 per year in NHANES IV.
- **Epigenetic clocks**: in the CALERIE randomised trial (2 years, 11.9% calorie restriction
  achieved) DunedinPACE slowed by 2-3% while PhenoAge and GrimAge did not change (Waziry et al.,
  *Nature Aging* 2023): clocks respond inconsistently to the same intervention and are not outcomes.
- **Life's Essential 8**: high vs low cardiovascular health at age 50 is associated with 8.1
  (men) and 9.3 (women) more years of life (Ma et al., *Circulation* 2023).
- **Five low-risk lifestyle factors**: all five vs none, +12.2 (men) and +14.0 (women) years of
  life expectancy at 50 (Li et al., *Circulation* 2018); joint, observational effects.
- **LIFE-CVD2** (Hageman et al., *Eur J Prev Cardiol* 2024): lifetime CVD risk and treatment
  benefit with competing risks, four European risk regions, C-index 0.795 in external cohorts.
- **Methods for what-if questions**: parametric g-formula, target-trial emulation, Mendelian
  randomisation, life-table microsimulation.

## 7. Known simplifications (version 0.4)

- LIFE-CVD2 age interactions are linear; extrapolated to old ages they reverse the sign of
  some effects (for men, higher systolic pressure would lower non-cardiovascular mortality
  after about 69). Such reversals reflect reverse causation, not a protective effect, so the
  effect is set to zero from the age at which it would change sign.

- LIFE-CVD2 coefficients are applied at attained age rather than at entry age, and to
  cardiovascular death rather than to cardiovascular events; no regional recalibration.
- Body weight and waist circumference are not in the model, so overweight profiles with
  acceptable blood pressure and lipids look better than they should.
- Diastolic pressure is not used.
- Statin LDL-C reduction is computed on baseline LDL-C even when weight loss also lowers it
  (small overlap).
- Adiposity is not a status variable: the non-CVD effect of excess weight (for example on
  cancer) is missing.
- Women use the same share of cardiovascular deaths by age as men (ISTAT figure for both sexes)
  and assumed mean cholesterol values.
- The 2021 reference tables still contain COVID-19 excess mortality.

## 8. Cross-check with a clock refitted on public data

`calibration/` refits the PhenoAge construction on NHANES 1999-2006 with mortality to 2019
and validates it on 2007-2010; method, results and calibration table are in
`calibration/README.md`. The report prints this clock next to PhenoAge. A large gap between
the two flags a result that depends on the choice of coefficients.

## 9. Limits

1. **Causality**: most lifestyle effects are observational; scenarios answer "how much would the
   risk change if the association were causal and transportable".
2. **Transportability**: cohorts from the United States and Northern Europe; calibration to Italian
   mortality does not correct differences in effects.
3. **Individual vs population**: the indicator describes people with this profile; for one person
   the outcome is dominated by the intrinsic randomness of the event.
4. **Clocks as outcomes**: moving a biological clock does not prove a reduction in risk.

## 10. Roadmap

- v0.2 (done): women; causal graph with LDL-C and SBP mediators; weight loss; statin
  intensities; quitting smoking; Friedewald LDL-C.
- v0.3 (done): clinical clock refitted on NHANES with linked mortality, compared with PhenoAge on
  held-out cycles.
- Next: newer ISTAT life table; sex-specific share of cardiovascular deaths; adiposity as a
  status variable; glucose and fitness as mediators; adherence curves.
