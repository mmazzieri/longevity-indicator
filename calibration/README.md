# Refitting the clinical clock on NHANES

`nhanes_clock.py` rebuilds a PhenoAge-style clock from public data only. Raw data are
not stored in this repository; download them into a directory of your choice.

## Data

From https://wwwn.cdc.gov/Nchs/Nhanes (XPT files), cycles 1999-2010, saved as
`<first year>_<file name>.xpt` (for example `2005_BIOPRO_D.xpt`):

| Cycle | Demographics | Biochemistry | Blood count | CRP |
|---|---|---|---|---|
| 1999-2000 | DEMO | LAB18 | LAB25 | LAB11 |
| 2001-2002 | DEMO_B | L40_B | L25_B | L11_B |
| 2003-2004 | DEMO_C | L40_C | L25_C | L11_C |
| 2005-2006 | DEMO_D | BIOPRO_D | CBC_D | CRP_D |
| 2007-2008 | DEMO_E | BIOPRO_E | CBC_E | CRP_E |
| 2009-2010 | DEMO_F | BIOPRO_F | CBC_F | CRP_F |

Linked mortality: `NHANES_YYYY_YYYY_MORT_2019_PUBLIC.dat` from
https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/, saved as
`MORT_YYYY_YYYY.dat`. Fixed-width, left-justified fields: ELIGSTAT column 15,
MORTSTAT column 16, PERMTH_EXM columns 46-48.

## Method

Adults 20-84 with all nine biomarkers and CRP > 0. Gompertz proportional-hazards model on
months since examination, fitted by maximum likelihood (analytic gradient, BFGS). The
10-year mortality is converted into the age with the same mortality under an age-only
Gompertz model fitted on the same data, as in PhenoAge. Unweighted analysis.
Training: 1999-2006. Test: 2007-2010.

## Results (test set, 2007-2010)

- Participants: training 17045 (4068 deaths), test 10921 (1666 deaths).
- 10-year C-index: refitted clock 0.860; PhenoAge with published coefficients 0.860; age alone 0.838.
- Clock age minus age: mean -1.2, SD 4.2 years. Correlation with PhenoAge: 0.97.

Calibration by decile of predicted 10-year mortality (observed = Kaplan-Meier):

| Decile | Predicted, refitted | Observed | Predicted, PhenoAge |
|---|---|---|---|
| 1 | 0.004 | 0.006 | 0.002 |
| 2 | 0.008 | 0.005 | 0.004 |
| 3 | 0.013 | 0.020 | 0.007 |
| 4 | 0.023 | 0.023 | 0.014 |
| 5 | 0.038 | 0.034 | 0.023 |
| 6 | 0.062 | 0.060 | 0.044 |
| 7 | 0.105 | 0.100 | 0.072 |
| 8 | 0.180 | 0.153 | 0.137 |
| 9 | 0.321 | 0.315 | 0.252 |
| 10 | 0.578 | 0.652 | 0.506 |

Reading: the two clocks rank people the same way (equal C-index). With its published
coefficients PhenoAge underestimates 10-year mortality in this period by about a fifth in
the upper deciles; the refitted clock is better calibrated. The indicator keeps PhenoAge
for the hazard, because its HR per year is published and validated; the refitted clock is
printed as a cross-check.

Reproduce: `python calibration/nhanes_clock.py <data directory> > fit.json`
(requires numpy, pandas, scipy).
