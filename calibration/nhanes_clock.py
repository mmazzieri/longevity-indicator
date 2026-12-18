"""Fit a clinical biological-age clock on NHANES 1999-2010 with mortality linked to 2019.

Mirrors the PhenoAge construction (Levine et al. 2018): a Gompertz proportional-hazards
model of mortality on time since examination with nine routine biomarkers and age, then
conversion of the 10-year mortality risk into the age with the same risk under an
age-only Gompertz model. Training cycles 1999-2006, test cycles 2007-2010.

Usage: python calibration/nhanes_clock.py <directory with the downloaded files>
Data: NHANES public files (wwwn.cdc.gov) and public-use linked mortality files
(ftp.cdc.gov). Survey weights are not used (unweighted analysis).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

CYCLES = {
    "1999": ("", "LAB18", "LAB25", "LAB11", "1999_2000"),
    "2001": ("_B", "L40_B", "L25_B", "L11_B", "2001_2002"),
    "2003": ("_C", "L40_C", "L25_C", "L11_C", "2003_2004"),
    "2005": ("_D", "BIOPRO_D", "CBC_D", "CRP_D", "2005_2006"),
    "2007": ("_E", "BIOPRO_E", "CBC_E", "CRP_E", "2007_2008"),
    "2009": ("_F", "BIOPRO_F", "CBC_F", "CRP_F", "2009_2010"),
}
TRAIN, TEST = ("1999", "2001", "2003", "2005"), ("2007", "2009")
FEATURES = ["albumin_g_l", "creatinine_umol_l", "glucose_mmol_l", "ln_crp_mg_dl", "lymphocyte_pct",
            "mcv_fl", "rdw_pct", "alp_u_l", "wbc_1e3_ul", "age"]
LEVINE = {"intercept": -19.90667, "albumin_g_l": -0.03359355, "creatinine_umol_l": 0.009506491,
          "glucose_mmol_l": 0.1953192, "ln_crp_mg_dl": 0.09536762, "lymphocyte_pct": -0.01199984,
          "mcv_fl": 0.02676401, "rdw_pct": 0.3306156, "alp_u_l": 0.001868778, "wbc_1e3_ul": 0.05542406,
          "age": 0.08035356, "gamma": 0.007692696}


def read_mortality(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        line = line.ljust(48)                    # fields are left-justified, trailing blanks dropped
        if line[14] != "1":                      # ELIGSTAT: eligible only
            continue
        months = line[45:48].strip()             # PERMTH_EXM, months from examination
        if not months.isdigit():
            continue
        rows.append((int(line[0:14].strip()), int(line[15]), int(months)))
    return pd.DataFrame(rows, columns=["SEQN", "dead", "months"])


def load(directory):
    frames = []
    for year, (suf, bio, cbc, crp, mort) in CYCLES.items():
        d = Path(directory)
        demo = pd.read_sas(d / f"{year}_DEMO{suf}.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR"]]
        b = pd.read_sas(d / f"{year}_{bio}.xpt").rename(columns={"LBDSAPSI": "LBXSAPSI"})[["SEQN", "LBDSALSI", "LBDSCRSI", "LBDSGLSI", "LBXSAPSI"]]
        c = pd.read_sas(d / f"{year}_{cbc}.xpt")[["SEQN", "LBXWBCSI", "LBXLYPCT", "LBXMCVSI", "LBXRDW"]]
        r = pd.read_sas(d / f"{year}_{crp}.xpt")[["SEQN", "LBXCRP"]]
        m = read_mortality(d / f"MORT_{mort}.dat")
        df = demo.merge(b, on="SEQN").merge(c, on="SEQN").merge(r, on="SEQN").merge(m, on="SEQN")
        df["cycle"] = year
        frames.append(df)
    df = pd.concat(frames)
    df = df.rename(columns={"RIDAGEYR": "age", "LBDSALSI": "albumin_g_l", "LBDSCRSI": "creatinine_umol_l",
                            "LBDSGLSI": "glucose_mmol_l", "LBXSAPSI": "alp_u_l", "LBXWBCSI": "wbc_1e3_ul",
                            "LBXLYPCT": "lymphocyte_pct", "LBXMCVSI": "mcv_fl", "LBXRDW": "rdw_pct"})
    df["sex"] = np.where(df["RIAGENDR"] == 1, "M", "F")
    df = df[(df["age"] >= 20) & (df["age"] < 85)].dropna(subset=[f for f in FEATURES if f not in ("ln_crp_mg_dl", "age")] + ["LBXCRP", "months"])
    df = df[df["LBXCRP"] > 0]
    df["ln_crp_mg_dl"] = np.log(df["LBXCRP"])
    df["months"] = df["months"].clip(lower=0.5)
    return df


def gompertz_nll(theta, X, t, d):
    b0, log_gamma, beta = theta[0], theta[1], theta[2:]
    gamma = math.exp(log_gamma)
    lp = b0 + X @ beta
    return -(np.sum(d * (lp + gamma * t)) - np.sum(np.exp(lp) * (np.exp(gamma * t) - 1) / gamma))


def gompertz_grad(theta, X, t, d):
    b0, log_gamma, beta = theta[0], theta[1], theta[2:]
    gamma = math.exp(log_gamma)
    lp = b0 + X @ beta
    e = np.exp(lp)
    egt = np.exp(gamma * t)
    cum = e * (egt - 1) / gamma
    r = d - cum                                   # d(loglik)/d(lp)
    dcum_dgamma = e * (t * egt * gamma - (egt - 1)) / gamma ** 2
    g_gamma = np.sum(d * t) - np.sum(dcum_dgamma)
    return -np.r_[r.sum(), g_gamma * gamma, X.T @ r]


def fit(X, t, d):
    np.seterr(over="ignore", invalid="ignore")  # transient overflow during line search
    mu, sd = X.mean(0), X.std(0)
    Z = (X - mu) / sd
    theta0 = np.r_[math.log(d.sum() / t.sum()), math.log(0.005), np.zeros(Z.shape[1])]
    res = minimize(gompertz_nll, theta0, args=(Z, t, d), jac=gompertz_grad, method="BFGS",
                   options={"maxiter": 5000, "gtol": 1e-6})
    beta = res.x[2:] / sd
    b0 = res.x[0] - np.sum(res.x[2:] * mu / sd)
    return b0, math.exp(res.x[1]), beta, res


def mortality_120(b0, gamma, beta, X):
    return 1 - np.exp(-np.exp(b0 + X @ beta) * (math.exp(120 * gamma) - 1) / gamma)


def clock_age(m, a0, agamma, abeta):
    """Age with the same 10-year mortality under the age-only Gompertz model."""
    m = np.clip(m, 1e-12, 1 - 1e-12)
    return (np.log(-np.log1p(-m) * agamma / (math.exp(120 * agamma) - 1)) - a0) / abeta


def harrell_c(risk, t, d, horizon=120):
    t = np.minimum(t, horizon)
    d = np.where(t >= horizon, 0, d)
    order = np.argsort(t)
    t, d, risk = t[order], d[order], risk[order]
    conc = ties = total = 0
    for i in np.where(d == 1)[0]:
        later = t > t[i]
        total += later.sum()
        conc += (risk[i] > risk[later]).sum()
        ties += (risk[i] == risk[later]).sum()
    return (conc + 0.5 * ties) / total


def km_10y(t, d):
    s = 1.0
    for ti in np.unique(t[(d == 1) & (t <= 120)]):
        at_risk = (t >= ti).sum()
        s *= 1 - ((t == ti) & (d == 1)).sum() / at_risk
    return 1 - s


def main(directory):
    np.seterr(over="ignore", invalid="ignore")
    df = load(directory)
    train, test = df[df.cycle.isin(TRAIN)], df[df.cycle.isin(TEST)]
    X, t, d = train[FEATURES].to_numpy(float), train["months"].to_numpy(float), train["dead"].to_numpy(float)
    b0, gamma, beta, res = fit(X, t, d)
    # age-only model for the conversion of risk into age
    a0, agamma, abeta, _ = fit(train[["age"]].to_numpy(float), t, d)
    Xt, tt, dt_ = test[FEATURES].to_numpy(float), test["months"].to_numpy(float), test["dead"].to_numpy(float)
    m_new = mortality_120(b0, gamma, beta, Xt)
    lev_beta = np.array([LEVINE[f] for f in FEATURES])
    m_lev = mortality_120(LEVINE["intercept"], LEVINE["gamma"], lev_beta, Xt)
    m_age = mortality_120(a0, agamma, abeta, test[["age"]].to_numpy(float))
    report = {
        "n_train": int(len(train)), "deaths_train": int(d.sum()),
        "n_test": int(len(test)), "deaths_test": int(dt_.sum()), "optimizer": res.message, "max_abs_gradient": float(np.max(np.abs(gompertz_grad(res.x, (X - X.mean(0)) / X.std(0), t, d)))),
        "coefficients": {"intercept": b0, "gamma": gamma, **{f: float(b) for f, b in zip(FEATURES, beta)}},
        "age_model": {"intercept": a0, "gamma": agamma, "age": float(abeta[0])},
        "c_index_10y_test": {"new_clock": harrell_c(m_new, tt, dt_), "phenoage_levine": harrell_c(m_lev, tt, dt_),
                             "age_only": harrell_c(m_age, tt, dt_)},
        "calibration_10y_test_by_decile": [],
    }
    ages = clock_age(m_new, a0, agamma, abeta[0])
    lev_ages = clock_age(m_lev, a0, agamma, abeta[0])
    adv = ages - test["age"].to_numpy()
    report["age_advance_test"] = {"mean": float(adv.mean()), "sd": float(adv.std()),
                                  "corr_with_phenoage_levine": float(np.corrcoef(ages, lev_ages)[0, 1])}
    q = pd.qcut(m_new, 10, labels=False)
    for k in range(10):
        sel = q == k
        report["calibration_10y_test_by_decile"].append(
            {"predicted": float(m_new[sel].mean()), "observed_km": float(km_10y(tt[sel], dt_[sel])),
             "predicted_phenoage": float(m_lev[sel].mean())})
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main(sys.argv[1])
