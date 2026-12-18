"""Mortality-equivalent age, residual life expectancy and intervention scenarios.

Hazard of the person at attained age x:
    h(x) = h_ref(x) * [f(x) * RR_cvd(x) + (1 - f(x)) * RR_noncvd(x)] * RR_all(x)
where h_ref is the reference life-table hazard, f the share of cardiovascular deaths,
and the relative risks come from LIFE-CVD2 coefficients (relative to the average
profile of the reference population), PhenoAge (non-CVD share) and interventions.
"""
from __future__ import annotations

import math
import random
from dataclasses import dataclass

from . import params as P
from .causal import effects
from .phenoage import phenoage

MAX_AGE = 110.0


def h_ref(x: float, sex: str = "M") -> float:
    """Reference hazard at exact age x (log-linear interpolation, Gompertz beyond 105)."""
    table = P.LIFE_TABLES[sex]
    x = max(40.0, x - 0.5)  # q(k) covers [k, k+1): centre the hazard at k + 0.5

    def at(k: int) -> float:
        if k <= 105:
            return -math.log(1 - table[k] / 1000)
        h100 = -math.log(1 - table[100] / 1000)
        h105 = -math.log(1 - table[105] / 1000)
        return h105 * math.exp(math.log(h105 / h100) / 5 * (k - 105))

    k = int(math.floor(x))
    t = x - k
    return math.exp((1 - t) * math.log(at(k)) + t * math.log(at(k + 1)))


def equivalent_age(hazard: float, sex: str = "M") -> float:
    """Age at which the reference population has the given hazard (bisection; NaN below age 40)."""
    lo, hi = 40.0, 109.0
    if hazard <= h_ref(lo, sex):
        return float("nan")
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if h_ref(mid, sex) < hazard else (lo, mid)
    return (lo + hi) / 2


def life_expectancy(age0: float, rr, sex: str = "M") -> float:
    """Residual life expectancy from age0 with hazard h_ref(x) * rr(x), step 0.1 years."""
    s, e, x, dt = 1.0, 0.0, age0, 0.1
    while x < MAX_AGE and s > 1e-6:
        s_next = s * math.exp(-h_ref(x, sex) * rr(x) * dt)
        e += (s + s_next) / 2 * dt
        s, x = s_next, x + dt
    return e


def _log_hr(triple, rng):
    point, lo, hi = triple
    if rng is None:
        return math.log(point)
    return rng.gauss(math.log(point), (math.log(hi) - math.log(lo)) / 3.92)


def relative_risk(person, strategy: dict | None = None, rng: random.Random | None = None):
    """Return rr(x) for the person under a strategy; with rng, parameters and measurements are sampled."""
    strategy = strategy or {}
    coef = {cause: {k: (_log_hr(main, rng), _log_hr(inter, rng)) for k, (main, inter) in terms.items()}
            for cause, terms in P.LIFECVD2[person.sex].items()}
    ref = P.REFERENCE_PROFILE[person.sex]
    sbp, tc, hdl = person.sbp_mmhg, person.total_chol_mmol, person.hdl_mmol
    share_factor = 1.0
    if rng is not None:
        # measurement variability (assumption): SD 8 mmHg per reading, 6% CV on lipids
        sbp = rng.gauss(sbp, 8 / math.sqrt(person.sbp_readings))
        tc *= rng.gauss(1, 0.06)
        hdl *= rng.gauss(1, 0.06)
        share_factor = rng.uniform(0.75, 1.25)
    z = {"sbp": sbp, "total_chol": tc, "hdl": hdl, "smoking": 1.0 if person.smoker else 0.0}
    pheno = phenoage(person.labs, person.age)
    pheno_beta = _log_hr(P.PHENOAGE_HR_PER_YEAR, rng) if pheno is not None else 0.0
    eff = effects(strategy, person, rng)
    b_ldl = _log_hr(P.OUTCOME_EFFECTS["ldl_per_mmol"]["hr"], rng)
    b_sbp = _log_hr(P.OUTCOME_EFFECTS["sbp_per_10_mmhg"]["hr"], rng)
    total = {k: (_log_hr(P.TOTAL_EFFECTS[k]["hr"], rng), P.TOTAL_EFFECTS[k], dose) for k, dose in eff.total.items()}
    age0 = person.age

    def linear_predictor(cause, x):
        out = 0.0
        for k, (b, g) in coef[cause].items():
            beta = b + g * (x - 60) / 5
            if beta * b < 0:  # the age interaction may not reverse the sign of the main effect
                beta = 0.0    # (reverse causation at old ages; see docs/METHOD.md section 7)
            if k == "smoking":  # reference population is a mix of smokers and non-smokers
                p = ref["smoking"]
                out += beta * z["smoking"] - math.log(1 - p + p * math.exp(beta))
            else:
                out += beta * (z[k] - ref[k]) / P.UNITS[k]
        return out

    def rr(x):
        first = x - age0 < 1
        f = min(0.95, P.cvd_death_share(x) * share_factor)
        lp_cvd, lp_non, lp_all = linear_predictor("cvd", x), linear_predictor("non_cvd", x), 0.0
        if pheno is not None:
            lp_non += pheno_beta * (pheno - age0)
        w_ldl = P.OUTCOME_EFFECTS["ldl_per_mmol"]["first_year"] if first else 1.0
        w_sbp = P.OUTCOME_EFFECTS["sbp_per_10_mmhg"]["first_year"] if first else 1.0
        lp_cvd += b_ldl * (-eff.delta_ldl_mmol) * w_ldl + b_sbp * (-eff.delta_sbp_mmhg / 10) * w_sbp
        for b, spec, dose in total.values():
            weight = spec["first_year"] if first else 1.0
            if spec["cause"] == "cvd":
                lp_cvd += b * dose * weight
            elif spec["cause"] == "non_cvd":
                lp_non += b * dose * weight
            else:
                lp_all += b * dose * weight
        return (f * math.exp(lp_cvd) + (1 - f) * math.exp(lp_non)) * math.exp(lp_all)

    return rr


@dataclass
class Estimate:
    point: float
    low: float   # 10th percentile
    median: float
    high: float  # 90th percentile


def _summary(point, draws):
    d = sorted(draws)
    q = lambda a: d[int(a * (len(d) - 1))]
    return Estimate(point, q(0.1), q(0.5), q(0.9))


def evaluate(person, strategy: dict | None = None, horizon: float = 0.0,
             n_draws: int = 2000, seed: int = 1):
    """Equivalent age at age + horizon and residual life expectancy from today, with 80% intervals."""
    strategy = strategy or {}
    x, sex = person.age + horizon, person.sex
    rr0 = relative_risk(person, strategy)
    point_age = equivalent_age(h_ref(x, sex) * rr0(x), sex)
    point_e = life_expectancy(person.age, rr0, sex)
    rng = random.Random(seed)
    ages, exps = [], []
    for _ in range(n_draws):
        rr = relative_risk(person, strategy, rng)
        ages.append(equivalent_age(h_ref(x, sex) * rr(x), sex))
        exps.append(life_expectancy(person.age, rr, sex))
    return _summary(point_age, ages), _summary(point_e, exps)
