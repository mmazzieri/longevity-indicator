"""Calibration code on synthetic data: no NHANES download needed."""
import importlib.util
import math
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("pandas")
pytest.importorskip("scipy")

spec = importlib.util.spec_from_file_location(
    "nhanes_clock", Path(__file__).resolve().parents[1] / "calibration" / "nhanes_clock.py")
nc = importlib.util.module_from_spec(spec)
sys.modules["nhanes_clock"] = nc
spec.loader.exec_module(nc)


def test_mortality_file_left_justified_fields(tmp_path):
    # two-digit months make the line shorter: it must not be dropped
    lines = ["00001         2.   ..                     .  .",
             "00002         1100600                     177177",
             "51635         1100100                     39 38",
             "51712         1101000                     103."]
    f = tmp_path / "MORT.dat"
    f.write_text("\r\n".join(lines) + "\r\n")
    df = nc.read_mortality(f)
    assert df.SEQN.tolist() == [2, 51635]
    assert df.months.tolist() == [177, 38]
    assert df.dead.tolist() == [1, 1]


def test_gompertz_fit_recovers_simulated_coefficients():
    rng = np.random.default_rng(0)
    n = 20000
    x = rng.normal(size=(n, 2))
    b0, gamma, beta = -7.0, 0.01, np.array([0.5, -0.3])
    u = rng.uniform(size=n)
    # inverse of S(t) = exp(-exp(lp) (exp(gamma t) - 1) / gamma)
    t = np.log1p(-np.log(u) * gamma / np.exp(b0 + x @ beta)) / gamma
    d = (t < 150).astype(float)
    t = np.minimum(t, 150)
    fb0, fgamma, fbeta, _ = nc.fit(x, t, d)
    assert fbeta == pytest.approx(beta, abs=0.05)
    assert fgamma == pytest.approx(gamma, abs=0.002)


def test_gradient_matches_finite_differences():
    rng = np.random.default_rng(1)
    X = rng.normal(size=(200, 3))
    t = rng.uniform(1, 200, size=200)
    d = (rng.uniform(size=200) < 0.2).astype(float)
    theta = np.array([-6.0, math.log(0.01), 0.2, -0.1, 0.05])
    g = nc.gompertz_grad(theta, X, t, d)
    eps = 1e-6
    for i in range(len(theta)):
        e = np.zeros_like(theta); e[i] = eps
        num = (nc.gompertz_nll(theta + e, X, t, d) - nc.gompertz_nll(theta - e, X, t, d)) / (2 * eps)
        assert g[i] == pytest.approx(num, rel=1e-4, abs=1e-6)


def test_c_index_perfect_and_reversed():
    t = np.array([10.0, 20, 30, 40])
    d = np.array([1.0, 1, 1, 0])
    assert nc.harrell_c(np.array([4.0, 3, 2, 1]), t, d) == 1.0
    assert nc.harrell_c(np.array([1.0, 2, 3, 4]), t, d) == 0.0
