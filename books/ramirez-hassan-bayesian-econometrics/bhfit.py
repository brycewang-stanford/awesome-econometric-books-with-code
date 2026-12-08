"""Helpers for the StatsPAI port of Ramírez-Hassan, *Introduction to Bayesian
Econometrics*.

* ``Fit`` / ``scalars``: several named numbers as one parity example.
* ``sim_*``: the book's simulated data sets, drawn once with NumPy and a fixed
  seed (R's ``set.seed`` draws cannot be reproduced in Python). The chapter
  scripts call these functions; ``python bhfit.py`` also writes them as CSV
  files to ``<BST_CACHE>/sim`` for the Stata reference runs, so Stata reads
  exactly the numbers Python uses.
* ``draws_mcse``: mean and Monte Carlo standard error of a set of independent
  draws, for comparing a Bayesian bootstrap with Stata's.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
import pandas as pd

from bst_data import CACHE

SIM = CACHE / "sim"


@dataclass
class Fit:
    params: pd.Series
    std_errors: pd.Series
    nobs: Optional[int] = None

    def summary(self) -> str:
        t = pd.DataFrame({"value": self.params, "se": self.std_errors})
        return t.to_string() + (f"\nN = {self.nobs}" if self.nobs is not None else "")

    def __repr__(self) -> str:
        return self.summary()


def scalars(**values) -> Fit:
    """Several numbers as one example: name -> value (no standard errors)."""
    s = pd.Series({k: float(v) for k, v in values.items()})
    return Fit(s, pd.Series(0.0, index=s.index))


def draws_mcse(draws: pd.DataFrame) -> tuple[pd.Series, dict]:
    """Means of independent draws and their Monte Carlo standard errors."""
    m = draws.mean()
    return m, (draws.std(ddof=1) / np.sqrt(len(draws))).to_dict()


def mcmc_part(res, terms=None, rename=None) -> tuple[Fit, dict]:
    """Posterior means of some parameters of a StatsPAI Bayesian result and
    their MCSEs, for ``PARITY_MCMC`` when the two sides have different
    auxiliary parameters (only the shared ones are compared)."""
    tidy = res.tidy().set_index("term")
    terms = list(terms) if terms is not None else list(tidy.index)
    rename = rename or {}
    idx = [rename.get(t, t) for t in terms]
    params = pd.Series(tidy.loc[terms, "estimate"].to_numpy(dtype=float), index=idx)
    sd = pd.Series(tidy.loc[terms, "std_error"].to_numpy(dtype=float), index=idx)
    mcse = dict(zip(idx, tidy.loc[terms, "mcse"].to_numpy(dtype=float)))
    return Fit(params, sd, getattr(res, "n_obs", None)), mcse


# ---------------------------------------------------------------- simulations
def sim_logit(seed: int = 10101) -> pd.DataFrame:
    """§6.2: N = 10,000, P(y = 1) = logistic(0.5 + 0.8 x2 - 1.2 x3)."""
    rng = np.random.default_rng(seed)
    n = 10_000
    x2, x3 = rng.normal(size=n), rng.normal(size=n)
    xb = 0.5 + 0.8 * x2 - 1.2 * x3
    y = rng.binomial(1, 1 / (1 + np.exp(-xb)))
    return pd.DataFrame({"y": y, "x2": x2, "x3": x3})


def sim_mnl(seed: int = 12345) -> pd.DataFrame:
    """§6.5: three alternatives, alternative-specific attributes x1-x3 (common
    coefficients 0.5, 0.8, -3), an individual characteristic x4 with
    alternative-specific coefficients (-2.5, -3.5, 0) and constants (1, 1, 0).
    Long form: one row per person and alternative."""
    rng = np.random.default_rng(seed)
    n = 1000
    b = np.array([0.5, 0.8, -3.0])
    b1 = np.array([-2.5, -3.5, 0.0])
    b2 = np.array([1.0, 1.0, 0.0])
    xs = [rng.normal(size=(n, 3)) for _ in range(3)]
    x4 = rng.normal(1, 1, size=n)
    v = np.column_stack([b2[j] + xs[j] @ b + b1[j] * x4 for j in range(3)])
    p = np.exp(v - v.max(1, keepdims=True))
    p /= p.sum(1, keepdims=True)
    u = rng.random(n)
    choice = (u[:, None] > p.cumsum(1)).sum(1)  # 0, 1, 2
    rows = []
    for i in range(n):
        for j in range(3):
            rows.append({"id": i + 1, "alt": j + 1, "chosen": int(choice[i] == j),
                         "a1": xs[j][i, 0], "a2": xs[j][i, 1], "a3": xs[j][i, 2],
                         "asc1": int(j == 0), "asc2": int(j == 1),
                         "x4a1": x4[i] * (j == 0), "x4a2": x4[i] * (j == 1)})
    return pd.DataFrame(rows)


def sim_negbin(seed: int = 10101) -> pd.DataFrame:
    """Negative binomial model: N = 2000, log mean 1 + x1 + x2, size exp(1.2)."""
    rng = np.random.default_rng(seed)
    n = 2000
    x1, x2 = rng.random(n), rng.normal(size=n)
    mu = np.exp(1 + x1 + x2)
    size = np.exp(1.2)
    y = rng.negative_binomial(size, size / (size + mu))
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def sim_bootstrap(seed: int = 10101) -> pd.DataFrame:
    """§6.10: N = 1000, y = 1 + x1 + x2 + e, x1 uniform, x2 and e standard normal."""
    rng = np.random.default_rng(seed)
    n = 1000
    x1, x2 = rng.random(n), rng.normal(size=n)
    y = 1 + x1 + x2 + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x2})


def bootstrap_weights(n: int, draws: int, seed: int = 20260) -> np.ndarray:
    """Rubin's Bayesian bootstrap: ``draws`` Dirichlet(1, ..., 1) weight vectors."""
    rng = np.random.default_rng(seed)
    g = rng.exponential(size=(draws, n))
    return g / g.sum(1, keepdims=True)


def sim_ar2(seed: int = 10101) -> pd.DataFrame:
    """§8.2: T = 200, y_t = 0.5 + 0.5 y_{t-1} + 0.3 y_{t-2} + e_t, sd(e) = 0.5,
    started from the stationary mean (the book's first two values are drawn
    from the stationary distribution)."""
    rng = np.random.default_rng(seed)
    t_len, mu, phi1, phi2, sig = 200, 0.5, 0.5, 0.3, 0.5
    y = np.full(t_len, mu / (1 - phi1 - phi2))
    e = rng.normal(0, sig, t_len)
    for t in range(2, t_len):
        y[t] = mu + phi1 * y[t - 1] + phi2 * y[t - 2] + e[t]
    return pd.DataFrame({"t": np.arange(1, t_len + 1), "y": y})


def sim_sv(seed: int = 10101) -> pd.DataFrame:
    """§8.3: T = 1250 stochastic-volatility regression, mu = -10, phi = 0.95,
    sigma = 0.3, coefficients (0.5, 0.3) on two N(0, 1) regressors."""
    rng = np.random.default_rng(seed)
    t_len, mu, phi, sig = 1250, -10.0, 0.95, 0.3
    x = rng.normal(size=(t_len, 2))
    h = np.empty(t_len)
    h[0] = rng.normal(mu, sig / np.sqrt(1 - phi**2))
    for t in range(1, t_len):
        h[t] = mu + phi * (h[t - 1] - mu) + rng.normal(0, sig)
    y = x @ np.array([0.5, 0.3]) + rng.normal(size=t_len) * np.exp(h / 2)
    return pd.DataFrame({"y": y, "x1": x[:, 0], "x2": x[:, 1]})


def sim_iv(seed: int = 10101) -> pd.DataFrame:
    """§7.3, one replication: N = 100, x = 1 + z + v, y = 1 + x + u,
    corr(u, v) = 0.8, unit variances."""
    rng = np.random.default_rng(seed)
    n = 100
    z = rng.normal(size=n)
    u = rng.multivariate_normal([0, 0], [[1, 0.8], [0.8, 1]], size=n)
    x = 1 + z + u[:, 1]
    y = 1 + x + u[:, 0]
    return pd.DataFrame({"y": y, "x": x, "z": z})


def sim_poisson_panel(seed: int = 10101) -> pd.DataFrame:
    """§9.3: 1000 observations of 50 units, Poisson with a log-normal random
    intercept and a random slope on w1 (variances 0.7, 0.6), sigma2 = 0.1."""
    rng = np.random.default_rng(seed)
    nt, n = 1000, 50
    unit = np.concatenate([np.arange(1, n + 1), rng.integers(1, n + 1, nt - n)])
    x = rng.normal(size=(nt, 3))
    w1 = rng.normal(size=nt)
    b = np.array([0.5, 0.4, 0.6, -0.6])
    re = np.column_stack([rng.normal(0, np.sqrt(0.7), n), rng.normal(0, np.sqrt(0.6), n)])
    yl = b[0] + x @ b[1:] + re[unit - 1, 0] + w1 * re[unit - 1, 1] + rng.normal(0, np.sqrt(0.1), nt)
    y = rng.poisson(np.exp(yl))
    return pd.DataFrame({"y": y, "x1": x[:, 0], "x2": x[:, 1], "x3": x[:, 2], "w1": w1, "id": unit})


def sim_bma(seed: int = 10101) -> pd.DataFrame:
    """§10.2: N = 1000, six N(1, 1) and four Bernoulli(0.5) regressors;
    y = 1 + x1 + 0.5 x5 - 0.7 x10 + e, sd(e) = 0.5."""
    rng = np.random.default_rng(seed)
    n = 1000
    x = np.column_stack([rng.normal(1, 1, size=(n, 6)), rng.binomial(1, 0.5, size=(n, 4))])
    beta = np.array([1, 0, 0, 0, 0.5, 0, 0, 0, 0, -0.7])
    y = 1 + x @ beta + rng.normal(0, 0.5, n)
    d = pd.DataFrame(x, columns=[f"x{j}" for j in range(1, 11)])
    d.insert(0, "y", y)
    return d


def sim_gelfand_dey(seed: int = 10101) -> pd.DataFrame:
    """§10.4: N = 500, y = 0.7 + 0.3 x1 + 0.7 x2 - 0.2 x3 + 0.2 x4 + e, x1 Bernoulli(0.3)."""
    rng = np.random.default_rng(seed)
    n = 500
    x1 = rng.binomial(1, 0.3, n)
    x = rng.normal(size=(n, 3))
    y = 0.7 + 0.3 * x1 + x @ np.array([0.7, -0.2, 0.2]) + rng.normal(size=n)
    return pd.DataFrame({"y": y, "x1": x1, "x2": x[:, 0], "x3": x[:, 1], "x4": x[:, 2]})


def sim_heckman(seed: int = 10101) -> pd.DataFrame:
    """§13.7: N = 1000; selection 1 + z1 - w1 + e2; outcome 2 + x1 + w1 + e1,
    var(e1) = 1.2, cov(e1, e2) = 0.8, corr(z1, x1) = 0.7."""
    rng = np.random.default_rng(seed)
    n = 1000
    w1 = rng.binomial(1, 0.5, n)
    zx = rng.multivariate_normal([0, 0], [[1, 0.7], [0.7, 1]], size=n)
    e = rng.multivariate_normal([0, 0], [[1.2, 0.8], [0.8, 1]], size=n)
    s = (1 + zx[:, 0] - w1 + e[:, 1] > 0).astype(int)
    y = 2 + zx[:, 1] + w1 + e[:, 0]
    y = np.where(s == 1, y, np.nan)
    return pd.DataFrame({"y": y, "s": s, "x1": zx[:, 1], "z1": zx[:, 0], "w1": w1})


def spline_design() -> pd.DataFrame:
    """§11.2: MarijuanaColombia sorted by age, with a cubic B-spline basis in
    age (knots at the distinct 5%, 10%, ..., 95% quantiles strictly inside the
    range, no intercept column) as columns bs1, bs2, ..."""
    from scipy.interpolate import BSpline

    from bst_data import read

    d = read("MarijuanaColombia").sort_values("Age", kind="mergesort").reset_index(drop=True)
    x = d["Age"].to_numpy(dtype=float)
    lo, hi = x.min(), x.max()
    inner = np.unique(np.quantile(x, np.arange(0.05, 0.951, 0.05)))
    inner = inner[(inner > lo) & (inner < hi)]
    t = np.concatenate([[lo] * 4, inner, [hi] * 4])
    nb = len(t) - 4
    xe = np.minimum(x, np.nextafter(hi, lo))  # the right end belongs to the last interval
    basis = np.column_stack([BSpline(t, np.eye(nb)[j], 3)(xe) for j in range(nb)])
    for j in range(1, nb):  # drop the first column: the basis sums to one, like the constant
        d[f"bs{j}"] = basis[:, j]
    return d


def write_csv() -> None:
    """Write the simulated data sets (and the bootstrap weights) for Stata."""
    SIM.mkdir(parents=True, exist_ok=True)
    for name, f in {"logit": sim_logit, "mnl": sim_mnl, "negbin": sim_negbin,
                    "bootstrap": sim_bootstrap, "ar2": sim_ar2, "iv": sim_iv, "poisson_panel": sim_poisson_panel,
                    "bma": sim_bma, "gelfand_dey": sim_gelfand_dey, "heckman": sim_heckman}.items():
        f().to_csv(SIM / f"{name}.csv", index=False, float_format="%.17g")
    spline_design().to_csv(SIM / "spline.csv", index=False, float_format="%.17g")
    w = bootstrap_weights(1000, 2000)
    pd.DataFrame(w.T, columns=[f"w{b + 1}" for b in range(w.shape[0])]).to_csv(
        SIM / "bootstrap_weights.csv", index=False, float_format="%.17g")


if __name__ == "__main__":
    write_csv()
    print(f"simulated data in {SIM}")
