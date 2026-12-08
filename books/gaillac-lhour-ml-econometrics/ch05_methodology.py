# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 5 — Methodology: double selection and the LaLonde application
#
# ## Section 5.4 — the regularisation bias and double selection
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Section 5.4
# (Table 5.1 and Figure 5.1), from the authors' notebook
# [`ch05_methodology/double-selection.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch05_methodology/double-selection.ipynb).
# Stata reference: [`stata/ch05.do`](stata/ch05.do).
#
# `y = 0.5 d + Xβ + ε`, `d = 1{U < Φ(Xγ)}`, 200 observations, 300
# covariates (correlation 0.5^|j-k|, every second one a dummy). Three
# estimators of the effect of `d`, with the lasso penalty of Belloni,
# Chernozhukov and Hansen, `α = 2 × 1.1 × Φ⁻¹(1 - 0.05/(p log max(n, p))) /
# sqrt(n)`, on the objective `(1/n) SSR + α Σ|b|`:
#
# 1. naive post-selection: OLS of `y` on `d` and the covariates that a lasso
#    of `y` on `(d, X)`, `d` unpenalised, keeps (heteroskedasticity-robust
#    HC0 standard error);
# 2. double selection: OLS of `y` on `d` and the union of the covariates kept
#    by a lasso of `d` on `X` and one of `y` on `X`, with the book's
#    standard error;
# 3. double selection with cross-fitting over five folds (drawn once, as in
#    the book; the book's penalty inside the folds omits the factor 2).
#
# **The lasso.** The book has its own FISTA solver (stopping at a relative
# change of 1e-6). Here the lasso is `sp.shrinkage(..., method="lasso",
# penalty=n α, standardize=False)`, which minimises `SSR + n α Σ|b|` with an
# unpenalised intercept (coordinate descent to 1e-8): the same objective,
# solved to convergence. The unpenalised `d` of the naive lasso is
# partialled out first (Frisch–Waugh). In Stata the same lasso is
# `lasso2 ..., lambda(n α) unitloadings` (lassopack, objective
# `(1/n) SSR + (λ/n) Σ|b|`). StatsPAI has no lasso with a given penalty and
# unit loadings among its rigorous-lasso functions: `sp.rlasso` with
# `homoscedastic="none"` still uses data-driven loadings.
#
# **The simulation.** The book runs 10,000 replications. Here the first 20
# draws of the book's own random stream (seed 99999, the folds first) are
# written to the data cache and both programs run the three estimators on
# the same draws: the table is from 20 replications, so it only roughly
# resembles the book's. The covariates come from `gl_data.mvn`, SciPy's
# `multivariate_normal(...).rvs()` with the signs of its SVD factor fixed, so
# that the draws are the same on macOS and Linux.
#
# Original code for this chapter:
# [`ch05_methodology/`](original/ch05_methodology/)
# ([sources and licence](original/README.md)).

# %%
from dataclasses import dataclass

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import norm

import gl_data
from glfit import Fit, scalars, vec

np.random.seed(99999)


@dataclass
class DGP:
    n: int = 200
    p: int = 300
    r_y: float = .1
    r_d: float = .8
    intercept: bool = True
    rho: float = .5
    tau: float = .5

    def __post_init__(self):
        p = self.p
        self.sigma = np.array([[self.rho ** np.abs(k - j) for k in range(p)] for j in range(p)])
        beta = np.zeros(p)
        for j in range(p // 2):
            beta[j] = (-1) ** (j + 1) / (j + 1) ** 2
        gamma = np.copy(beta)
        for j in range(p // 2 + 1, p + 1):
            gamma[j - 1] = (-1) ** (j + 1) / (p - j + 1) ** 2
        gamma *= np.sqrt(self.r_d / (1 - self.r_d) / (gamma.T @ self.sigma @ gamma))
        beta *= np.sqrt(self.r_y / (1 - self.r_y) / (beta.T @ self.sigma @ beta))
        self.gamma, self.beta = gamma, beta
        self.even = np.arange(1, p + 1) % 2 == 0

    def generate(self):
        X = gl_data.mvn(self.sigma, self.n)
        X[:, self.even] = np.where(X[:, self.even] > 0, 1, 0)
        d = 1 * np.array(np.random.rand(self.n) < norm.cdf(X @ self.gamma))
        y = self.tau * d + X @ self.beta + np.random.randn(self.n)
        if self.intercept:
            X = np.c_[np.ones(self.n), X]
        return X, y, d


dgp = DGP(n=200, p=300, tau=.5, intercept=False, r_y=.1, r_d=.8)
n_sim, n_folds = 20, 5
cvgroup = np.digitize(np.random.rand(dgp.n), np.linspace(0, 1, n_folds + 1))
g = .1 / np.log(max(dgp.n, dgp.p))
alpha = 2 * 1.1 * norm.ppf(1 - .5 * g / dgp.p) / np.sqrt(dgp.n)
draws = [dgp.generate() for _ in range(n_sim)]

cols = [f"x{j}" for j in range(1, dgp.p + 1)]
gl_data.csv("sim/ch05_ds", pd.concat([
    pd.DataFrame(X, columns=cols).assign(rep=b + 1, y=y, d=d, fold=cvgroup)
    for b, (X, y, d) in enumerate(draws)], ignore_index=True)[["rep", "y", "d", "fold"] + cols])
print(f"penalty alpha = {alpha:.6f}")

# %% [markdown]
# ## The estimators


# %%
def lasso_support(X, v, a):
    """Columns kept by the lasso min (1/n) SSR + a sum|b| (intercept unpenalised)."""
    data = pd.DataFrame(X, columns=[f"c{j}" for j in range(X.shape[1])]).assign(v=v)
    fit = sp.shrinkage(data, "v", list(data.columns[:-1]), method="lasso",
                       penalty=len(v) * a, standardize=False, n_folds=2)
    return np.nonzero(np.asarray(fit.params, float))[0]


def ols_resid(Z, v):
    """Residual of the OLS of v on a constant and Z."""
    Z1 = np.c_[np.ones(len(v)), Z]
    return v - Z1 @ np.linalg.lstsq(Z1, v, rcond=None)[0]


def naive(X, d, y, a):
    D = np.c_[np.ones(len(d)), d]
    part = lambda v: v - D @ np.linalg.lstsq(D, v, rcond=None)[0]   # d unpenalised
    s = lasso_support(part(X), part(y.astype(float)), a)
    data = pd.DataFrame(np.c_[y, d, X[:, s]], columns=["y", "d"] + [f"x{j + 1}" for j in s])
    r = sp.regress("y ~ " + " + ".join(data.columns[1:]), data=data, robust="hc0")
    return r.params["d"], r.std_errors["d"], s


def double_selection(X, d, y, a):
    n = len(y)
    s = np.union1d(lasso_support(X, d, a), lasso_support(X, y, a))
    data = pd.DataFrame(np.c_[y, d, X[:, s]], columns=["y", "d"] + [f"x{j + 1}" for j in s])
    r = sp.regress("y ~ " + " + ".join(data.columns[1:]), data=data)
    eps_y = np.asarray(r.resid if hasattr(r, "resid") else ols_resid(np.c_[d, X[:, s]], y), float)
    eps_d = ols_resid(X[:, s], d.astype(float)) if len(s) else d - d.mean()
    v = np.sum((eps_d * eps_y) ** 2) / (n - len(s) - 1) / (np.sum(eps_d ** 2) / n) ** 2
    return r.params["d"], np.sqrt(v) / np.sqrt(n), s


def cross_fitted(X, d, y):
    tau_k, num, den = [], 0.0, 0.0
    for k in range(1, n_folds + 1):
        I, N = cvgroup == k, cvgroup != k
        g_cf = .1 / np.log(max(N.sum(), dgp.p))
        a_cf = 1.1 * norm.ppf(1 - .5 * g_cf / dgp.p) / np.sqrt(N.sum())
        _, _, s = double_selection(X[N], d[N], y[N], a_cf)
        if len(s):
            Z = lambda rows: np.c_[np.ones(rows.sum()), X[np.ix_(rows, s)]]
            eps_y = y[I] - Z(I) @ np.linalg.lstsq(Z(N), y[N], rcond=None)[0]
            eps_d = d[I] - Z(I) @ np.linalg.lstsq(Z(N), d[N].astype(float), rcond=None)[0]
        else:
            eps_y, eps_d = y[I] - y[N].mean(), d[I] - d[N].mean()
        ed = eps_d - eps_d.mean()
        tau_k.append(ed @ (eps_y - eps_y.mean()) / (ed @ ed))
        num += np.sum((eps_d * eps_y) ** 2)
        den += np.sum(eps_d ** 2)
    n = len(y)
    return np.mean(tau_k), np.sqrt((num / n) / (den / n) ** 2) / np.sqrt(n)


# %% [markdown]
# ## The simulation

# %%
METHODS = ["Naive post-selection", "Double selection", "Double selection w/ cross-fitting"]
est, std, nsel = [], [], []
for X, y, d in draws:
    t1, s1, sel1 = naive(X, d, y, alpha)
    t2, s2, sel2 = double_selection(X, d, y, alpha)
    t3, s3 = cross_fitted(X, d, y)
    est.append([t1, t2, t3])
    std.append([s1, s2, s3])
    nsel.append([len(sel1), len(sel2)])
est, std = pd.DataFrame(est, columns=METHODS), pd.DataFrame(std, columns=METHODS)
table = pd.DataFrame({
    "Bias": est.mean() - dgp.tau,
    "RMSE": (est - dgp.tau).pow(2).mean().pow(.5),
    "Coverage rate": (np.abs(est - dgp.tau) < norm.ppf(0.975) * std).mean(),
}).T
print(table.round(3))

# %% [markdown]
# The first replication in detail (the estimate and standard error of each
# method, then the number of covariates selected by the naive lasso and by
# double selection); all 20 estimates and standard errors (replication by
# replication, the three methods in turn); and the table.

# %%
sec5_4_rep1 = Fit(pd.Series(est.iloc[0].to_numpy(), index=["naive", "ds", "dscf"]),
                  pd.Series(std.iloc[0].to_numpy(), index=["naive", "ds", "dscf"]))
sec5_4_rep1_selected = scalars(naive=nsel[0][0], ds=nsel[0][1])
sec5_4_estimates = Fit(pd.Series(est.to_numpy().ravel(), index=[f"v{j}" for j in range(1, 61)]),
                       pd.Series(std.to_numpy().ravel(), index=[f"v{j}" for j in range(1, 61)]))
sec5_4_table = vec(table.to_numpy().ravel())

z = (est - dgp.tau) / std
fig, axs = plt.subplots(1, 3, figsize=(15, 4), sharex=True, sharey=True)
grid = np.linspace(-4, 4, 100)
for ax, (title, data) in zip(axs, z.items()):
    ax.hist(data, bins=8, color="lightgrey", density=True)
    ax.plot(grid, norm.pdf(grid), color="black", linestyle="dashed")
    ax.set_title(title)
plt.show()


# %% [markdown]
# ## Section 5.5 — the job-training programme (LaLonde)
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Section 5.5, from
# the authors' notebook
# [`ch05_methodology/lalonde.ipynb`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch05_methodology/lalonde.ipynb).
# Stata reference: [`stata/ch05_lalonde.do`](stata/ch05_lalonde.do) (run by
# `stata/ch05.do`). It takes about ten minutes (random forests and boosting).
#
# The NSW treated men (185) are compared with the experimental controls
# (260), which gives the experimental benchmark, and with the PSID
# comparison group (2,490), where the effect on the treated (ATT) is
# estimated by double machine learning with five folds: the propensity score
# and the outcome are predicted out of fold, units with a score outside
# [0.01, 0.99] are dropped, and the ATT is the mean of the orthogonal score
# `(d - (1 - d) p/(1 - p)) (y - ŷ) / π`.
#
# * The experimental estimate is OLS (`sp.regress`, Stata `regress`). The
#   book's own OLS class divides by n - 1 instead of n - 2 in the standard
#   error; both numbers are printed.
# * The book's learners (a FISTA lasso, cross-validated ridge and lasso,
#   random forests, boosting) are random or tuned by cross-validation and
#   are run here without comparison. A deterministic version — a logit
#   propensity score and an OLS outcome model on the ten covariates, on the
#   book's folds (seed 99999) — is compared with Stata.
# * In the book's loop the outcome prediction is taken from the *treatment*
#   model (`y_hat = v["treatment"].predict(X[Ik])`), so the outcome models are
#   fitted but never used. Here `ŷ` is the outcome model's prediction. The
#   book's covariate list also repeats `noincome74` instead of listing
#   `noincome75`; here both are used.

# %%
import warnings

import numpy as np
import pandas as pd
import statspai as sp
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import LassoCV, LogisticRegressionCV, RidgeCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import MinMaxScaler, PolynomialFeatures

import gl_data
from glfit import est

df = gl_data.load("nsw")
gl_data.csv("nsw", df)
print(df["sample"].value_counts())

# %% [markdown]
# ### The experimental benchmark
# ```stata
# regress re78 treated if inlist(sample, "treated", "experimental")
# ```

# %%
exper = df[df["sample"].isin(["treated", "experimental"])]
ols = sp.regress("re78 ~ treated", data=exper)
sec5_5_experimental = ols
n = len(exper)
print(f"Experimental estimate {ols.params['treated']:.2f} USD, std {ols.std_errors['treated']:.2f} "
      f"(the book's divisor n - 1: {ols.std_errors['treated'] * np.sqrt((n - 2) / (n - 1)):.2f})")

# %% [markdown]
# ### The observational sample and the folds

# %%
obs = df[df["sample"].isin(["treated", "psid"])].reset_index(drop=True)
np.random.seed(99999)
obs["fold"] = np.digitize(np.random.rand(len(obs)), np.linspace(0, 1, 6))
gl_data.csv("sim/ch05_nsw", obs)
COV = ["age", "education", "black", "hispanic", "married", "nodegree", "re74", "re75",
       "noincome74", "noincome75"]


def att_scores(y, d, y_hat, d_hat):
    """The book's ATT score on the units with a propensity score in [0.01, 0.99]."""
    cs = (d_hat >= .01) & (d_hat <= .99)
    gamma = np.full(len(y), np.nan)
    pi = d[cs].mean()
    gamma[cs] = (d[cs] - (1 - d[cs]) * d_hat[cs] / (1 - d_hat[cs])) * (y[cs] - y_hat[cs]) / pi
    return gamma


# %% [markdown]
# ### Double machine learning with a logit and OLS (compared)
# ```stata
# logit treated $X if fold != k      // predict p on fold k
# regress re78 $X if fold != k       // predict yhat on fold k
# ```

# %%
gamma = np.full(len(obs), np.nan)
rhs = " + ".join(COV)
for k in range(1, 6):
    train, test = obs[obs.fold != k], obs[obs.fold == k]
    lg = sp.logit("treated ~ " + rhs, data=train)
    rg = sp.regress("re78 ~ " + rhs, data=train)
    Xk = np.c_[np.ones(len(test)), test[COV].to_numpy(float)]
    d_hat = 1 / (1 + np.exp(-Xk @ lg.params[["Intercept"] + COV].to_numpy()))
    y_hat = Xk @ rg.params[["Intercept"] + COV].to_numpy()
    gamma[(obs.fold == k).to_numpy()] = att_scores(test.re78.to_numpy(), test.treated.to_numpy(float),
                                                   y_hat, d_hat)
g = pd.Series(gamma).dropna()
sec5_5_dml = est(g.mean(), g.std() / np.sqrt(len(g)), nobs=len(g))
print(f"ATT (logit, OLS): {g.mean():.2f} ({g.std() / np.sqrt(len(g)):.2f}), {len(g)} units kept")

# %% [markdown]
# ### The book's learners (not compared)
#
# The book's features: fifth-order polynomials of the four continuous
# covariates and all pairwise interactions, rescaled to [0, 1], plus the
# dummies; constant columns removed. The outcome is standardised, as in the
# book, and the ATT reported in dollars.

# %%
pipe = ColumnTransformer([
    ("continuous", Pipeline([("polynomial", PolynomialFeatures(degree=5)), ("scaler", MinMaxScaler())]),
     ["age", "education", "re74", "re75"]),
    ("interactions", Pipeline([("polynomial", PolynomialFeatures(degree=2, interaction_only=True)),
                               ("scaler", MinMaxScaler())]), COV),
    ("discrete", PolynomialFeatures(degree=1), ["black", "hispanic", "married", "nodegree",
                                                "noincome74", "noincome75"]),
])
X = pipe.fit_transform(obs)
X = X[:, X.std(axis=0) != 0]
print(f"{X.shape[1]} features")
y_raw = obs["re78"].to_numpy()
y = (y_raw - y_raw.mean()) / y_raw.std()
d = obs["treated"].to_numpy(int)
cvgroup = obs["fold"].to_numpy()

learners = {
    "ridge cv": (LogisticRegressionCV(max_iter=5_000, penalty="l2"), RidgeCV()),
    "lasso cv": (LogisticRegressionCV(max_iter=5_000, penalty="l1", solver="liblinear"), LassoCV(max_iter=5_000)),
    "random forest": (RandomForestRegressor(n_estimators=500, min_samples_split=5, random_state=0, n_jobs=-1),
                      RandomForestRegressor(n_estimators=500, min_samples_split=5, random_state=0, n_jobs=-1)),
    "gradient boosting": (GradientBoostingRegressor(n_estimators=500, min_samples_split=5, random_state=0),
                          GradientBoostingRegressor(n_estimators=500, min_samples_split=5, random_state=0)),
}
rows = {}
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name, (m_d, m_y) in learners.items():
        gam = np.full(len(y), np.nan)
        for k in range(1, 6):
            I, N = cvgroup == k, cvgroup != k
            m_d.fit(X[N], d[N])
            d_hat = m_d.predict_proba(X[I])[:, 1] if hasattr(m_d, "predict_proba") else m_d.predict(X[I])
            m_y.fit(X[N], y[N])
            gam[I] = att_scores(y[I], d[I], m_y.predict(X[I]), d_hat)
        gs = pd.Series(gam).dropna() * y_raw.std()
        rows[name] = {"ATT": gs.mean(), "std": gs.std() / np.sqrt(len(gs)), "units kept": len(gs)}
print(pd.DataFrame(rows).T.round(2))
