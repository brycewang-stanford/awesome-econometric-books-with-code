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
# # Chapter 15 — Estimation of Dynamic Causal Effects
#
# Hanck, Arnold, Gerber and Schmelzer, *Introduction to Econometrics with R*
# ([online book](https://www.econometrics-with-r.org/15-eodce.html)), with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch15.do`](stata/ch15.do).
#
# The chapter uses three heteroskedasticity- and autocorrelation-consistent
# (HAC) variance estimators from R's `sandwich`; all three are reproduced:
#
# | R | StatsPAI | Stata |
# |---|---|---|
# | `NeweyWest(m, lag = L, prewhite = F)` | `robust="hac", hac_lags=L` | `newey, lag(L)`, rescaled by $(n-k)/n$ |
# | `NeweyWest(m, lag = L, prewhite = F, adjust = T)` | `robust="hac", hac_lags=L, hac_small=True` | `newey, lag(L)` |
# | `NeweyWest(m, prewhite = F, adjust = T)` (automatic lag) | the lag from `sp.lrvar(..., bandwidth="newey-west", integer_lag=True)` | the same rule in Mata (`nwbw.ado`) |
# | `vcovHAC(m)` (quadratic-spectral kernel, Andrews bandwidth) | `sp.lrvar(scores, kernel="qs", bandwidth="andrews")` in the sandwich formula (`qs_hac` below) | Mata (`qshac.ado`) |
#
# `vcovHAC()` without arguments uses the quadratic-spectral kernel with
# the bandwidth of Andrews (1991) from AR(1) fits to the scores $x_t
# \hat u_t$ (the intercept's score has weight zero), no prewhitening, and
# the factor $n/(n-k)$; `sp.lrvar` computes the long-run covariance of the
# scores, and the sandwich around it is a few lines of NumPy. These
# standard errors were also checked against R (sandwich 3.1.3) to
# $10^{-9}$.
#
# Original code for this chapter: [`15-ch15.Rmd`](original/15-ch15.Rmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hk_data import CACHE, aer
from hkfit import Fit, scalars

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)


def scores(fit, data, y, xs):
    """The OLS scores x_t * u_t (intercept first), in time order."""
    d = data.dropna(subset=xs + [y])
    X = np.column_stack([np.ones(len(d))] + [d[x].to_numpy() for x in xs])
    return pd.DataFrame(X * fit.residuals()[:, None], columns=["Intercept"] + xs), X


def qs_hac(fit, data, y, xs):
    """R's vcovHAC(fit): QS kernel, Andrews bandwidth from the slope scores, n/(n-k)."""
    sc, X = scores(fit, data, y, xs)
    bw = sp.lrvar(sc, y=xs, kernel="qs", bandwidth="andrews", demean=False).bandwidth
    meat = np.asarray(sp.lrvar(sc, kernel="qs", bandwidth=bw, demean=False).lrvar)
    n, k = X.shape
    bread = np.linalg.inv(X.T @ X)
    V = n * bread @ meat @ bread * n / (n - k)
    names = ["Intercept"] + xs
    return Fit(pd.Series(fit.params[names].to_numpy(), index=names),
               pd.Series(np.sqrt(np.diag(V)), index=names), nobs=n)


# %% [markdown]
# ## 15.1 The orange juice data
#
# R: `data("FrozenJuice")`, monthly 1950–2000; the real price of frozen
# orange juice concentrate (price over the producer price index), its
# monthly percentage change $100\,\Delta \ln$, and the number of freezing
# degree days in Orlando.

# %%
fj = aer("FrozenJuice")
fj.index = pd.period_range("1950-01", periods=len(fj), freq="M")
fj["FOJCPI"] = fj.price / fj.ppi
fj["pctc"] = 100 * np.log(fj.FOJCPI).diff()
fj["dfdd"] = fj.fdd.diff()
for k in range(1, 19):
    fj[f"fdd{k}"] = fj.fdd.shift(k)
    fj[f"dfdd{k}"] = fj.dfdd.shift(k)
fj["month"] = fj.index.month
print(fj[["price", "ppi", "fdd", "pctc"]].describe().round(2))

fig, axs = plt.subplots(3, 1, figsize=(9, 7))
t = fj.index.to_timestamp()
axs[0].plot(t, fj.FOJCPI, color="steelblue")
axs[0].set_title("Frozen Concentrated Orange Juice (real price index)")
axs[1].plot(t, fj.pctc, color="steelblue")
axs[1].set_title("Monthly Changes in the Price of Frozen Concentrated Orange Juice")
axs[2].plot(t, fj.fdd, color="steelblue")
axs[2].set_title("Monthly Freezing Degree Days in Orlando, FL")
plt.tight_layout()
plt.show()

# %% [markdown]
# R: the percentage change regressed on freezing degree days, then on
# their current value and six lags, both with `vcovHAC` standard errors.

# %%
lags = lambda a, b, p="fdd": [p if k == 0 else f"{p}{k}" for k in range(a, b + 1)]
SR = sp.regress("pctc ~ fdd", data=fj)
sec15_1_SR = qs_hac(SR, fj, "pctc", ["fdd"])
DLM = sp.regress("pctc ~ " + " + ".join(lags(0, 6)), data=fj)
sec15_1_DLM = qs_hac(DLM, fj, "pctc", lags(0, 6))
print(pd.DataFrame({"b": sec15_1_DLM.params, "HAC se": sec15_1_DLM.std_errors}).round(4))

# %% [markdown]
# ## 15.3 Dynamic multipliers and cumulative dynamic multipliers
#
# R: the cumulative sums of the distributed-lag coefficients, and the same
# numbers (with their `vcovHAC` standard errors) as the coefficients of
# the regression on the current and five lagged *changes* of FDD and the
# sixth lag of its level.

# %%
cum_mult = DLM.params.drop("Intercept").cumsum()
print(cum_mult.round(4))
CM = sp.regress("pctc ~ " + " + ".join(lags(0, 5, "dfdd") + ["fdd6"]), data=fj)
sec15_3_cum = qs_hac(CM, fj, "pctc", lags(0, 5, "dfdd") + ["fdd6"])
print(pd.DataFrame({"b": sec15_3_cum.params, "HAC se": sec15_3_cum.std_errors}).round(4))

# %% [markdown]
# ## 15.4 HAC standard errors
#
# R: 100 observations of $Y = 0.5X + \varepsilon$ with MA(1) errors
# ($\theta = 0.5$; NumPy draws). The Newey–West standard error of the
# slope by hand, with the rule-of-thumb truncation $m = \lfloor 0.75\,T^{1/3}
# \rfloor = 3$ and the book's formula (the variance of $\hat\beta_1$ with
# $1/(N-2)$, times $\hat f_T = 1 + 2\sum_{j=1}^{m-1} \frac{m-j}{m}
# \tilde\rho_j$ with $\tilde\rho_j$ the uncentred autocorrelations of
# $v_t = (X_t - \bar X)\hat u_t$), and with
# `NeweyWest(lag = m - 1, prewhite = F, adjust = T)`.

# %%
rng = np.random.default_rng(1)
N = 100
e = rng.standard_normal(N + 1)
eps = e[1:] + 0.5 * e[:-1]
X = rng.uniform(1, 10, N)
hac = pd.DataFrame({"X": X, "Y": 0.5 * X + eps})
hac.to_csv(SIM / "ch15_hac.csv", index=False)
ols = sp.regress("Y ~ X", data=hac)
res = ols.residuals()
xd = X - X.mean()
v = xd * res
var_beta_hat = 1 / N * (1 / (N - 2) * np.sum(xd**2 * res**2)) / (1 / N * np.sum(xd**2)) ** 2
m = int(np.floor(0.75 * N ** (1 / 3)))
rho = np.array([v[j:] @ v[:-j] / (v @ v) for j in range(1, m)])
f_hat_T = 1 + 2 * np.sum((m - np.arange(1, m)) / m * rho)
sec15_4_by_hand = float(np.sqrt(var_beta_hat * f_hat_T))
sec15_4_nw = sp.regress("Y ~ X", data=hac, robust="hac", hac_lags=m - 1, hac_small=True)
print(f"by hand: {sec15_4_by_hand:.6f}; NeweyWest: {sec15_4_nw.std_errors['X']:.6f}")

# %% [markdown]
# ## 15.5 Estimation of dynamic causal effects with strictly exogenous regressors
#
# R: 500 observations of $Y_t = 0.1 X_t + 0.25 X_{t-1} + u_t$ with AR(1)
# errors ($\phi = 0.5$) and an AR(1) regressor ($\phi = 0.25$), NumPy draws
# (burn-in 100). The distributed-lag model with Newey–West standard errors
# whose lag is chosen by `bwNeweyWest` (Newey and West 1994, Bartlett
# kernel, no prewhitening): `sp.lrvar` with `bandwidth="newey-west"` on the
# sum of the slope scores, the weighting `bwNeweyWest` uses.

# %%
rng = np.random.default_rng(15)
burn = 100
ee, ex = rng.standard_normal(500 + burn), rng.standard_normal(501 + burn)
u, x = np.zeros(500 + burn), np.zeros(501 + burn)
for t in range(1, 500 + burn):
    u[t] = 0.5 * u[t - 1] + ee[t]
for t in range(1, 501 + burn):
    x[t] = 0.25 * x[t - 1] + ex[t]
u, x = u[burn:], x[burn:]
sim = pd.DataFrame({"X": x[1:], "Y": 0.1 * x[1:] + 0.25 * x[:-1] + u})
sim.to_csv(SIM / "ch15_dlm.csv", index=False)
for k in (1, 2):
    sim[f"X{k}"], sim[f"Y{k}"] = sim.X.shift(k), sim.Y.shift(k)

dlm0 = sp.regress("Y ~ X + X1", data=sim)
sc, _ = scores(dlm0, sim, "Y", ["X", "X1"])
nw = sp.lrvar(sc[["X", "X1"]].sum(axis=1), kernel="bartlett", bandwidth="newey-west", integer_lag=True,
              demean=False)
nw_lag = int(round(nw.bandwidth)) - 1
sec15_5_dlm = sp.regress("Y ~ X + X1", data=sim, robust="hac", hac_lags=nw_lag, hac_small=True)
print(f"Newey-West lag: {nw_lag}")
print(sec15_5_dlm.summary())
cg = sp.corrgram(pd.Series(dlm0.residuals()), lags=10)
plt.bar(cg.index, cg["AC"], color="steelblue")
plt.title("Sample autocorrelations of the DL model residuals")
plt.show()

# %% [markdown]
# R: the ADL(1,2) representation, OLS, and the dynamic effects implied by
# its coefficients ($\hat\beta_1 = \hat\delta_0$, $\hat\beta_2 =
# \hat\delta_1 + \hat\delta_0 \hat\phi_1$); the infeasible GLS estimator
# (quasi-differences with the true $\phi = 0.5$); the iterated
# Cochrane–Orcutt estimator (`orcutt::cochrane.orcutt`; `sp.prais(...,
# method="corc")`, Stata `prais, corc`).

# %%
sec15_5_adl = sp.regress("Y ~ Y1 + X + X1 + X2", data=sim)
b = sec15_5_adl.params
sec15_5_effects = scalars(beta1=b["X"], beta2=b["X1"] + b["X"] * b["Y1"])
print(sec15_5_effects.params)
q = sim.assign(Yq=sim.Y - 0.5 * sim.Y1, Xq=sim.X - 0.5 * sim.X1, X1q=sim.X1 - 0.5 * sim.X2)
sec15_5_iGLS = sp.regress("Yq ~ Xq + X1q", data=q)
print(sec15_5_iGLS.summary())
ytx = pd.DataFrame({"Y_t": sim.Y.to_numpy()[1:], "X_t": sim.X.to_numpy()[1:], "X_l1": sim.X.to_numpy()[:-1],
                    "t": np.arange(2, 501)})
sec15_5_corc = sp.prais("Y_t ~ X_t + X_l1", data=ytx, method="corc", time="t")
print(sec15_5_corc.summary())

# %% [markdown]
# R: `nlme::gls(Y_t ~ X_t + X_l1, correlation = corAR1())`, the regression
# with AR(1) errors by restricted maximum likelihood. Here (and in Stata,
# `arima ..., ar(1)`) by exact maximum likelihood; REML and ML differ
# slightly in finite samples (the book's $\hat\phi$ is 0.467 by REML).

# %%
ml = sp.arima(ytx.Y_t, order=(1, 0, 0), exog=ytx[["X_t", "X_l1"]], trend="c")
p = ml.params
PARITY_NOTES = {
    "sec15_5_ml": "Stata's arima stops at its default tolerance slightly short of the maximum "
                  "(log likelihood -697.6351410 against -697.6351404); with tolerance(1e-12) "
                  "nrtolerance(1e-12) it reaches StatsPAI's estimates to 1e-8.",
}
sec15_5_ml = scalars(X_t=p["X_t"], X_l1=p["X_l1"], intercept=p["const"], phi=p["ar.L1"], sigma2=p["sigma2"])
print(sec15_5_ml.params)

# %% [markdown]
# ## 15.6 Orange juice prices and cold weather
#
# R: the distributed-lag model with 18 lags (dynamic multipliers), the
# cumulative multipliers (18 lagged changes and the 18th lag of the level)
# with Newey–West standard errors with 7 and 14 lags (`prewhite = F`,
# no $n/(n-k)$), and with monthly dummies (the book's Table 15.1).
# StatsPAI lists the `C(month)` dummies first, so Stata's varlist starts
# with `i.month`.

# %%
DM = " + ".join(lags(0, 18))
CMf = " + ".join(lags(0, 17, "dfdd") + ["fdd18"])
sec15_6_DM = sp.regress(f"pctc ~ {DM}", data=fj, robust="hac", hac_lags=7)
sec15_6_CM1 = sp.regress(f"pctc ~ {CMf}", data=fj, robust="hac", hac_lags=7)
sec15_6_CM1_14 = sp.regress(f"pctc ~ {CMf}", data=fj, robust="hac", hac_lags=14)
sec15_6_CM2 = sp.regress(f"pctc ~ C(month) + {CMf}", data=fj, robust="hac", hac_lags=7)
print(sec15_6_DM.nobs)
tab = pd.DataFrame({"DM": sec15_6_DM.params.to_numpy()[1:20], "DM se": sec15_6_DM.std_errors.to_numpy()[1:20],
                    "CM": sec15_6_CM1.params.to_numpy()[1:20], "CM se(7)": sec15_6_CM1.std_errors.to_numpy()[1:20],
                    "CM se(14)": sec15_6_CM1_14.std_errors.to_numpy()[1:20]}, index=range(19))
print(tab.round(3))
print(sec15_6_CM2.params.filter(like="month").round(4))

# %% [markdown]
# R: `waldtest()` of the eleven monthly dummies with the Newey–West
# variance (7 lags): $F$ = Wald / 11.

# %%
sec15_6_F_season = sp.test(sec15_6_CM2, [f"C(month)[T.{k}] = 0" for k in range(2, 13)])
print(f"F = {sec15_6_F_season['statistic']:.4f}, p = {sec15_6_F_season['pvalue']:.4f}")

fig, axs = plt.subplots(1, 2, figsize=(10, 3.5))
for ax, m_, t_ in ((axs[0], sec15_6_DM, "Dynamic Effects of a FDD on Orange Juice Prices"),
                   (axs[1], sec15_6_CM1, "Dynamic Cumulative Multipliers")):
    b_, s_ = m_.params.to_numpy()[1:], m_.std_errors.to_numpy()[1:]
    ax.plot(range(19), b_, color="steelblue")
    ax.plot(range(19), b_ - 1.96 * s_, color="darkred")
    ax.plot(range(19), b_ + 1.96 * s_, color="darkred")
    ax.axhline(0, ls="--")
    ax.set_title(t_, fontsize=9)
plt.tight_layout()
plt.show()

# %% [markdown]
# R: the cumulative multipliers on three subsamples (1950–1966, 1967–1983,
# 1984–2000; the lags may reach back before a subsample starts, and the
# first one begins in 1951:7, when 18 lags are available).

# %%
for a, z in (("1950-01", "1966-12"), ("1967-01", "1983-12"), ("1984-01", "2000-12")):
    globals()[f"sec15_6_CM{a[:4]}"] = sp.regress(f"pctc ~ {CMf}", data=fj[a:z])
for y_, c in ((1950, "steelblue"), (1967, "black"), (1984, "darkgreen")):
    plt.plot(range(19), globals()[f"sec15_6_CM{y_}"].params.to_numpy()[1:], color=c, label=str(y_))
plt.axhline(0, ls="--")
plt.legend()
plt.title("Cumulative Dynamic Multipliers for Different Subperiods")
plt.show()

# %% [markdown]
# R: the QLR test for a break in the distributed-lag model: for each date
# from the 15th to the 85th percentile of the sample, the Newey–West
# (7 lags) Wald $F$-statistic that a post-break dummy and its
# interactions with the 19 FDD terms are zero.

# %%
tm = fj.index.year + (fj.index.month - 1) / 12
taus = tm[round(612 / 100 * 15) - 1: round(612 / 100 * 85)]
inter = [f"D_{v}" for v in lags(0, 18)]
Fstats = np.empty(len(taus))
for i, tau in enumerate(taus):
    D = (tm > tau).astype(float)
    d = fj.assign(D=D, **{f"D_{v}": D * fj[v] for v in lags(0, 18)})
    m_ = sp.regress(f"pctc ~ D + {DM} + " + " + ".join(inter), data=d, robust="hac", hac_lags=7)
    Fstats[i] = sp.test(m_, ["D = 0"] + [f"{w} = 0" for w in inter])["statistic"]
sec15_6_qlr = scalars(QLR=Fstats.max(), date=taus[Fstats.argmax()])
print(f"QLR = {Fstats.max():.4f} at {taus[Fstats.argmax()]:.4f}")
