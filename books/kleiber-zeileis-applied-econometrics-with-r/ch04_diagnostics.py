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
# # Chapter 4 — Diagnostics and Alternative Methods of Regression
#
# Kleiber and Zeileis, *Applied Econometrics with R* (2008), Chapter 4, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). R code:
# `demo("Ch-Validation", package = "AER")`; Stata reference:
# [`stata/ch04.do`](stata/ch04.do).
#
# Regression diagnostics and influence measures, diagnostic tests,
# heteroskedasticity- and autocorrelation-robust standard errors, resistant
# regression and quantile regression.
#
# Original code for this chapter:
# [`Ch-Validation.R`](original/demo/Ch-Validation.R)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from kz_data import load
from kzfit import Fit, scalars

# %% [markdown]
# ## 4.1 Regression diagnostics
#
# Per capita expenditure on public schools and per capita income by US
# state, 1979 (`PublicSchools`, Wisconsin's missing expenditure dropped).

# %%
ps = load("PublicSchools").dropna()
ps["Income"] = ps["Income"] / 10000
# Stata: regress Expenditure Income
ps_lm = sp.regress("Expenditure ~ Income", data=ps)
sec4_1_ps_lm = ps_lm
print(ps_lm.summary())

# %% [markdown]
# Leverage and the influence measures of `influence.measures()`:
# `sp.influence_measures` gives the same statistics as Stata's `predict`
# after `regress` (`dfbeta` is R's scaled `dfbetas`).

# %%
im = sp.influence_measures(ps_lm)
im.index = ps.index
print(im[["leverage", "cooksd", "dfits", "covratio"]].round(4).head())


def by_state(col):
    v = im[col].to_numpy()
    return Fit(pd.Series(v, index=ps.index), pd.Series(0.0, index=ps.index))


# Stata: predict, leverage / cooksd / dfits / covratio; dfbeta
sec4_1_hat = by_state("leverage")
sec4_1_cooksd = by_state("cooksd")
sec4_1_dffit = by_state("dfits")
sec4_1_covratio = by_state("covratio")
sec4_1_dfbeta = by_state("dfbeta_Income")

# %%
# R: which(ps_hat > 3 * mean(ps_hat))
print(ps.index[im["leverage"] > 3 * im["leverage"].mean()].tolist())

# %% [markdown]
# R flags an observation as influential (`influence.measures()$is.inf`)
# when any of: |dfbetas| > 1, |dffit| > 3 sqrt(k/(n - k)),
# |1 - covratio| > 3k/(n - k), the F(k, n - k) probability of Cook's
# distance > 0.5, or hat > 3k/n. Refit without them.

# %%
n, k = len(ps), 2
from scipy import stats

inf = ((im[["dfbeta_Intercept", "dfbeta_Income"]].abs() > 1).any(axis=1)
       | (im["dfits"].abs() > 3 * np.sqrt(k / (n - k)))
       | ((1 - im["covratio"]).abs() > 3 * k / (n - k))
       | (stats.f.cdf(im["cooksd"], k, n - k) > 0.5)
       | (im["leverage"] > 3 * k / n))
print(ps.index[inf].tolist())
# Stata: regress Expenditure Income if !influential
sec4_1_ps_noinf = sp.regress("Expenditure ~ Income", data=ps[~inf])
print(sec4_1_ps_noinf.params)

fig, ax = plt.subplots()
ax.scatter(ps["Income"], ps["Expenditure"], s=10)
g = np.linspace(ps["Income"].min(), ps["Income"].max(), 20)
ax.plot(g, ps_lm.params.iloc[0] + ps_lm.params.iloc[1] * g, "k-")
ax.plot(g, sec4_1_ps_noinf.params.iloc[0] + sec4_1_ps_noinf.params.iloc[1] * g, "k--")
for s in ps.index[inf]:
    ax.annotate(s, (ps.loc[s, "Income"], ps.loc[s, "Expenditure"]))
plt.show()

# %% [markdown]
# ## 4.2 Diagnostic tests
#
# The journals regression again.

# %%
J = load("Journals")
journals = J[["subs", "price"]].copy()
journals["citeprice"] = J["price"] / J["citations"]
journals["age"] = 2000 - J["foundingyear"]
journals["lsubs"] = np.log(journals["subs"])
journals["lciteprice"] = np.log(journals["citeprice"])
journals["lciteprice2"] = journals["lciteprice"] ** 2
jour_lm = sp.regress("lsubs ~ lciteprice", data=journals)

# %% [markdown]
# **Heteroskedasticity.** `bptest()` is the studentized (Koenker)
# Breusch–Pagan test, Stata's `estat hettest varlist, iid`.

# %%
# Stata: estat hettest lciteprice, iid
sec4_2_bp = sp.estat(jour_lm, "hettest", print_results=False)
# R: bptest(jour_lm, ~ log(citeprice) + I(log(citeprice)^2)); Stata: estat hettest lciteprice lciteprice2, iid
sec4_2_bp2 = sp.estat(jour_lm, "hettest", variables=journals[["lciteprice", "lciteprice2"]].to_numpy(),
                      print_results=False)
print(sec4_2_bp["statistic"], sec4_2_bp2["statistic"])

# %% [markdown]
# The Goldfeld–Quandt test ordered by `citeprice`, splitting the sample in
# half (R: `gqtest(jour_lm, order.by = ~ citeprice, data = journals)`;
# StatsPAI: `sp.gqtest`). Stata has no command for it: the do-file runs the
# two `regress` fits on the sorted halves.

# %%
# Stata: regress on each half of the data sorted by citeprice; ratio of e(rss)/e(df_r)
gq = sp.gqtest(jour_lm, order_by=journals["citeprice"].to_numpy())
sec4_2_gq = gq["statistic"]
print(gq)
rss = lambda f: float(np.sum(np.asarray(f.residuals()) ** 2))

# %% [markdown]
# **Functional form.** RESET with the squared and cubed fitted values
# (`resettest`), the rainbow test and the Harvey–Collier test, both with the
# observations ordered by the age of the journal.

# %%
# Stata: regress lsubs lciteprice yhat2 yhat3; test yhat2 yhat3
sec4_2_reset = sp.estat(jour_lm, "reset", powers=3, print_results=False)
print(sec4_2_reset["statistic"])

# %%
# R: raintest(jour_lm, order.by = ~ age): the middle half of the sample
oa = journals.sort_values("age", kind="mergesort").reset_index(drop=True)
nobs = len(oa)
n1 = int(np.floor(0.5 * nobs))
start = int(np.ceil(np.quantile(np.arange(1, nobs + 1), 0.25)))
mid = oa.iloc[start - 1:start - 1 + n1]
fm = sp.regress("lsubs ~ lciteprice", data=mid)
sec4_2_rain = ((rss(jour_lm) - rss(fm)) / (nobs - n1)) / (rss(fm) / (n1 - 2))
print("Rain =", sec4_2_rain)

# %%
# R: harvtest(jour_lm, order.by = ~ age): t test on the recursive residuals
X = np.column_stack([np.ones(nobs), oa["lciteprice"]])
y = oa["lsubs"].to_numpy()
w = []
for r in range(2, nobs):
    Xr, yr = X[:r], y[:r]
    XtXi = np.linalg.inv(Xr.T @ Xr)
    b = XtXi @ Xr.T @ yr
    w.append((y[r] - X[r] @ b) / np.sqrt(1 + X[r] @ XtXi @ X[r]))
w = np.array(w)
sec4_2_harvey = abs(np.sqrt(nobs - 2) * w.mean() / w.std(ddof=1))
print("HC =", sec4_2_harvey)

# %% [markdown]
# **Autocorrelation.** The consumption function with a distributed lag.

# %%
usm = load("USMacroG")
usm["L_dpi"] = usm["dpi"].shift(1)
consump1 = sp.regress("consumption ~ dpi + L_dpi", data=usm)
# Stata: estat dwatson
sec4_2_dw = sp.estat(consump1, "dwatson", print_results=False)
# Stata: predict u, residuals; wntestq u, lags(1)
lb = sp.ljungbox(np.asarray(consump1.residuals()), lags=1)
sec4_2_ljungbox = float(lb["statistic"].iloc[0])
# Stata: estat bgodfrey, lags(1)
sec4_2_bg = sp.estat(consump1, "bgodfrey", lags=1, print_results=False)
print(sec4_2_dw["statistic"], sec4_2_ljungbox, sec4_2_bg["statistic"])

# %% [markdown]
# ## 4.3 Robust standard errors and tests
#
# `vcovHC(type = "HC0" ... "HC4")`. Stata's `regress` has HC1–HC3
# (`vce(robust)`, `vce(hc2)`, `vce(hc3)`); HC0 and HC4 are computed in
# Mata for the reference run.

# %%
hc = {t: sp.regress("lsubs ~ lciteprice", data=journals, robust=t) for t in ["hc0", "hc1", "hc2", "hc3", "hc4"]}
print(pd.DataFrame({"const": jour_lm.std_errors} | {t: r.std_errors for t, r in hc.items()}).T)
sec4_3_hc0, sec4_3_hc1, sec4_3_hc2, sec4_3_hc3, sec4_3_hc4 = hc.values()

# %% [markdown]
# Quadratic in income for the school expenditures: the F test, and the
# Wald test with the HC4 covariance (`waldtest(..., vcov = vcovHC(ps_lm2,
# type = "HC4"))`).

# %%
ps["Income2"] = ps["Income"] ** 2
ps_lm2 = sp.regress("Expenditure ~ Income + Income2", data=ps)
sec4_3_ps_lm2 = ps_lm2
# Stata: test Income2
sec4_3_anova = sp.test(ps_lm2, "Income2 = 0")
ps_lm2_hc4 = sp.regress("Expenditure ~ Income + Income2", data=ps, robust="hc4")
sec4_3_ps_lm2_hc4 = ps_lm2_hc4
sec4_3_wald_hc4 = sp.test(ps_lm2_hc4, "Income2 = 0")
print(sec4_3_anova["statistic"], sec4_3_wald_hc4["statistic"])

# %% [markdown]
# **HAC standard errors.** The book's `kernHAC()` (quadratic spectral
# kernel, Andrews bandwidth) and `NeweyWest()` (Newey–West bandwidth) both
# prewhiten the scores with a VAR(1) by default. StatsPAI 1.48.0 computes
# both (`hac_kernel="qs", hac_bandwidth="andrews", hac_prewhite=1` and
# `hac_lags="nw1994", hac_prewhite=1`, R sandwich's numbers), but Stata has
# no prewhitened HAC estimator, so they are shown, not compared. Compared:
# the Newey–West estimator at StatsPAI's default lag,
# `floor(4 (T/100)^(2/9))` = 4, which Stata's `newey, lag(4)` computes.

# %%
lag = int(np.floor(4 * (consump1.nobs / 100) ** (2 / 9)))
# Stata: newey consumption dpi L.dpi, lag(4)
sec4_3_newey = sp.regress("consumption ~ dpi + L_dpi", data=usm, robust="newey", hac_lags=lag)
print(lag)
# R: kernHAC(consump1); NeweyWest(consump1) (not compared: no Stata counterpart)
kern_hac = sp.regress("consumption ~ dpi + L_dpi", data=usm, robust="hac", hac_kernel="qs",
                      hac_bandwidth="andrews", hac_prewhite=1)
nw_auto = sp.regress("consumption ~ dpi + L_dpi", data=usm, robust="hac", hac_lags="nw1994", hac_prewhite=1)
print(pd.DataFrame({"SE": consump1.std_errors, "NW(4)": sec4_3_newey.std_errors,
                    "kernHAC": kern_hac.std_errors, "NeweyWest": nw_auto.std_errors}).T)

# %% [markdown]
# ## 4.4 Resistant regression
#
# The Solow model for 22 OECD countries by OLS. The book's resistant fit
# needs least trimmed squares (`MASS::lqs`) and the minimum covariance
# determinant (`cov.rob`); StatsPAI has neither, so only the OLS fit is
# reproduced.

# %%
oecd = load("OECDGrowth")
oecd["lgrowth"] = np.log(oecd["gdp85"] / oecd["gdp60"])
oecd["lgdp60"] = np.log(oecd["gdp60"])
oecd["linvest"] = np.log(oecd["invest"])
oecd["lpop"] = np.log(oecd["popgrowth"] + 0.05)
# Stata: regress lgrowth lgdp60 linvest lpop
sec4_4_solow = sp.regress("lgrowth ~ lgdp60 + linvest + lpop", data=oecd)
print(sec4_4_solow.summary())

# %% [markdown]
# ## 4.5 Quantile regression
#
# Median (LAD) and quartile regressions of the CPS 1988 wage equation.
# Coefficients are the book's; standard errors are those of Stata's `qreg`
# (`quantreg` uses the Hendricks–Koenker sandwich, `se = "nid"`, for
# n > 1000). The book's `anova(cps_rq25, cps_rq75)` Wald test of equal
# slopes needs the joint covariance of two quantiles, which neither
# `sp.qreg` nor Stata's `qreg` gives without bootstrapping (`sqreg`); it is
# not reproduced.

# %%
CPS1988 = load("CPS1988")
CPS1988["lwage"] = np.log(CPS1988["wage"])
CPS1988["exper2"] = CPS1988["experience"] ** 2
cps_f = "lwage ~ experience + exper2 + education"
# Stata: qreg lwage experience exper2 education
sec4_5_lad = sp.qreg(CPS1988, formula=cps_f, quantile=0.5)
sec4_5_rq25 = sp.qreg(CPS1988, formula=cps_f, quantile=0.25)
sec4_5_rq75 = sp.qreg(CPS1988, formula=cps_f, quantile=0.75)
print(pd.DataFrame({t: r.params for t, r in [(0.25, sec4_5_rq25), (0.5, sec4_5_lad), (0.75, sec4_5_rq75)]}))

# %%
# R: rq(cps_f, tau = seq(0.05, 0.95, by = 0.05)): the coefficients, plotted
taus = np.round(np.arange(0.05, 0.951, 0.05), 2)
big = {t: sp.qreg(CPS1988, formula=cps_f, quantile=float(t)) for t in taus}
coefs = pd.DataFrame({t: r.params for t, r in big.items()}).T
# Stata order of e(b): the slopes, then the constant
cols = ["experience", "exper2", "education", "Intercept"]
sec4_5_rqbig = scalars(**{f"{v}_q{int(round(t * 100))}": coefs.loc[t, v] for t in taus for v in cols})
fig, axes = plt.subplots(2, 2, figsize=(8, 6))
for ax, v in zip(axes.flat, coefs.columns):
    ses = np.array([big[t].std_errors[v] for t in taus])
    ax.fill_between(taus, coefs[v] - 1.96 * ses, coefs[v] + 1.96 * ses, color="lightgrey")
    ax.plot(taus, coefs[v], "k.-")
    ax.set_title(v)
plt.tight_layout()
plt.show()

