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
# # Chapter 16 — Linear Regression with Multiple Regressors
#
# Doğan and Taşpınar, *Introduction to Econometrics with Python*,
# [Chapter 16](https://osmdogan.github.io/Python_Book/Chapter6-MultipleRegression.html)
# (Stock and Watson, Chapter 6): omitted-variable bias in the test score
# regression, measures of fit, a simulation of the sampling distribution of
# the OLS estimators and the dummy variable trap, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch16.do`](stata/ch16.do).
#
# Original code for this chapter:
# [`Chapter6-MultipleRegression.qmd`](original/Chapter6-MultipleRegression.qmd)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.stats as stats
import statspai as sp
from dg_data import CACHE, read
from dgfit import scalars, summ

SIM = CACHE / "sim"
SIM.mkdir(parents=True, exist_ok=True)

# %% [markdown]
# ## Application to test scores and the student–teacher ratio

# %%
# Stata: import excel caschool.xlsx, firstrow
mydata = read("caschool.xlsx")

# Stata: summarize str el_pct testscr, detail
print(sp.sumstats(mydata, vars=["str", "el_pct", "testscr"], output="numeric",
                  stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"]))
sec16_1_summ = summ(mydata, ["str", "el_pct", "testscr"])

# Stata: correlate str el_pct testscr
C = mydata[["str", "el_pct", "testscr"]].corr()
print(C)
sec16_1_corr = scalars(str_el=C.loc["el_pct", "str"], str_testscr=C.loc["testscr", "str"],
                       el_testscr=C.loc["testscr", "el_pct"])

# %%
# Stata: regress testscr str / regress testscr str el_pct
sec16_2_m1 = sp.regress("testscr ~ str", data=mydata)
sec16_2_m2 = sp.regress("testscr ~ str + el_pct", data=mydata)
print(sp.regtable(sec16_2_m1, sec16_2_m2, model_labels=["Model 1", "Model 2"]))

# %% [markdown]
# ### The Frisch–Waugh theorem
#
# The book states the theorem in three steps; here they are with the data:
# the coefficient on `str` in Model 2 equals the slope of the regression of
# the part of `testscr` not explained by `el_pct` on the part of `str` not
# explained by `el_pct`.

# %%
# Stata: regress str el_pct / predict r_str, resid; the same for testscr;
#        regress r_testscr r_str, noconstant
# (the residuals have mean zero, so the intercept of step 3 is zero by construction)
fw = pd.DataFrame({
    "r_str": np.asarray(sp.regress("str ~ el_pct", data=mydata).residuals()),
    "r_testscr": np.asarray(sp.regress("testscr ~ el_pct", data=mydata).residuals()),
})
sec16_2_fwl = sp.regress("r_testscr ~ r_str - 1", data=fw)
print("Model 2:", sec16_2_m2.params["str"], " Frisch-Waugh:", sec16_2_fwl.params["r_str"])

# %% [markdown]
# ## Measures of fit
#
# The SER divides the sum of squared residuals by $n-k-1$, where $k$ is the
# number of regressors. The book's code sets `k = result2.k_constant`, which
# in statsmodels is 1 (the model *has* a constant), not the number of
# regressors (2). Its SER and $\bar R^2$ for Model 2 therefore divide by 418
# instead of 417 (SER 14.447 instead of 14.464; $\bar R^2$ 0.4251 instead
# of 0.4237). Below, $k$ comes from the fit (`df_resid` = $n-k-1$), as
# Stata's `e(rmse)` and `e(r2_a)`.

# %%
ser = lambda m: np.sqrt((np.asarray(m.residuals()) ** 2).sum() / m.df_resid)
sec16_3_ser = scalars(ser1=ser(sec16_2_m1), ser2=ser(sec16_2_m2))
print(f"The SER for Model 1 is: {ser(sec16_2_m1):.1f}; for Model 2: {ser(sec16_2_m2):.1f}")

m = sec16_2_m2
SSR = (np.asarray(m.residuals()) ** 2).sum()
fit_measures = pd.Series({"SER": ser(m), "RMSE": np.sqrt(SSR / m.nobs), "R^2": m.r2, "Adj.R^2": m.r2_adj})
sec16_3_fit = scalars(ser=fit_measures["SER"], rmse=fit_measures["RMSE"], r2=m.r2, r2a=m.r2_adj)
print(fit_measures)

# %% [markdown]
# ## Properties of the OLS estimators: a simulation
#
# 10,000 samples of $n = 100$ from $Y = 0.5 + 1.5X_1 + X_2 + u$, with
# $(X_1, X_2)$ bivariate normal and $u \sim t_3$, drawn with the book's seed
# and calls. The samples are written to the data cache for the Stata run;
# the parity check compares the mean and standard deviation of the 10,000
# estimates of each coefficient.

# %%
n, n_simulations = 100, 10000
coefs = np.zeros((n_simulations, 3))
np.random.seed(15)
samples = []
for i in range(n_simulations):
    X = stats.multivariate_normal.rvs(mean=[2, 1.5], cov=[[5, 1.5], [1.5, 5]], size=n)
    u = np.random.standard_t(df=3, size=n)
    Y = 0.5 + 1.5 * X[:, 0] + 1 * X[:, 1] + u
    d = pd.DataFrame({"X1": X[:, 0], "X2": X[:, 1], "Y": Y})
    # Stata: regress Y X1 X2 (inside mcrun14, one replication at a time)
    coefs[i] = sp.regress("Y ~ X1 + X2", data=d).params[["Intercept", "X1", "X2"]].to_numpy()
    samples.append(d)
pd.concat(samples).to_csv(SIM / "ch16_samples.csv", index=False, float_format="%.17g")

sec16_4_sim = scalars(**{f"{s}_b{j}": f(coefs[:, j]) for j in range(3)
                         for s, f in (("mean", np.mean), ("sd", lambda v: np.std(v, ddof=1)))})
print(pd.DataFrame({"mean": coefs.mean(0), "sd": coefs.std(0, ddof=1)},
                   index=["b0", "b1", "b2"]).round(4))

# %%
fig = plt.figure(figsize=(8, 7))
limits = [(-0.5, 1.5), (1.2, 1.8), (0.6, 1.4)]
for j in range(3):
    ax = fig.add_subplot(2, 2, j + 1)
    ax.hist(coefs[:, j], bins=50, density=True, color="steelblue", alpha=0.6)
    ax.axvline(coefs[:, j].mean(), color="black", linestyle="dashed", linewidth=1, label="Mean")
    ax.set(xlabel=rf"$\hat{{\beta}}_{j}$", ylabel="Density", xlim=limits[j])
    ax.legend(frameon=False)
kde = stats.gaussian_kde(coefs[:, 1:].T)
xg, yg = np.meshgrid(np.linspace(1.2, 1.8, 100), np.linspace(0.6, 1.4, 100))
zg = kde(np.vstack([xg.ravel(), yg.ravel()])).reshape(xg.shape)
ax4 = fig.add_subplot(224, projection="3d")
ax4.plot_surface(xg, yg, zg, cmap="coolwarm", edgecolor="none", alpha=0.85)
ax4.set(xlabel=r"$\hat{\beta}_1$", ylabel=r"$\hat{\beta}_2$", xticks=[], yticks=[], zticks=[])
ax4.view_init(elev=30, azim=220)
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Multicollinearity: the dummy variable trap

# %%
# Stata: import excel ch8_cps.xlsx, firstrow
cps = read("ch8_cps.xlsx")
print(sp.sumstats(cps, vars=list(cps.columns), output="numeric",
                  stats=["n", "mean", "sd", "min", "p25", "p50", "p75", "max"]))
sec16_5_summ = summ(cps, list(cps.columns))

# Stata: regress ahe yrseduc female northeast midwest south
sec16_5_ols = sp.regress("ahe ~ yrseduc + female + northeast + midwest + south", data=cps)
print(sp.regtable(sec16_5_ols, model_labels=["Model 3"]))

# %% [markdown]
# With all four regional dummies and a constant the regressors are perfectly
# collinear, and one of them has to go. StatsPAI drops the last one in the
# formula (`west`), which gives Model 3 again. Stata's `regress` happens to
# drop `midwest` here, so its region coefficients are measured against the
# Midwest instead of the West. The two fits are the same model in another
# parametrization: the parity check compares what does not depend on the
# base category (the coefficients on `yrseduc` and `female`, $R^2$, the SER,
# and the Northeast–South gap).

# %%
# Stata: regress ahe yrseduc female northeast midwest south west
trap = sp.regress("ahe ~ yrseduc + female + northeast + midwest + south + west", data=cps)
print(trap.params)
sec16_6_trap = scalars(yrseduc=trap.params["yrseduc"], female=trap.params["female"],
                       ne_minus_south=trap.params["northeast"] - trap.params["south"],
                       r2=trap.r2, ser=np.sqrt((np.asarray(trap.residuals()) ** 2).sum() / trap.df_resid))
