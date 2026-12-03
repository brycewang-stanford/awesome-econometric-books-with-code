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
# # Chapter 11 — Modeling Probabilities
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 11, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case studies *Does smoking pose a health risk?* (SHARE, Europeans aged 50–60
# who were healthy in 2011) and *Are Australian weather forecasts well
# calibrated?* (Darwin airport). The authors' code:
# [`ch11-smoking-health-risk.do`](original/ch11-smoking-health-risk/ch11-smoking-health-risk.do),
# [`ch11-australia-rainfall-predict.do`](original/ch11-australia-rainfall-predict/ch11-australia-rainfall-predict.do).
# Stata reference: [`stata/ch11.do`](stata/ch11.do).
#
# Linear probability models are `sp.regress`, logit and probit are
# `sp.logit` / `sp.probit`, and the average marginal effects of
# `margins, dydx()` are `sp.margins`.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bkfit import Fit, bystats, counts, cut_at, mg, scalars, stata_order, stats, xtile

# %% [markdown]
# ## Case study 11.1 — Does smoking pose a health risk?
#
# Data preparation, after the authors' do-file: *healthy* is self-rated
# health good or better; *stays healthy* is being healthy in wave 6 (2015)
# among those healthy in wave 4 (2011).

# %%
share = read("share-health.csv")
# healthy = sphus==1 | sphus==2 if sphus>0 & sphus<=5; drop if healthy==.
share = share[(share["sphus"] > 0) & (share["sphus"] <= 5)].copy()
share["healthy"] = share["sphus"].isin([1, 2]).astype(int)
share["baseline"] = (share["wave"] == 4).astype(int)
share["endline"] = (share["wave"] == 6).astype(int)
# temp = healthy==1 if endline==1; egen stayshealthy = max(temp), by(mergeid)
temp = share["healthy"].where(share["endline"] == 1)
share["stayshealthy"] = temp.groupby(share["mergeid"]).transform("max")
share = share[share["stayshealthy"].isin([0, 1])]
share = share[(share["baseline"] == 1) & (share["age"] >= 50) & (share["age"] <= 60) & (share["healthy"] == 1)].copy()
share["smoking"] = share["smoking"].replace(5, 0)
share = share[share["smoking"].isin([0, 1])]
share["ever_smoked"] = share["ever_smoked"].replace(5, 0)
share = share[share["ever_smoked"].isin([0, 1])].copy()
share["eduyears"] = share["eduyears_mod"].where(share["eduyears_mod"] >= 0)
share["exerc"] = (share["br015"] == 1).astype(float).where(share["br015"] > 0)
share["bmi"] = share["bmi"].where(share["bmi"] >= 0)
share["income10"] = share["income_pct_w4"]
share["married"] = share["mar_stat"].isin([1, 2]).astype(int)
summ_vars = ["stayshealthy", "smoking", "ever_smoked", "female", "age", "income10", "eduyears", "bmi", "exerc"]
ex11_1_summ_all = scalars(**{f"{s}_{v}": stats(share[v], s).params[s] for v in summ_vars
                             for s in ("N", "mean", "sd", "min", "max")})

# %%
# drop if bmi==. | eduyears==. | exerc==.
share = share.dropna(subset=["bmi", "eduyears", "exerc"]).copy()
ex11_1_summ = scalars(**{f"{s}_{v}": stats(share[v], s).params[s] for v in summ_vars
                         for s in ("N", "mean", "sd", "min", "max")})
ex11_1_country = counts(share["country"])
print(share[summ_vars].describe().T.round(3))

# %%
# regress stayshealthy smoking, robust; regress stayshealthy smoking ever_smoked, robust
ex11_1_lpm1 = sp.regress("stayshealthy ~ smoking", data=share, robust="hc1")
ex11_1_lpm2 = sp.regress("stayshealthy ~ smoking + ever_smoked", data=share, robust="hc1")
print(sp.esttab(ex11_1_lpm1, ex11_1_lpm2))

# %% [markdown]
# Piecewise linear splines (`mkspline`): education with knots at 8 and 18
# years, BMI with a knot at 35.

# %%
def mkspline(x, knots):
    """Stata's ``mkspline v1 k1 v2 k2 ... vn = x``: the pieces of x between
    the knots (each piece counts from the knot below it)."""
    pieces = [np.minimum(x, knots[0])]
    for lo, hi in zip(knots, [*knots[1:], np.inf]):
        pieces.append(np.clip(x, lo, hi) - lo)
    return pieces


def add_splines(df, edu_knots):
    df = df.copy()
    df["eduy_08"], df["eduy_818"], df["eduy_18p"] = mkspline(df["eduyears"], edu_knots)
    df["bmi_1635"], df["bmi_3545"] = mkspline(df["bmi"], [35])
    return df


share = add_splines(share, [8, 18])
rhs = ("smoking + ever_smoked + female + age + eduy_08 + eduy_818 + eduy_18p"
       " + income10 + bmi_1635 + bmi_3545 + exerc + C(country)")
xvars = [t.strip() for t in rhs.split("+")][:-1]

# regress stayshealthy smoking ... exerc i.country, robust
lpm = sp.regress(f"stayshealthy ~ {rhs}", data=share, robust="hc1")
ex11_1_lpm = stata_order(lpm, rhs)
share["p_lpm"] = np.asarray(lpm.predict(share), float)
ex11_1_p_lpm = stats(share["p_lpm"], "N", "mean", "sd", "min", "max", "p1", "p5", "p25", "p50", "p75", "p95", "p99")
print(ex11_1_lpm.params[xvars].round(4))

# %%
# xtile q100_lpm = p_lpm, nquantiles(100): who is in the top and the bottom percentile
share["q100_lpm"] = xtile(share["p_lpm"], 100)
desc = ["smoking", "ever_smoked", "female", "age", "eduyears", "income10", "bmi", "exerc"]
ex11_1_top = scalars(**{f"{s}_{v}": stats(share.loc[share.q100_lpm == 100, v], s).params[s]
                        for v in desc for s in ("N", "mean")})
ex11_1_bottom = scalars(**{f"{s}_{v}": stats(share.loc[share.q100_lpm == 1, v], s).params[s]
                           for v in desc for s in ("N", "mean")})
print(share.loc[share.q100_lpm == 100, desc].mean().round(2))

# %% [markdown]
# Logit and probit, coefficients and average marginal effects.

# %%
logit = sp.logit(f"stayshealthy ~ {rhs}", data=share)
ex11_1_logit = stata_order(logit, rhs)
share["p_logit"] = np.asarray(logit.predict(share), float)
ex11_1_p_logit = stats(share["p_logit"], "N", "mean", "sd", "min", "max", "p1", "p50", "p99")
# margins, dydx(smoking ... exerc) post
ex11_1_logit_me = mg(sp.margins(logit, share, variables=xvars))

probit = sp.probit(f"stayshealthy ~ {rhs}", data=share)
ex11_1_probit = stata_order(probit, rhs)
share["p_probit"] = np.asarray(probit.predict(share), float)
ex11_1_p_probit = stats(share["p_probit"], "N", "mean", "sd", "min", "max", "p1", "p50", "p99")
ex11_1_probit_me = mg(sp.margins(probit, share, variables=xvars))
print(pd.DataFrame({"LPM": ex11_1_lpm.params[xvars], "logit": ex11_1_logit.params[xvars],
                    "logit AME": ex11_1_logit_me.params[xvars], "probit": ex11_1_probit.params[xvars],
                    "probit AME": ex11_1_probit_me.params[xvars]}).round(3))

# %% [markdown]
# Predicted probabilities by outcome, and the fit of the models.

# %%
base = sp.regress("stayshealthy ~ smoking", data=share)
share["p_lpmbase"] = np.asarray(base.predict(share), float)
preds = ["p_lpmbase", "p_lpm", "p_logit", "p_probit"]
# table stayshealthy, statistic(mean ...) and statistic(median ...)
ex11_1_pred_mean = scalars(**{f"{y}_{p}": share.loc[share.stayshealthy == y, p].mean()
                              for y in (0, 1) for p in preds})
ex11_1_pred_median = scalars(**{f"{y}_{p}": stats(share.loc[share.stayshealthy == y, p], "p50").params["p50"]
                                for y in (0, 1) for p in preds})
print(share.groupby("stayshealthy")[preds].mean().round(3))

# %%
# Calibration: egen p_bins = cut(p), at(0 0.2(0.05)0.85 1.05)
# (numlist steps are the decimal values: 0.3 is 3 / 10, not 0.1 * 3 = 0.30000000000000004)
at = [0, *((4 + i) / 20 for i in range(14)), 1.05]
for p in ("p_lpm", "p_logit"):
    share[f"{p}_bins"] = cut_at(share[p], at)
ex11_1_calib_lpm = bystats(share, "p_lpm", "p_lpm_bins", "min", "max", "mean", "N")
ex11_1_calib_lpm_y = bystats(share, "stayshealthy", "p_lpm_bins", "mean")
ex11_1_calib_logit = bystats(share, "p_logit", "p_logit_bins", "min", "max", "mean", "N")
ex11_1_calib_logit_y = bystats(share, "stayshealthy", "p_logit_bins", "mean")

fig, ax = plt.subplots(figsize=(5, 5))
cal = share.groupby("p_logit_bins").agg(p=("p_logit", "mean"), y=("stayshealthy", "mean"))
ax.plot(cal["p"], cal["y"], "o-", label="logit")
ax.plot([0, 1], [0, 1], color="grey", lw=0.8)
ax.set(xlabel="Predicted probability", ylabel="Proportion staying healthy", xlim=(0, 1), ylim=(0, 1))
plt.show()

# %%
# Goodness of fit: R-squared, Brier score, pseudo R-squared, mean log-likelihood
y = share["stayshealthy"]
var_y = y.var(ddof=1)
fit = {"R2_lpm": sp.regress(f"stayshealthy ~ {rhs}", data=share).r2}
for m in ("lpm", "logit", "probit"):
    p = share[f"p_{m}"]
    fit[f"brier_{m}"] = ((y - p) ** 2).mean()
    if m != "lpm":
        fit[f"r2_{m}"] = 1 - fit[f"brier_{m}"] / var_y
    logl = y * np.log(p) + (1 - y) * np.log(1 - p)   # missing where an LPM prediction is outside (0, 1)
    fit[f"logl_{m}"] = logl.mean()
fit["pseudoR2_logit"] = logit.diagnostics["Pseudo R-squared"]
fit["pseudoR2_probit"] = probit.diagnostics["Pseudo R-squared"]
ex11_1_fit = scalars(**fit)
print(pd.Series(fit).round(4))

# %% [markdown]
# The same logit and probit with the education knots at 8 and 16 years (the
# authors' illustration of the link functions).

# %%
share2 = add_splines(share, [8, 16])
ex11_1_logit16 = stata_order(sp.logit(f"stayshealthy ~ {rhs}", data=share2), rhs)
ex11_1_probit16 = stata_order(sp.probit(f"stayshealthy ~ {rhs}", data=share2), rhs)

# %% [markdown]
# ## Case study 11.2 — Are Australian weather forecasts well calibrated?
#
# Two-day-ahead (39 hours before the start of the day) forecasts of the
# probability of rain at Darwin airport, grouped into bins of 0.1.

# %%
rain = read("rainfall_australia.csv")
rain.columns = rain.columns.str.lower()          # import delimited lower-cases the names
rain = rain[rain["station_name"] == "DARWIN AIRPORT"]
ex11_2_horizons = counts(rain["bd_fc_before_start"])
rain = rain[rain["bd_fc_before_start"] == 39].copy()
ex11_2_summ = scalars(**{f"{s}_{v}": stats(rain[v], s).params[s] for v in ("prob", "daily_sum")
                         for s in ("N", "mean", "sd", "min", "max")})
rain["rain_prob_fc"] = rain["prob"] / 100
rain["rain"] = rain["daily_sum"]
# egen bin = cut(rain_prob_fc), at(0(0.1)1); replace bin = bin + 0.05; replace bin = 0 if rain_prob_fc==0
rain["bin"] = cut_at(rain["rain_prob_fc"], [i / 10 for i in range(11)]) + 0.05
rain.loc[rain["rain_prob_fc"] == 0, "bin"] = 0
ex11_2_bins = bystats(rain, "rain_prob_fc", "bin", "min", "max", "N")
# collapse rain rain_prob_fc, by(bin)
ex11_2_calib = bystats(rain, "rain", "bin", "mean")
ex11_2_calib_fc = bystats(rain, "rain_prob_fc", "bin", "mean")
cal = rain.groupby("bin")[["rain_prob_fc", "rain"]].mean()
print(cal.round(3))

fig, ax = plt.subplots(figsize=(5, 5))
ax.plot(cal["rain_prob_fc"], cal["rain"], "o-")
ax.plot([0, 1], [0, 1], color="grey", lw=0.8)
ax.set(xlabel="Predicted probability of rain", ylabel="Proportion of days with rain", xlim=(0, 1), ylim=(0, 1))
plt.show()

# %%
PARITY_NOTES = {}
