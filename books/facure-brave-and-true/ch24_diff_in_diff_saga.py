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
# # Chapter 24 — The Difference-in-Differences Saga
#
# Facure, *Causal Inference for the Brave and True*,
# [Chapter 24](https://matheusfacure.github.io/python-causality-handbook/24-The-Diff-in-Diff-Saga.html),
# with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch24.do`](stata/ch24.do).
#
# Simulated app installs for 100 cities over 92 days, with treatment
# starting on different dates (staggered adoption). Two-way fixed effects
# (`installs ~ treat + C(unit) + C(date)` in `smf.ols`) is
# `sp.feols("installs ~ treat | unit + date")` (Stata
# `reghdfe installs treat, absorb(unit date)`). It recovers a constant
# effect, and is biased when the effect grows over time, because already
# treated units serve as controls. A model with one effect per cohort and
# date fixes it.
#
# The three simulated panels (`np.random.seed(1)`) are written to the data
# cache, with the date and the cohort as day numbers (days since the first
# date; the never-treated cohort, 2022-01-01, is day 245 or 231), and the
# do-file reads them.
#
# Original code for this chapter:
# [`24-The-Diff-in-Diff-Saga.ipynb`](original/causal-inference-for-the-brave-and-true/24-The-Diff-in-Diff-Saga.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from fb_data import save_sim
from fbfit import scalars, slope


def simulate(start, end, cohorts, y0, y1, extra=True):
    date = pd.date_range(start, end, freq="D")
    units = range(1, 100 + 1)
    np.random.seed(1)
    cols = dict(
        date=np.tile(date, len(units)),
        unit=np.repeat(units, len(date)),
        cohort=np.repeat(np.random.choice(cohorts, len(units)), len(date)),
        unit_fe=np.repeat(np.random.normal(0, 5, size=len(units)), len(date)),
    )
    if extra:
        cols.update(time_fe=np.tile(np.random.normal(size=len(date)), len(units)),
                    week_day=np.tile(date.weekday, len(units)),
                    w_seas=np.tile(abs(5 - date.weekday) % 7, len(units)))
    df = pd.DataFrame(cols)
    df["cohort"] = pd.to_datetime(df["cohort"])
    df = df.assign(trend=(df["date"] - df["date"].min()).dt.days / 70 if extra else 0,
                   day=(df["date"] - df["date"].min()).dt.days,
                   cohort_day=(df["cohort"] - df["date"].min()).dt.days,
                   treat=(df["date"] >= df["cohort"]).astype(int))
    df["y0"] = y0(df)
    df["y1"] = y1(df)
    df["tau"] = df["y1"] - df["y0"]
    df["installs"] = np.where(df["treat"] == 1, df["y1"], df["y0"])
    return df


def cohort_plot(df, col="installs", cohorts=()):
    plt.figure(figsize=(10, 4))
    for c in cohorts:
        plt.axvline(c, color="gray", ls="dashed")
    for c, g in df.groupby(["cohort", "date"])[col].mean().reset_index().groupby("cohort"):
        plt.plot(g["date"], g[col], label=str(c.date()))
    plt.legend()
    plt.show()


cohorts = pd.to_datetime(["2021-06-01", "2021-07-15", "2022-01-01"]).date
keep = ["unit", "day", "cohort_day", "treat", "installs", "tau"]

# %% [markdown]
# ## Constant effect
#
# ```stata
# reghdfe installs treat, absorb(unit day)
# ```

# %%
df = simulate("2021-05-01", "2021-07-31", cohorts,
              y0=lambda d: 10 + d["trend"] + d["unit_fe"] + 0.1 * d["time_fe"] + d["w_seas"] / 10,
              y1=lambda d: d["y0"] + 1)
save_sim(df[keep], "ch24_constant.csv")
cohort_plot(df, cohorts=pd.to_datetime(cohorts[:-1]))

twfe = sp.feols("installs ~ treat | unit + date", df)
print(twfe.summary())
# installs is an exact function of treat and the two sets of effects: the
# fit is perfect and the standard error is rounding noise, so only the
# coefficient is compared
ex24_1 = scalars(treat=twfe.params["treat"])
ex24_1_true = scalars(tau=df.query("treat == 1")["tau"].mean())
print("True effect:", df.query("treat == 1")["tau"].mean())

# %% [markdown]
# The book's demeaning: subtract the unit mean and the date mean (without
# adding back the grand mean, so the intercept is minus the grand mean).
#
# ```stata
# foreach v in treat installs {
#     egen mu_`v' = mean(`v'), by(unit)
#     egen md_`v' = mean(`v'), by(day)
#     gen double dm_`v' = `v' - mu_`v' - md_`v'
# }
# regress dm_installs dm_treat
# ```

# %%
def demean(d, col):
    return d.assign(**{col: d[col] - d.groupby("unit")[col].transform("mean")
                       - d.groupby("date")[col].transform("mean")})


demeaned = sp.regress("installs ~ treat", data=df.pipe(demean, "treat").pipe(demean, "installs"))
print(demeaned.summary())
ex24_2 = scalars(intercept=demeaned.params["Intercept"], treat=demeaned.params["treat"])

twfe_cf = df.assign(installs_hat_0=df["installs"] - twfe.params["treat"] * df["treat"])
cohort_plot(twfe_cf, "installs_hat_0", cohorts=pd.to_datetime(cohorts[:-1]))

# %% [markdown]
# ## Time-varying effect
#
# The effect grows by 0.1 a day after treatment, up to 1.
#
# ```stata
# reghdfe installs treat, absorb(unit day)
# ```

# %%
df_heter = simulate("2021-05-01", "2021-07-31", cohorts,
                    y0=lambda d: 10 + d["trend"] + 0.2 * d["unit_fe"] + 0.05 * d["time_fe"] + d["w_seas"] / 50,
                    y1=lambda d: d["y0"] + np.minimum(0.1 * np.maximum(0, (d["date"] - d["cohort"]).dt.days), 1))
save_sim(df_heter[keep], "ch24_heter.csv")
cohort_plot(df_heter, cohorts=pd.to_datetime(cohorts))

ex24_3 = sp.feols("installs ~ treat | unit + date", df_heter)
true_heter = df_heter.query("treat == 1")["tau"].mean()
ex24_3_true = scalars(tau=true_heter)
print("Estimated Effect: ", ex24_3.params["treat"])
print("True Effect: ", true_heter)

# %% [markdown]
# The late cohort against the already-treated early cohort, from June 1:
#
# ```stata
# reghdfe installs treat if day >= 31 & cohort_day <= 92, absorb(unit day)
# ```

# %%
late_vs_early = df_heter[(df_heter["date"] >= "2021-06-01") & (df_heter["cohort"] <= "2021-08-01")]
ex24_4 = sp.feols("installs ~ treat | unit + date", late_vs_early)
print(ex24_4.summary())

# %% [markdown]
# ## A minimal example
#
# Two cohorts, no never-treated units, an effect that falls by 0.1 a day.
#
# ```stata
# reghdfe installs treat, absorb(unit day)
# ```

# %%
df_min = simulate("2021-05-15", "2021-07-01", pd.to_datetime(["2021-06-01", "2021-06-15"]),
                  y0=lambda d: 10 - d["trend"] + 0.1 * d["unit_fe"],
                  y1=lambda d: d["y0"] - 0.1 * np.maximum(0, (d["date"] - d["cohort"]).dt.days),
                  extra=False)
save_sim(df_min[keep], "ch24_min.csv")
cohort_plot(df_min, cohorts=pd.to_datetime(["2021-06-01", "2021-06-15"]))

ex24_5 = sp.feols("installs ~ treat | unit + date", df_min)
print(ex24_5.summary())
ex24_5_true = scalars(tau=df_min.query("treat == 1")["tau"].mean())

# %% [markdown]
# **Relative-time dummies.** The book next fits
# `installs ~ -1 + C(relative_days) + C(date) + C(unit)`. Without a
# never-treated cohort, relative time, calendar time and the unit effects
# are collinear in one more direction than the usual dummy traps: any
# linear trend in relative days can be moved into the date and unit
# effects. `smf.ols` returns the minimum-norm solution of the pseudo-inverse,
# and the event-study curve the book draws is that particular solution. The
# curve is not identified, so it is not compared; `sp.regress` drops the
# collinear dummies and lists them in `model_info["omitted"]`.

# %%
df_min_rel = df_min.assign(relative_days=(df_min["date"] - df_min["cohort"]).dt.days)
rel = sp.regress("installs ~ C(relative_days) + C(date) + C(unit)", data=df_min_rel)
print(len(rel.model_info["omitted"]), "dummies dropped as collinear")
rel_terms = rel.params[rel.params.index.str.contains("relative_days")]
effects = pd.Series(rel_terms.values,
                    index=rel_terms.index.str.extract(r"\[T\.(-?\d+)\]")[0].astype(int)).sort_index()
effects = effects - effects.get(-1, 0.0)
effects.plot(figsize=(10, 4))
plt.ylabel("Estimated effect (one normalisation of an unidentified curve)")
plt.xlabel("Time Relative to Treatment")
plt.show()

# %% [markdown]
# ## One effect per cohort and date
#
# A separate effect for every treated cohort-date cell, with unit and date
# fixed effects. The book writes it `treat:C(cohort):C(date)`; the same
# model is a factor that is the cohort-date cell for treated observations
# and "control" otherwise. Its average over the treated observations is the
# true average effect. The book's second version
# (`treat:cohort_0601:C(date_0601) + ...`) is the same model.
#
# ```stata
# egen cell = group(cohort_day day) if treat
# replace cell = 0 if !treat
# reghdfe installs ib0.cell, absorb(unit day)
# predict double xb, xbd
# gen double effect_hat = installs - (xb - _b[cell])     (treated obs.)
# ```

# %%
df_heter_cell = df_heter.assign(
    cell=np.where(df_heter["treat"] == 1,
                  df_heter["cohort_day"].astype(str) + "_" + df_heter["day"].astype(str), "control"))
sat = sp.feols("installs ~ C(cell, Treatment('control')) | unit + date", df_heter_cell)
cell_effects = pd.Series(sat.params.values,
                         index=sat.params.index.str.extract(r"\[T\.(.*)\]")[0])
effect_hat = df_heter_cell["cell"].map(cell_effects)
print("Number of cell effects:", len(cell_effects))
print("True Effect: ", true_heter)
print("Pred. Effect: ", effect_hat[df_heter_cell["treat"] == 1].mean())
ex24_6 = scalars(n_cells=len(cell_effects), mean_effect=effect_hat[df_heter_cell["treat"] == 1].mean())

plot_eff = (pd.DataFrame({"cell": cell_effects.index, "effect": cell_effects.values})
            .assign(cohort=lambda d: d["cell"].str.split("_").str[0].astype(int),
                    day=lambda d: d["cell"].str.split("_").str[1].astype(int)))
plt.figure(figsize=(10, 4))
for c, g in plot_eff.groupby("cohort"):
    plt.plot(g["day"], g["effect"], label=f"cohort day {c}")
plt.ylabel("Estimated Effect")
plt.xlabel("day")
plt.legend()
plt.show()
