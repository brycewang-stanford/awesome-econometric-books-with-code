# %% [markdown]
# # Chapter 19. Sensitivity to Unmeasured Confounding
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Sensitivity to Unmeasured Confounding](https://brycewang-stanford.github.io/statspai-book/chapters/19-sensitivity.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/19-sensitivity.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# nh = sp.load_dataset("nhefs").dropna(subset=["wt82_71"])
# x = ["age", "wt71", "smokeintensity", "smokeyrs"]
# squares = (nh[x] ** 2).add_suffix("_sq")
# groups = pd.get_dummies(nh[["education", "exercise", "active"]].astype("category"),
#                         drop_first=True, dtype=int)
# s = sp.sensemakr(nh.join([squares, groups]), y="wt82_71", treat="qsmk",
#                  controls=["sex", "race", *x, *squares, *groups],
#                  benchmark={"age": ["age", "age_sq"]}, kd=[1, 3])
# print(f"estimate {s['beta_treat']:.2f} kg, robustness value {s['rv_q']:.3f}")
# for row in s["benchmark_table"].itertuples():
#     print(f"{row.kd:.0f} x age: shares {row.r2dz_x:.3f} and {row.r2yz_dx:.3f}, "
#           f"leaves {row.adjusted_estimate:.2f} kg")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy import stats
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

def ols(y, *columns):
    """Least squares of y on a constant and the columns: coefficients and residual sum of squares."""
    X = np.column_stack([np.ones(len(y)), *columns])
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return beta, float(((y - X @ beta) ** 2).sum())


# %% [markdown]
# ## Randomization balances what you did not measure; adjustment does not

# %% [markdown]
# ### Two hundred workers by hand

# %% [markdown]
# ### The same thing in a regression

# %%
rng = np.random.default_rng(19)
n = 4000
u = rng.normal(size=n)                       # affects treatment and outcome; later hidden
x = rng.normal(size=n)                       # measured
noise = rng.normal(0, 2, n)

chose = (0.8 * u + 0.5 * x + rng.normal(size=n) > 0).astype(float)
coin = rng.binomial(1, 0.5, n).astype(float)
y_chose = 2 * chose + 1.5 * u + x + noise
y_coin = 2 * coin + 1.5 * u + x + noise

worlds = pd.DataFrame({
    "gap in mean u, treated minus untreated": [u[d == 1].mean() - u[d == 0].mean() for d in (chose, coin)],
    "estimate adjusting for x": [ols(y, d, x)[0][1] for y, d in ((y_chose, chose), (y_coin, coin))],
    "estimate adjusting for x and u": [ols(y, d, x, u)[0][1] for y, d in ((y_chose, chose), (y_coin, coin))],
}, index=["treatment chosen", "treatment assigned by a coin"])
worlds.round(2)

# %%
# Figure: The unmeasured variable u among the treated and the untreated, when people choose treatment and when a coin assigns it.
fig, axes = plt.subplots(1, 2, figsize=(7, 3), sharey=True)
bins = np.linspace(-3.5, 3.5, 36)
for ax, d, title in zip(axes, (chose, coin), ("Treatment chosen", "Treatment assigned by a coin")):
    for arm, colour in ((0, ORANGE), (1, BLUE)):
        ax.hist(u[d == arm], bins=bins, color=colour, alpha=0.45, edgecolor="white", linewidth=0.5)
        ax.axvline(u[d == arm].mean(), color=colour, lw=2)
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.set_xlabel("u, which the analyst does not see")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[0].text(1.5, axes[0].get_ylim()[1] * 0.85, "treated", color=BLUE, fontsize=9)
axes[0].text(-3.4, axes[0].get_ylim()[1] * 0.85, "untreated", color=ORANGE, fontsize=9)
fig.tight_layout()
plt.show()

# %%
(_, tau_long, _, gamma), _ = ols(y_chose, chose, x, u)
tau_short = ols(y_chose, chose, x)[0][1]
delta = ols(u, chose, x)[0][1]
print(f"long {tau_long:.3f}   short {tau_short:.3f}   difference {tau_short - tau_long:.3f}")
print(f"gamma {gamma:.3f} x delta {delta:.3f} = {gamma * delta:.3f}")

# %% [markdown]
# ### Two analyses with something to hide

# %%
nhefs = sp.load_dataset("nhefs")
nh = nhefs[nhefs.wt82_71.notna()].reset_index(drop=True)
for v in ["age", "wt71", "smokeintensity", "smokeyrs"]:
    nh[v + "_sq"] = nh[v] ** 2
covariates = ["sex", "race", "age", "age_sq", "wt71", "wt71_sq",
              "smokeintensity", "smokeintensity_sq", "smokeyrs", "smokeyrs_sq"]
families = {"sex": ["sex"], "race": ["race"], "age": ["age", "age_sq"],
            "weight in 1971": ["wt71", "wt71_sq"],
            "cigarettes a day": ["smokeintensity", "smokeintensity_sq"],
            "years smoked": ["smokeyrs", "smokeyrs_sq"]}
for v in ["education", "exercise", "active"]:
    dummies = pd.get_dummies(nh[v].astype(int), prefix=v, drop_first=True).astype(int)
    nh = pd.concat([nh, dummies], axis=1)
    covariates += list(dummies.columns)
    families[v] = list(dummies.columns)

nh_fit = sp.regress("wt82_71 ~ qsmk + " + " + ".join(covariates), nh[["wt82_71", "qsmk"] + covariates])
b_nh, se_nh = nh_fit.params["qsmk"], nh_fit.std_errors["qsmk"]
print(f"NHEFS: {len(nh):,} smokers; quitting and weight change, kg: {b_nh:.2f} (se {se_nh:.2f}, "
      f"95% interval {b_nh - 1.96 * se_nh:.2f} to {b_nh + 1.96 * se_nh:.2f})")

# %%
panel = sp.load_dataset("lalonde_panel")
earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")
dw = people[(people["sample"] == 1) & (people.dwincl == 1)].copy()
dw["treat"] = dw.treated.astype(int)
trained, controls = dw[dw.treat == 1], dw[dw.treat == 0]
psid = people[people["sample"] == 3].assign(treat=0)
t_psid = pd.concat([trained, psid]).reset_index(drop=True)

covs = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]
formula_all = "re78 ~ treat + " + " + ".join(covs)
exp_t = sp.ttest(dw, "re78", by="treat", unequal=True, reverse=True)
psid_fit = sp.regress(formula_all, t_psid)
placebo_fit = sp.regress(formula_all, pd.concat([controls.assign(treat=1), psid]))

print(f"simulated: {panel.attrs['simulated']}")
print(f"experiment, trained minus randomized controls: {exp_t.estimate:,.0f} (se {exp_t.se:,.0f})")
print(f"trained against PSID, eight covariates:        {psid_fit.params['treat']:,.0f} "
      f"(se {psid_fit.std_errors['treat']:,.0f})")
print(f"randomized controls against PSID, same model:  {placebo_fit.params['treat']:,.0f} "
      f"(se {placebo_fit.std_errors['treat']:,.0f})")

# %% [markdown]
# ## How strong would a confounder have to be? sp.sensemakr

# %% [markdown]
# ### From coefficients to shares of variance

# %%
ssr_d_short, ssr_d_long = ols(chose, x)[1], ols(chose, x, u)[1]
ssr_y_short, ssr_y_long = ols(y_chose, chose, x)[1], ols(y_chose, chose, x, u)[1]
r2_d = 1 - ssr_d_long / ssr_d_short          # u with treatment, given x
r2_y = 1 - ssr_y_long / ssr_y_short          # u with the outcome, given treatment and x

df_short = n - 3
se_short = np.sqrt(ssr_y_short / df_short / ssr_d_short)

def ovb(r2_d, r2_y, se, df):
    """Size of the bias from a confounder with these two partial R-squareds."""
    return se * np.sqrt(df) * np.sqrt(r2_y * r2_d / (1 - r2_d))

print(f"u explains {r2_d:.3f} of the residual variation in treatment "
      f"and {r2_y:.3f} of that in the outcome")
print(f"bias from the formula: {ovb(r2_d, r2_y, se_short, df_short):.3f}   "
      f"actual: {tau_short - tau_long:.3f}")

# %% [markdown]
# ### The robustness value

# %% [markdown]
# ### Quitting smoking: sp.sensemakr with benchmarks

# %%
sens = sp.sensemakr(nh, y="wt82_71", treat="qsmk", controls=covariates,
                    benchmark=families, kd=[1, 2, 3])
print(f"estimate {sens['beta_treat']:.3f}, se {sens['se_treat']:.3f}, "
      f"t {sens['t_treat']:.2f}, df {sens['df_resid']}")
print(f"robustness value {sens['rv_q']:.3f}; for the confidence interval {sens['rv_qa']:.3f}")

t_nh, df_nh = sens["t_treat"], sens["df_resid"]
f2 = t_nh ** 2 / df_nh
print(f"robustness value by hand: {0.5 * (np.sqrt(f2 ** 2 + 4 * f2) - f2):.3f}")

# %%
bench = sens["benchmark_table"]
show = bench[bench.kd == 1].set_index("variable")[
    ["r2dz_x", "r2yz_dx", "adjusted_estimate", "adjusted_lower_CI"]]
show.sort_values("adjusted_estimate").round(3)

# %%
age1 = bench[(bench.variable == "age") & (bench.kd == 1)].iloc[0]
age3 = bench[(bench.variable == "age") & (bench.kd == 3)].iloc[0]
for row in (age1, age3):
    by_hand = sens["beta_treat"] - ovb(row.r2dz_x, row.r2yz_dx, sens["se_treat"], df_nh)
    print(f"{row.kd:.0f} x age: sensemakr {row.adjusted_estimate:.3f}, by hand {by_hand:.3f}, "
          f"lower end of interval {row.adjusted_lower_CI:.2f}")


# %%
# Figure: Quitting smoking and weight gain: the estimate that would remain after adjusting for a confounder with the given partial R².
def contour_panel(ax, est, se, df, lines, xs):
    """Curves of confounders that leave each estimate in `lines` ({estimate: x of its label})."""
    for k, (value, at) in enumerate(lines.items()):
        need = ((value - est) / (se * np.sqrt(df))) ** 2      # R2y * R2d / (1 - R2d) required
        colour = INK if k == 0 else MUTED
        ax.plot(xs, need * (1 - xs) / xs, color=colour, lw=2 if k == 0 else 0.9)
        ax.text(at, need * (1 - at) / at, f"{value:,.0f}", fontsize=8.5, color=colour, ha="center",
                va="center", bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
    ax.set_xlabel("share of treatment variation explained")

fig, ax = plt.subplots(figsize=(7, 4))
contour_panel(ax, sens["beta_treat"], sens["se_treat"], df_nh, {0: 0.11, 1: 0.2, 2: 0.2},
              np.linspace(0.001, 0.3, 300))
ax.set_xlim(0, 0.3)
ax.set_ylim(0, 0.4)
for _, row in bench[(bench.variable == "age") | (bench.kd == 1)].iterrows():
    ax.scatter(row.r2dz_x, row.r2yz_dx, color=GREEN, s=24, zorder=3)
ax.annotate("3 x age", (age3.r2dz_x, age3.r2yz_dx), xytext=(6, 2), textcoords="offset points",
            color=GREEN, fontsize=8.5)
ax.annotate("age", (age1.r2dz_x, age1.r2yz_dx), xytext=(6, -3), textcoords="offset points",
            color=GREEN, fontsize=8.5)
ax.scatter(sens["rv_q"], sens["rv_q"], marker="D", color=INK, s=38, zorder=3)
ax.annotate("robustness value", (sens["rv_q"], sens["rv_q"]), xytext=(8, 4),
            textcoords="offset points", fontsize=8.5, color=INK)
ax.set_ylabel("share of residual variation in\nweight change explained")
fig.tight_layout()
plt.show()

# %%
nsw_sens = sp.sensemakr(t_psid, y="re78", treat="treat", controls=covs, kd=[1, 2, 3])
nsw_bench = nsw_sens["benchmark_table"]

def widget_case(s, table, unit, digits, domain, truth, pick):
    rows = table[(table.kd == 1) & table.variable.isin(pick)]
    return {"est": float(s["beta_treat"]), "se": float(s["se_treat"]), "df": int(s["df_resid"]),
            "unit": unit, "digits": digits, "domain": domain, "truth": truth,
            "bench": [{"name": pick[r.variable], "r2d": float(r.r2dz_x), "r2y": float(r.r2yz_dx)}
                      for r in rows.itertuples()]}



# %% [markdown]
# ### Job training: the tool against the experiment

# %%
print(f"estimate {nsw_sens['beta_treat']:,.0f}, t {nsw_sens['t_treat']:.2f}, "
      f"robustness value {nsw_sens['rv_q']:.3f}, verdict {nsw_sens['robustness']}")
nsw_show = nsw_bench[nsw_bench.variable.isin(["re75", "re74", "married"]) & (nsw_bench.kd <= 2)]
nsw_show.set_index(["variable", "kd"])[["r2dz_x", "r2yz_dx", "adjusted_estimate"]].round(4)

# %%
# Figure: Job training against PSID: the estimate that would remain if a missing confounder had pushed the regression estimate of 752 dollars up (left) or pulled it do...
fig, axes = plt.subplots(1, 2, figsize=(7, 3.6), sharey=True)
nsw_est, nsw_se, nsw_df = nsw_sens["beta_treat"], nsw_sens["se_treat"], nsw_sens["df_resid"]
xs = np.geomspace(0.001, 0.5, 300)
contour_panel(axes[0], nsw_est, nsw_se, nsw_df, {0: 0.02, -2000: 0.05, -5000: 0.12}, xs)
contour_panel(axes[1], nsw_est, nsw_se, nsw_df, {round(exp_t.estimate): 0.02, 4000: 0.05, 7000: 0.12}, xs)
names = {"re75": "earnings 1975", "re74": "earnings 1974", "married": "married"}
for ax in axes:
    for r in nsw_bench[(nsw_bench.kd == 1) & nsw_bench.variable.isin(names)].itertuples():
        ax.scatter(r.r2dz_x, r.r2yz_dx, color=GREEN, s=26, zorder=3)
        ax.annotate(names[r.variable], (r.r2dz_x, r.r2yz_dx), xytext=(6, 5),
                    textcoords="offset points", color=GREEN, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.001, 0.5)
    ax.set_ylim(0.001, 1)
    ax.set_xticks([0.001, 0.01, 0.1], ["0.001", "0.01", "0.1"])
axes[0].set_yticks([0.001, 0.01, 0.1, 1], ["0.001", "0.01", "0.1", "1"])
axes[0].set_title("Confounder had pushed the estimate up", loc="left", fontsize=10, color=INK)
axes[1].set_title("Confounder had pulled it down", loc="left", fontsize=10, color=INK)
axes[0].set_ylabel("share of residual variation in\n1978 earnings explained")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### Oster's bounds: reasoning from how the coefficient moved

# %%
def oster_row(result):
    approx = result["beta_long"] - (result["beta_short"] - result["beta_long"]) * (
        result["r_max"] - result["r2_long"]) / (result["r2_long"] - result["r2_short"])
    return {"without controls": result["beta_short"], "R2 ": result["r2_short"],
            "with controls": result["beta_long"], "R2": result["r2_long"],
            "R max": result["r_max"], "beta*, delta = 1": result["beta_adjusted"],
            "by the approximation": approx, "delta for zero": result["delta_star"]}

oster_nh = sp.oster_bounds(nh, y="wt82_71", treat="qsmk", controls=covariates)
oster_nsw = sp.oster_bounds(t_psid, y="re78", treat="treat", controls=covs)
pd.DataFrame({"NHEFS": oster_row(oster_nh), "NSW against PSID": oster_row(oster_nsw)}).round(3)

# %%
# Figure: Oster's adjusted coefficient for the NSW regression against PSID as the assumed ratio of selection on unobservables to selection on observables rises, for tw...
deltas = np.linspace(0, 1, 21)
fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axhspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axhline(exp_t.estimate, color=BLUE, lw=1)
with sp.silence("specification_search"):          # one regression, many assumed deltas
    for r_max, colour, name in ((None, ORANGE, "R max = 1.3 x R²"), (1.0, PURPLE, "R max = 1")):
        path = [sp.oster_bounds(t_psid, y="re78", treat="treat", controls=covs,
                                r_max=r_max, delta=d)["beta_adjusted"] for d in deltas]
        ax.plot(deltas, path, color=colour, lw=2)
        ax.text(1.01, path[-1], name, color=colour, fontsize=8.5, va="center")
    delta_truth = sp.oster_bounds(t_psid, y="re78", treat="treat", controls=covs,
                                  delta=0.154)["beta_adjusted"]
ax.text(0.99, exp_t.ci[1] + 300, "experimental interval", color=BLUE, fontsize=8.5, ha="right")
ax.set_xlim(0, 1.27)
ax.set_xticks(np.arange(0, 1.01, 0.2))
ax.set_xlabel("delta: selection on unobservables relative to observables")
ax.set_ylabel("adjusted coefficient, dollars")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()
print(f"adjusted coefficient at delta = 0.154, R max = 1.3 x R²: {delta_truth:,.0f}")

# %%
# Figure: The NSW benchmark with sensitivity ranges.
b1, b2 = (nsw_est - nsw_bench[(nsw_bench.variable == "re75") & (nsw_bench.kd == k)]
          .adjusted_estimate.iloc[0] for k in (1, 2))
ranges = [("confounder as strong as 1975 earnings,\neither direction", nsw_est - b1, nsw_est + b1),
          ("twice as strong", nsw_est - b2, nsw_est + b2),
          ("Oster: delta from 0 to 1, R max = 1.3 x R²", *oster_nsw["identified_set"])]

fig, ax = plt.subplots(figsize=(7, 3))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axvline(exp_t.estimate, color=BLUE, lw=1)
ax.axvline(0, color="#bbbbbb", lw=0.8)
ax.plot(exp_t.ci, [4, 4], color=BLUE, lw=1.6)
ax.scatter(exp_t.estimate, 4, color=BLUE, s=34, zorder=3)
ax.plot([nsw_est - 1.96 * nsw_se, nsw_est + 1.96 * nsw_se], [3, 3], color=GREEN, lw=1.6)
ax.scatter(nsw_est, 3, color=GREEN, s=34, zorder=3)
for y, (_, lo, hi) in zip((2, 1, 0), ranges):
    ax.plot([lo, hi], [y, y], color=GREEN, lw=7, alpha=0.45, solid_capstyle="butt")
ax.set_yticks(range(5), [r[0] for r in ranges][::-1] + ["PSID: regression, eight covariates",
                                                         "Experiment: difference in means"])
ax.tick_params(axis="y", length=0, labelcolor=INK, labelsize=8.5)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, 4.5)
ax.set_xlabel("effect on 1978 earnings, dollars")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()
print(f"bias from a confounder as strong as 1975 earnings: {b1:,.0f}; twice as strong: {b2:,.0f}")

# %% [markdown]
# ## E-values

# %%
nh["gain5"] = (nh.wt82_71 >= 5).astype(int)
ps = sp.propensity_score(nh, treatment="qsmk", covariates=covariates)
ipw = np.asarray(sp.ps_weights(ps, nh.qsmk, estimand="ATE", stabilize=True))
quit_ = nh.qsmk.to_numpy() == 1

risk1 = np.average(nh.gain5[quit_], weights=ipw[quit_])
risk0 = np.average(nh.gain5[~quit_], weights=ipw[~quit_])
loglin = sm.GLM(nh.gain5, sm.add_constant(nh[["qsmk"]]), family=sm.families.Poisson(),
                freq_weights=ipw).fit(cov_type="HC0")
rr = float(np.exp(loglin.params["qsmk"]))
rr_lo, rr_hi = np.exp(loglin.conf_int().loc["qsmk"])
print(f"weighted risk of gaining 5 kg or more: {risk1:.3f} if quit, {risk0:.3f} if not")
print(f"risk ratio {rr:.2f} (95% interval {rr_lo:.2f} to {rr_hi:.2f}), risk difference {risk1 - risk0:.3f}")


# %% [markdown]
# ### By hand

# %%
def e_value(ratio):
    return ratio + np.sqrt(ratio * (ratio - 1))

ev = sp.evalue(rr, ci=(rr_lo, rr_hi), measure="RR")
print(f"by hand: {e_value(rr):.3f} for the estimate, {e_value(rr_lo):.3f} for the lower limit")
print(f"sp.evalue: {ev['evalue_estimate']:.3f} and {ev['evalue_ci']:.3f}")
ev_cont = sp.evalue(nh_fit.params["qsmk"], se=nh_fit.std_errors["qsmk"], measure="OLS",
                    sd=nh.wt82_71.std())
print(f"for the 3.46 kg, converted to an approximate risk ratio of {ev_cont['rr_estimate']:.2f}: "
      f"{ev_cont['evalue_estimate']:.2f}")

# %% [markdown]
# ### What an E-value does not say

# %%
# Figure: Left: pairs of confounder associations that could explain away the risk ratio (solid) and its lower confidence limit (dashed); the E-value is where each curv...
old = (nh.age >= 50).to_numpy()
age_ud = old[quit_].mean() / old[~quit_].mean()
age_uy = max(nh.gain5[~old & arm].mean() / nh.gain5[old & arm].mean() for arm in (quit_, ~quit_))
age_b = age_ud * age_uy / (age_ud + age_uy - 1)

fig, axes = plt.subplots(1, 2, figsize=(7, 3.4))
ax = axes[0]
for ratio, style in ((rr, "-"), (rr_lo, "--")):
    a = np.linspace(ratio + 0.01, 8, 400)
    ax.plot(a, ratio * (a - 1) / (a - ratio), color=INK, lw=1.6, ls=style)
    ax.scatter(e_value(ratio), e_value(ratio), color=INK, s=28, zorder=3)
ax.plot([1, 8], [1, 8], color="#cccccc", lw=0.8, zorder=0)
ax.annotate(f"E-value {e_value(rr):.2f}", (e_value(rr), e_value(rr)), xytext=(8, 2),
            textcoords="offset points", fontsize=8.5, color=INK)
ax.scatter(age_ud, age_uy, color=GREEN, s=30, zorder=3)
ax.annotate("aged 50\nor over", (age_ud, age_uy), xytext=(-6, -24), textcoords="offset points",
            fontsize=8.5, color=GREEN)
ax.set_xlim(1, 8)
ax.set_ylim(1, 8)
ax.set_xlabel("how much more common among quitters")
ax.set_ylabel("how much it multiplies the risk")

ax = axes[1]
E = e_value(rr)
share = np.linspace(0, 1, 101)                     # prevalence of the confounder among quitters
produced = (1 + (E - 1) * share) / (1 + (E - 1) * share / E)
ax.plot(share, produced, color=ORANGE, lw=2)
ax.axhline(rr, color=INK, lw=0.9, ls=":")
ax.text(0.02, rr + 0.012, "observed risk ratio", fontsize=8.5, color=INK)
ax.set_xlabel("share of quitters who have the confounder")
ax.set_ylabel("risk ratio it produces with no effect")
ax.set_ylim(1, 1.7)
fig.tight_layout()
plt.show()
print(f"aged 50 or over: {age_ud:.2f} times as common among quitters, risk ratio with a 5 kg gain "
      f"{age_uy:.2f}, bounding factor {age_b:.2f}")
print(f"a confounder at the E-value, present in half of quitters, produces {produced[50]:.2f}")

# %% [markdown]
# ## Rosenbaum bounds for matched studies

# %% [markdown]
# ### Eight pairs by hand

# %%
for gamma in (1, 1.1, 1.5, 2):
    p_plus = gamma / (1 + gamma)
    print(f"Gamma {gamma:<3}: quitter is the bigger gainer with probability at most {p_plus:.3f};  "
          f"P(7 or more of 8) <= {stats.binom.sf(6, 8, p_plus):.3f}")

# %% [markdown]
# ### 403 pairs

# %%
score = np.log(ps / (1 - ps)).to_numpy()
free = ~quit_
partner = {}
for i in np.flatnonzero(quit_)[np.argsort(-score[quit_])]:
    candidates = np.flatnonzero(free)
    j = candidates[np.argmin(np.abs(score[candidates] - score[i]))]
    free[j] = False
    partner[i] = j

pairs = pd.DataFrame({"quitter": list(partner), "smoker": list(partner.values())})
change = nh.wt82_71.to_numpy()
pairs["y_quit"], pairs["y_smoke"] = change[pairs.quitter], change[pairs.smoker]
pairs["diff"] = pairs.y_quit - pairs.y_smoke
print(f"{len(pairs)} pairs; mean difference {pairs['diff'].mean():.2f} kg; "
      f"quitter gained more in {(pairs['diff'] > 0).sum()}, less in {(pairs['diff'] < 0).sum()}")

grid = np.round(np.arange(1, 2.01, 0.1), 1)
rb_sign = sp.rosenbaum_bounds(pairs.y_quit, pairs.y_smoke, method="sign", gamma_grid=grid)
rb_rank = sp.rosenbaum_bounds(pairs.y_quit, pairs.y_smoke, method="wilcoxon", gamma_grid=grid,
                              estimates=True)
by_hand = stats.binom.sf((pairs["diff"] > 0).sum() - 1, len(pairs), grid / (1 + grid))
pd.DataFrame({"sign test, by hand": by_hand, "sp, sign": rb_sign.pvalue_upper,
              "sp, signed rank": rb_rank.pvalue_upper,
              "effect, low": rb_rank.detail.hl_lower.to_numpy(),
              "effect, high": rb_rank.detail.hl_upper.to_numpy()},
             index=pd.Index(grid, name="Gamma")).round(4)

# %%
# Figure: Upper bound on the one-sided p-value for no effect of quitting, in 403 matched pairs, as the allowed hidden bias in the odds of quitting grows.
logit_fit = sm.Logit(nh.qsmk, sm.add_constant(
    nh[["sex", "race", "age", "wt71", "smokeintensity", "smokeyrs"]].astype(float))).fit(disp=0)
odds = {"men against women": float(np.exp(-logit_fit.params["sex"])),
        "ten years older": float(np.exp(10 * logit_fit.params["age"]))}

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.plot(grid, rb_sign.pvalue_upper, color=ORANGE, lw=2, marker="o", ms=3.5)
ax.plot(grid, rb_rank.pvalue_upper, color=BLUE, lw=2, marker="o", ms=3.5)
ax.axhline(0.05, color=INK, lw=0.9)
ax.text(1.005, 0.07, "0.05", fontsize=8.5, color=INK)
ax.text(1.49, 0.40, "sign test", color=ORANGE, fontsize=9, ha="right")
ax.text(1.78, 0.21, "signed rank", color=BLUE, fontsize=9, ha="right")
for k, (name, value) in enumerate(odds.items()):
    ax.axvline(value, color=GREEN, lw=1, ls=":")
    ax.text(value + 0.008, 0.55 - 0.12 * k, f"{name}:\nodds ratio {value:.2f}", color=GREEN, fontsize=8)
ax.set_xlabel("Gamma: largest ratio of the odds of quitting within a matched pair")
ax.set_ylabel("upper bound on the p-value")
ax.set_xlim(1, 2.02)
fig.tight_layout()
plt.show()
print({k: round(v, 2) for k, v in odds.items()}, " amplified:", round(float(sp.amplify(1.7, 3)), 2))

# %% [markdown]
# ## Negative controls and proximal inference

# %% [markdown]
# ### A detector, used on the benchmark

# %%
demo = ["age", "educ", "black", "hisp", "married", "nodegree"]
nc_rows = {}
for label, data in (("trained against PSID", t_psid), ("trained against randomized controls", dw)):
    for name, adjust in (("demographics", demo), ("demographics and 1974 earnings", demo + ["re74"])):
        nc = sp.negative_control_outcome(data, nco="re75", treat="treat", covariates=adjust)
        nc_rows[(label, name)] = {"'effect' on 1975 earnings": nc.estimate,
                                  "lower": nc.ci[0], "upper": nc.ci[1]}
pd.DataFrame(nc_rows).T.round(0)


# %% [markdown]
# ### From detecting to correcting: two proxies

# %%
def proxy_world(seed, n=2000, z_to_y=0.0, d_to_w=0.0):
    r = np.random.default_rng(seed)
    u = r.normal(size=n)                               # unmeasured
    z = u + r.normal(size=n)                           # proxy on the treatment side
    d = (0.8 * u + r.normal(size=n) > 0).astype(float)
    w = u + d_to_w * d + r.normal(size=n)              # proxy on the outcome side
    y = 1.0 * d + 1.5 * u + z_to_y * z + r.normal(size=n)
    return pd.DataFrame({"y": y, "d": d, "z": z, "w": w})

one = proxy_world(1)
w_hat = np.column_stack([np.ones(len(one)), one.d, one.z]) @ ols(one.w, one.d, one.z)[0]
prox = sp.proximal(one, y="y", treat="d", proxy_z=["z"], proxy_w=["w"])
print(f"no adjustment {ols(one.y, one.d)[0][1]:.3f};  adjusting for both proxies "
      f"{ols(one.y, one.d, one.z, one.w)[0][1]:.3f}")
print(f"two stages by hand {ols(one.y, one.d, w_hat)[0][1]:.3f};  "
      f"sp.proximal {prox.estimate:.3f} (se {prox.se:.3f})")

def estimates(seed):
    a, b, c = proxy_world(seed), proxy_world(seed, z_to_y=0.3), proxy_world(seed, d_to_w=0.5)
    fit = lambda data: sp.proximal(data, y="y", treat="d", proxy_z=["z"], proxy_w=["w"]).estimate
    return [ols(a.y, a.d)[0][1], ols(a.y, a.d, a.z, a.w)[0][1], fit(a), fit(b), fit(c)]

prox_draws = pd.DataFrame([estimates(s) for s in range(200)], columns=[
    "no adjustment", "regression on both proxies", "proximal",
    "proximal, Z affects the outcome", "proximal, treatment affects W"])
prox_draws.agg(["mean", "std"]).round(3)

# %%
# Figure: Five estimators in 200 simulated datasets of 2,000 people with an unmeasured confounder and two proxies of it.
fig, ax = plt.subplots(figsize=(7, 3))
jitter = np.random.default_rng(5).uniform(-0.28, 0.28, len(prox_draws))
for k, name in enumerate(prox_draws.columns[::-1]):
    colour = BLUE if name == "proximal" else (MUTED if name.startswith("proximal") else ORANGE)
    ax.scatter(prox_draws[name], k + jitter, s=5, color=colour, alpha=0.5)
ax.axvline(1, color=INK, lw=1, ls=":")
ax.set_yticks(range(5), prox_draws.columns[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK, labelsize=8.5)
ax.spines["left"].set_visible(False)
ax.set_xlabel("estimate (truth 1)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Partial identification: bounds without the assumption

# %% [markdown]
# ### By hand

# %%
q = nh.qsmk.mean()
p1, p0 = nh.gain5[quit_].mean(), nh.gain5[~quit_].mean()
print(f"share who quit {q:.3f};  gained 5 kg: {p1:.3f} of quitters, {p0:.3f} of the others")


# %% [markdown]
# ### How assumptions narrow them

# %%
def manski(data, treat, assumption):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        info = sp.manski_bounds(data, y="gain5", treat=treat, y_lower=0, y_upper=1,
                                assumption=assumption, n_bootstrap=200).model_info
    return info["lower_bound"], info["upper_bound"]

bounds = {"no assumption": manski(nh, "qsmk", "none"),
          "quitting never lowers the chance (MTR)": manski(nh, "qsmk", "mtr"),
          "quitters would gain more either way (MTS)": manski(nh, "qsmk", "mts"),
          "both": manski(nh, "qsmk", "mts_mtr")}
nh["kept"] = 1 - nh.qsmk                       # the reverse selection: recode and flip
lo, hi = manski(nh, "kept", "mts")
bounds["quitters would gain less either way"] = (-hi, -lo)
bounds = pd.DataFrame(bounds, index=["lower", "upper"]).T
bounds["width"] = bounds.upper - bounds.lower
bounds.round(3)

# %%
# Figure: Bounds on the effect of quitting on the probability of gaining 5 kg or more, under no assumption and under four sets of assumptions.
fig, ax = plt.subplots(figsize=(7, 2.8))
for k, (name, row) in enumerate(bounds.iloc[::-1].iterrows()):
    ax.plot([row.lower, row.upper], [k, k], color=BLUE, lw=7, alpha=0.5, solid_capstyle="butt")
ax.axvline(0, color="#bbbbbb", lw=0.8)
ax.axvline(p1 - p0, color=INK, lw=1, ls="--")
ax.axvline(risk1 - risk0, color=INK, lw=1.4)
ax.set_yticks(range(len(bounds)), bounds.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK, labelsize=8.5)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, len(bounds) - 0.4)
ax.set_xlabel("effect of quitting on the probability of gaining 5 kg or more")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### How much may two states differ?

# %%
rtc_points = {"same as Virginia in 1988": 8.81 - 7.75, "same as Maryland in 1990": 8.81 - 11.55,
              "same change as Maryland": (8.81 - 7.75) - (11.55 - 9.63)}
rtc = pd.DataFrame({"exact": rtc_points})
for delta in (1, 2, 3):
    rtc[f"off by up to {delta}"] = [f"{v - delta:.2f} to {v + delta:.2f}" for v in rtc_points.values()]
print(rtc.round(2).to_string())
print(f"\nMaryland, with no law, changed by {11.55 - 9.63:.2f} from 1988 to 1990"
      f"\nthe two states differed by {9.63 - 7.75:.2f} in 1988")

# %% [markdown]
# ## In StatsPAI, Stata and R

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# out = nh[["seqn", "qsmk", "wt82_71", "gain5"] + covariates].copy()
# out[["seqn", "qsmk"]] = out[["seqn", "qsmk"]].astype(int)
# out.to_stata("nhefs19.dta", write_index=False)
# pairs.to_stata("pairs19.dta", write_index=False)
# ```

# %%
age_rows = bench[bench.variable == "age"]
print("sensemakr, NHEFS:  estimate %.4f  se %.4f  RV %.4f  RV_alpha %.4f"
      % (sens["beta_treat"], sens["se_treat"], sens["rv_q"], sens["rv_qa"]))
print(age_rows[["kd", "r2dz_x", "r2yz_dx", "adjusted_estimate", "adjusted_se"]].round(4).to_string(index=False))
print("evalue:            %.3f (estimate)  %.3f (interval)" % (ev["evalue_estimate"], ev["evalue_ci"]))
print("oster, NHEFS:      delta for zero %.5f   beta at delta = 1: %.5f"
      % (oster_nh["delta_star"], oster_nh["beta_adjusted"]))
print(rb_rank.detail[["Gamma", "p_upper", "hl_lower", "hl_upper", "ci_lower", "ci_upper"]]
      .iloc[::2].round(5).to_string(index=False))

# %% [markdown]
# *Stata:*
#
# ```stata
# use nhefs19, clear
# local x sex race age age_sq wt71 wt71_sq smokeintensity smokeintensity_sq ///
#     smokeyrs smokeyrs_sq education_* exercise_* active_*
# sensemakr wt82_71 qsmk `x', treat(qsmk) gbenchmark(age age_sq) gname(age) kd(1 2 3) suppress
# evalue rr 1.595, lcl(1.392) ucl(1.827)
# quietly regress wt82_71 qsmk `x'
# psacalc delta qsmk, rmax(`=1.3*e(r2)')
# psacalc beta qsmk, rmax(`=1.3*e(r2)')
#
# use pairs19, clear
# rbounds diff, gamma(1 (0.1) 2)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(sensemakr)
# library(EValue)
# library(robomit)
# library(rbounds)
#
# nh <- as.data.frame(read_dta("nhefs19.dta"))
# covs <- grep("^(sex|race|age|wt71|smoke|education_|exercise_|active_)", names(nh), value = TRUE)
# fit <- lm(reformulate(c("qsmk", covs), "wt82_71"), data = nh)
#
# sens <- sensemakr(fit, treatment = "qsmk", benchmark_covariates = list(age = c("age", "age_sq")),
#                   kd = 1:3)
# print(sens$sensitivity_stats[, c("estimate", "se", "rv_q", "rv_qa")], digits = 4)
# print(sens$bounds[, c("bound_label", "r2dz.x", "r2yz.dx", "adjusted_estimate", "adjusted_se")],
#       digits = 4)
#
# evalues.RR(est = 1.595, lo = 1.392, hi = 1.827)
#
# r2max <- 1.3 * summary(fit)$r.squared
# o_delta(y = "wt82_71", x = "qsmk", con = paste(covs, collapse = " + "), beta = 0,
#         R2max = r2max, type = "lm", data = nh)
# o_beta(y = "wt82_71", x = "qsmk", con = paste(covs, collapse = " + "), delta = 1,
#        R2max = r2max, type = "lm", data = nh)
#
# pairs <- as.data.frame(read_dta("pairs19.dta"))
# none <- rep(0, nrow(pairs))  # psens() wants two columns: use the differences and zero
# psens(pairs$diff, none, Gamma = 2, GammaInc = 0.2)$bounds
# hlsens(pairs$diff, none, Gamma = 2, GammaInc = 0.2, pr = 0.1)$bounds
# ```

# %% [markdown]
# ## Asking the agent, and where agents go wrong: sensitivity analysis as decoration

# %%
specs = {"age and schooling": ["age", "educ", "nodegree"], "all demographics": demo,
         "demographics and earlier earnings": covs}
rows = {}
for name, controls_used in specs.items():
    s = sp.sensemakr(t_psid, y="re78", treat="treat", controls=controls_used)
    rows[name] = {"estimate": round(s["beta_treat"]), "robustness value": round(s["rv_q"], 3),
                  "verdict": s["robustness"], "error against the experiment":
                  round(s["beta_treat"] - exp_t.estimate)}
pd.DataFrame(rows).T


# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: the bias is a product
#
# Two hundred workers, half of whom took a course. Those who took it earn
# 14 on average and the others 11. Motivation was not recorded.
#
# \(a\) Suppose motivation adds 5 to earnings, and 60 of the 100 who took
# the course are motivated against 20 of the 100 who did not. What is the
# effect of the course? (b) Now suppose neither number is known. If
# motivation adds 5, how large an imbalance would make the true effect
# zero? If the imbalance is 0.4, how much would motivation have to add?
# What is the smallest effect of motivation on earnings that could explain
# the whole difference under any imbalance? (c) The course is instead
# assigned by a coin to 100 of the 200 workers, of whom 80 are motivated.
# The imbalance in motivation is then zero on average, and its standard
# deviation is $\sqrt{0.4 \times 0.6 \times (1/100 + 1/100)}$. How large is
# the typical bias from motivation now, and where does it appear in the
# report of the trial?

# %% [markdown]
# ### By hand: an E-value
#
# A cohort study reports that people who take a supplement have twice the
# risk of a kidney stone, a risk ratio of 2.0 with a 95 per cent interval
# from 1.2 to 3.3.
#
# \(a\) Compute the E-value for the estimate and for the lower limit. (b) A
# critic names a confounder that is twice as common among takers
# ($\text{RR}_{UD} = 2$) and quadruples the risk ($\text{RR}_{UY} = 4$).
# Compute its bounding factor. Can it explain the estimate away? Can it
# bring the interval to include 1? (c) A second study reports a protective
# risk ratio of 0.5. What is its E-value? (d) A colleague says the first
# study "has less confounding" than a third study whose E-value is 1.7. Is
# that what the comparison shows?

# %% [markdown]
# ### By hand: bounds from three numbers
#
# In an observational study 40 per cent of people are treated. The outcome
# is binary. It occurs in 70 per cent of the treated and 50 per cent of
# the untreated.
#
# \(a\) Compute the no-assumption bounds on $E[Y(1)]$, on $E[Y(0)]$ and on
# the average effect. (b) What do the bounds on the effect become if
# treatment never lowers anyone's outcome? If the treated are the kind who
# would do better under either treatment? Under both? (c) The study is
# repeated with ten times as many people and gives the same three numbers.
# What happens to the bounds? What would a randomized trial with these
# three numbers conclude?

# %% [markdown]
# ### What does the number say?
#
# Each sentence draws a conclusion from one of this chapter's outputs for
# NHEFS. Say whether it follows.
#
# \(a\) "The robustness value is 0.18, so there is an 18 per cent chance
# that the result is due to confounding."
#
# \(b\) "The E-value is 2.57. No measured covariate has a risk ratio with
# weight gain above 2.1, so a confounder like the measured ones could not
# explain the estimate away."
#
# \(c\) "The signed-rank bound holds up to $\Gamma = 1.7$, so no hidden
# variable changes the odds of quitting by more than 1.7."
#
# \(d\) "A negative control outcome shows an estimate near zero with a
# tight interval. There is no unmeasured confounding."
#
# \(e\) "Oster's $\delta$ for zero is $-6.8$. Its absolute value is far
# above 1, so the result is robust."
#
# \(f\) "The no-assumption bounds run from $-0.37$ to 0.63 and include
# zero, so the data do not show that quitting raises the chance of gaining
# 5 kg."

# %% [markdown]
# ### Compute: does more data make a result more robust?
#
# A t statistic grows with the sample, and the chapter says the robustness
# value depends on the regression only through $t$ and the degrees of
# freedom. So does a larger study earn a larger robustness value? (a) Run
# `sp.sensemakr` on a random half of `nh`
# (`nh.sample(frac=0.5, random_state=1905)`) and compare the estimate, the
# t statistic and both robustness values with the full sample. (b) By hand
# with the formula, compute the robustness value of a study four times the
# size of NHEFS with the same estimate: the standard error halves, so $t$
# doubles and the degrees of freedom are multiplied by four. (c) Which of
# the two robustness values responds to the sample size, and why should
# the other not?

# %%
def robustness_value(t, df):
    f2 = t ** 2 / df
    return 0.5 * (np.sqrt(f2 ** 2 + 4 * f2) - f2)

rows = {}
for name, data in (("all 1,566 smokers", nh), ("a random half", nh.sample(frac=0.5, random_state=1905))):
    s = sp.sensemakr(data, y="wt82_71", treat="qsmk", controls=covariates)
    rows[name] = {"estimate": s["beta_treat"], "se": s["se_treat"], "t": s["t_treat"],
                  "df": s["df_resid"], "t / sqrt(df)": s["t_treat"] / np.sqrt(s["df_resid"]),
                  "RV": s["rv_q"], "RV for the interval": s["rv_qa"]}
rows["four times the sample, same estimate"] = {
    "estimate": b_nh, "se": sens["se_treat"] / 2, "t": 2 * t_nh, "df": 4 * df_nh,
    "t / sqrt(df)": 2 * t_nh / np.sqrt(4 * df_nh), "RV": robustness_value(2 * t_nh, 4 * df_nh)}
pd.DataFrame(rows).T.round(3)

# %% [markdown]
# ### Compute: a confounder we can see
#
# The chapter's table of verdicts called the regression of 1978 earnings on
# training, age and schooling "robust". In that regression the earnings
# histories `re74` and `re75` are unmeasured confounders that happen to be
# in the file, so the robustness value can be compared with a confounder
# whose strength is known. (a) Run `sp.sensemakr` on `t_psid` with the
# controls `age`, `educ` and `nodegree`, using each as a benchmark. What
# does the estimate become under a confounder as strong as the strongest
# benchmark? (b) Add `re74` and `re75` to the regression. Combine them
# into one variable with their coefficients from that longer regression,
# and compute the partial R² of that variable with treatment and with the
# outcome, using `ols`. Does `ovb` reproduce the change in the estimate?
# (c) Is the real confounder stronger than the robustness value? What
# would a report that quoted only the robustness value have got wrong?

# %%
few = ["age", "educ", "nodegree"]
s_few = sp.sensemakr(t_psid, y="re78", treat="treat", controls=few, benchmark=few)
print(f"estimate {s_few['beta_treat']:,.0f} (se {s_few['se_treat']:,.0f}), "
      f"robustness value {s_few['rv_q']:.3f}, verdict {s_few['robustness']}")
print(s_few["benchmark_table"].set_index("variable")[["r2dz_x", "r2yz_dx", "adjusted_estimate"]]
      .round({"r2dz_x": 3, "r2yz_dx": 3, "adjusted_estimate": 0}).to_string(), "\n")

y78, d_tr = t_psid.re78.to_numpy(), t_psid.treat.to_numpy().astype(float)
A = [t_psid[c].to_numpy(float) for c in few]
E = [t_psid[c].to_numpy(float) for c in ("re74", "re75")]
beta_long = ols(y78, d_tr, *A, *E)[0]
history = beta_long[-2] * E[0] + beta_long[-1] * E[1]          # the two earnings variables as one
r2_d_hist = 1 - ols(d_tr, *A, history)[1] / ols(d_tr, *A)[1]
r2_y_hist = 1 - ols(y78, d_tr, *A, history)[1] / ols(y78, d_tr, *A)[1]
print(f"with earlier earnings added: {beta_long[1]:,.0f}; change {beta_long[1] - s_few['beta_treat']:,.0f}")
print(f"earlier earnings explain {r2_d_hist:.3f} of treatment and {r2_y_hist:.3f} of the outcome")
print(f"bias from the formula: {ovb(r2_d_hist, r2_y_hist, s_few['se_treat'], s_few['df_resid']):,.0f}")


# %% [markdown]
# ### Simulation: what a Rosenbaum bound guards against
#
# Simulate 400 matched pairs in which treatment does nothing. Each person
# has a hidden binary characteristic $u$, present in half of them, which
# doubles the odds of treatment within a pair and adds a fixed amount to
# the outcome. So the true hidden bias is $\Gamma = 2$. In 1,000 simulated
# studies, count the pairs in which the treated member has the higher
# outcome and compute the sign-test bound at $\Gamma$ = 1, 1.25, 1.5 and
# 2. Do this with $u$ adding 1, 3 and 10 standard deviations to the
# outcome. (a) How often does the ordinary sign test ($\Gamma = 1$) reject
# no effect? (b) At which $\Gamma$ does the bound stop being fooled? Why is
# that below 2, even when $u$ predicts the outcome almost perfectly? (c)
# What does this say about reading "the result holds up to
# $\Gamma = 1.7$"?

# %%
def treated_higher(n_pairs, gamma, u_effect, r):
    """Pairs in which treatment does nothing and a hidden u multiplies the odds of treatment by gamma."""
    u = r.binomial(1, 0.5, (n_pairs, 2))
    outcome = u_effect * u + r.normal(size=(n_pairs, 2))
    first_treated = r.random(n_pairs) < gamma ** u[:, 0] / (gamma ** u[:, 0] + gamma ** u[:, 1])
    return np.where(first_treated, outcome[:, 0] > outcome[:, 1], outcome[:, 1] > outcome[:, 0]).sum()

rng_pairs = np.random.default_rng(1907)
gammas = np.array([1, 1.25, 1.5, 2])
rows = {}
for u_effect in (1, 3, 10):
    wins = np.array([treated_higher(400, 2.0, u_effect, rng_pairs) for _ in range(1000)])
    bound = stats.binom.sf(wins[:, None] - 1, 400, gammas / (1 + gammas))     # upper bound on p
    rows[f"u adds {u_effect} sd"] = {"pairs with the treated higher": wins.mean() / 400,
                                     **{f"rejects at Gamma {g:g}": (bound[:, j] < 0.05).mean()
                                        for j, g in enumerate(gammas)}}
pd.DataFrame(rows).T.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent to estimate the effect of NSW training on 1978
# earnings with the PSID comparison group and to "include a sensitivity
# analysis". It returns this.
#
# > I compared three sets of controls and report the one with the
# > strongest sensitivity results: age, schooling and degree status.
# > Training lowered 1978 earnings by 9,842 dollars (SE 1,138). The
# > estimate is robust to unmeasured confounding. Its robustness value is
# > 0.154 (sp.sensemakr verdict: ROBUST), against 0.016 for the full set
# > of controls, and its E-value is 2.94. A confounder as strong as age
# > would leave an effect of minus 7,129. As a further check I used 1975
# > earnings as a negative control outcome: the trained earned 11,512
# > dollars less than the comparison group in 1975, which confirms that
# > the two groups differ and supports the negative estimate.
#
# Find at least five problems. Then write the instruction you would have
# given at the start to prevent them.
