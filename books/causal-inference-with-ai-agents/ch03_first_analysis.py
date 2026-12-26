# %% [markdown]
# # Chapter 3. A First Analysis, Three Ways
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [A First Analysis, Three Ways](https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/03-first-analysis.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# df = sp.datasets.card_1995()          # 3,010 US men, wages in 1976
# controls = "exper + expersq + black + south + smsa"
# short = sp.regress("lwage ~ educ", df, robust="hc1")
# full = sp.regress(f"lwage ~ educ + {controls}", df, robust="hc1")
# for name, fit in [("schooling only", short), ("with controls", full)]:
#     b, se = fit.params["educ"], fit.std_errors["educ"]
#     print(f"{name:16s}{b:.4f}  (standard error {se:.4f})")
# ```

# %%
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: returns to schooling

# %%
df = sp.datasets.card_1995()
df.head()

# %%
df[["lwage", "educ", "exper", "black", "south", "smsa"]].describe().T.round(2)

# %% [markdown]
# ### A line through five men

# %%
five = pd.DataFrame({"educ": [8, 10, 12, 14, 16],
                     "lwage": [5.9, 6.0, 6.3, 6.2, 6.6]})
dx = five["educ"] - five["educ"].mean()
dy = five["lwage"] - five["lwage"].mean()
b5 = (dx * dy).sum() / (dx ** 2).sum()
a5 = five["lwage"].mean() - b5 * five["educ"].mean()
five["fitted"] = a5 + b5 * five["educ"]
five["residual"] = five["lwage"] - five["fitted"]
print(f"slope {b5:.3f}, intercept {a5:.3f}, "
      f"sum of squared residuals {(five['residual'] ** 2).sum():.4f}")
five.round(3)

# %%
# Figure: The least-squares line through five made-up men.
fig, ax = plt.subplots(figsize=(7, 3.6))
xs5 = np.array([7, 17])
ax.plot(xs5, a5 + b5 * xs5, color=INK, lw=1.6)
for _, r in five.iterrows():
    ax.plot([r["educ"]] * 2, [r["fitted"], r["lwage"]], color=ORANGE, lw=2)
    ax.annotate(f"{r['residual']:+.2f}", (r["educ"], (r["fitted"] + r["lwage"]) / 2),
                xytext=(-7 if r["residual"] > 0 else 7, 0), textcoords="offset points",
                color=ORANGE, va="center", fontsize=9,
                ha="right" if r["residual"] > 0 else "left")
ax.scatter(five["educ"], five["lwage"], color=BLUE, s=55, zorder=3)
ax.annotate(f"fitted line: {a5:.2f} + {b5:.2f} x schooling", (13, a5 + b5 * 13),
            xytext=(-190, 62), textcoords="offset points", color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.set_xlabel("Years of schooling")
ax.set_ylabel("Log wage")
ax.set_xticks([8, 10, 12, 14, 16])
ax.set_ylim(5.75, 6.75)
plt.tight_layout()
plt.show()

# %% [markdown]
# ### The same line through 3,010 men

# %%
# Figure: Mean log wage at each year of schooling in the Card data, with the least-squares line from the regression of log wage on schooling alone.
line = np.polyfit(df["educ"], df["lwage"], 1)          # slope, intercept
by_year = df.groupby("educ")["lwage"].agg(["mean", "size"]).reset_index()

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.scatter(by_year["educ"], by_year["mean"], s=by_year["size"] * 0.45 + 6,
           color=BLUE, alpha=0.75, zorder=3)
grid = np.array([1, 18])
ax.plot(grid, line[1] + line[0] * grid, color=INK, lw=1.6)
ax.annotate(f"slope {line[0]:.3f}", (5, line[1] + line[0] * 5),
            xytext=(0, 14), textcoords="offset points", color=INK, ha="right")
ax.annotate("992 men with 12 years", (12, by_year.loc[by_year["educ"] == 12, "mean"].iloc[0]),
            xytext=(-110, 34), textcoords="offset points", color=BLUE, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.set_xlabel("Years of schooling")
ax.set_ylabel("Mean log wage")
ax.set_xticks(range(2, 19, 2))
plt.tight_layout()
plt.show()

# %% [markdown]
# ### Least squares as a minimum

# %%
ls_df = df.sample(60, random_state=8)[["educ", "lwage"]]
ls_slope, ls_const = np.polyfit(ls_df["educ"], ls_df["lwage"], 1)
flat = ((ls_df["lwage"] - 6.3) ** 2).sum()
best = ((ls_df["lwage"] - ls_const - ls_slope * ls_df["educ"]) ** 2).sum()
print(f"least-squares slope in the sample:   {ls_slope:.3f}")
print(f"height of that line at 12 years:     {ls_const + 12 * ls_slope:.2f}")
print(f"sum of squares, flat line at 6.30:   {flat:.2f}")
print(f"sum of squares, least-squares line:  {best:.2f}")

# %% [markdown]
# ## In StatsPAI: sp.regress

# %%
ols = sp.regress(
    "lwage ~ educ + exper + expersq + black + south + smsa",
    data=df,
    robust="hc1",
)
print(ols.summary())

# %%
print("coefficient:", round(ols.params["educ"], 4))
print("std. error: ", round(ols.std_errors["educ"], 4))
print("95% CI:     ", ols.conf_int().loc["educ"].round(4).tolist())
print("observations:", ols.nobs)

# %%
short = sp.regress("lwage ~ educ", data=df, robust="hc1")
sp.regtable(short, ols)

# %% [markdown]
# ### Reading the printout

# %%
from scipy import stats

b, se = ols.params["educ"], ols.std_errors["educ"]
dof = ols.df_resid
t_stat = b / se
t_crit = stats.t.ppf(0.975, dof)
print(f"t-statistic   b / se              = {t_stat:.2f}")
print(f"critical value of t({dof})         = {t_crit:.4f}")
print(f"95% interval  b -/+ {t_crit:.2f} x se       = "
      f"[{b - t_crit * se:.4f}, {b + t_crit * se:.4f}]")
print(f"p-value       2 x Pr[t > {t_stat:.2f}]     = {2 * stats.t.sf(t_stat, dof):.1e}")
print(f"R-squared     1 - SSR / SST       = "
      f"{1 - (ols.residuals() ** 2).sum() / ((df['lwage'] - df['lwage'].mean()) ** 2).sum():.4f}")

# %%
# Figure: The `educ` row of the printout on a number line.
fig, ax = plt.subplots(figsize=(7, 2.1))
ax.axhline(0, color="#bbbbbb", lw=1)
ticks = np.arange(0, b, se)
ax.vlines(ticks, -0.12, 0.12, color=MUTED, lw=0.8)
ax.plot([b - t_crit * se, b + t_crit * se], [0, 0], color=BLUE, lw=1.6)
ax.plot([b - se, b + se], [0, 0], color=BLUE, lw=5, solid_capstyle="butt")
ax.scatter([b], [0], color=INK, s=45, zorder=4)
ax.axvline(0, color=ORANGE, lw=1.4)
ax.text(0.001, 0.62, "zero: no association", color=ORANGE, fontsize=9)
ax.text(b, 0.62, f"coefficient {b:.3f}", color=INK, ha="center", fontsize=9)
ax.text(b, -0.72, f"95% interval {b - t_crit * se:.3f} to {b + t_crit * se:.3f}",
        color=BLUE, ha="center", fontsize=9)
ax.text(b / 2, -0.72, f"{t_stat:.1f} standard errors", color=MUTED,
        ha="center", fontsize=9)
ax.set_ylim(-1, 1)
ax.set_xlim(-0.003, 0.09)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("Coefficient on educ")
plt.tight_layout()
plt.show()

# %%
pct = pd.DataFrame({"coefficient": ols.params.drop(["Intercept", "exper", "expersq"])})
pct["log points"] = 100 * pct["coefficient"]
pct["per cent"] = 100 * (np.exp(pct["coefficient"]) - 1)
peak = -ols.params["exper"] / (2 * ols.params["expersq"])
print(f"experience at which the fitted profile peaks: {peak:.1f} years")
pct.round(3)

# %%
# Figure: The per cent difference in wages implied by a difference in log wages.
fig, ax = plt.subplots(figsize=(7, 3.6))
bb = np.linspace(-0.3, 0.3, 200)
ax.plot(bb, 100 * bb, color=MUTED, lw=1.2, ls="--")
ax.plot(bb, 100 * (np.exp(bb) - 1), color=BLUE, lw=1.8)
offsets = {"educ": (-8, 12), "black": (8, -12), "south": (8, -12), "smsa": (-8, 12)}
for name, row in pct.iterrows():
    ax.scatter([row["coefficient"]], [row["per cent"]], color=INK, s=28, zorder=4)
    ox, oy = offsets[name]
    ax.annotate(f"{name}: {row['per cent']:+.1f}%", (row["coefficient"], row["per cent"]),
                xytext=(ox, oy), textcoords="offset points", fontsize=9, color=INK,
                ha="right" if ox < 0 else "left", va="center")
ax.text(-0.27, -34, "log points read as per cent", color=MUTED, fontsize=9, ha="left")
ax.text(-0.3, -20.5, "exact", color=BLUE, fontsize=9, ha="left")
ax.set_ylim(-37, 38)
ax.axhline(0, color="#dddddd", lw=0.8, zorder=0)
ax.axvline(0, color="#dddddd", lw=0.8, zorder=0)
ax.set_xlabel("Coefficient (difference in log wage)")
ax.set_ylabel("Difference in wage, per cent")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### What the controls do

# %%
controls = "exper + expersq + black + south + smsa"
resid = pd.DataFrame({
    "lwage_resid": sp.regress(f"lwage ~ {controls}", data=df).residuals(),
    "educ_resid": sp.regress(f"educ ~ {controls}", data=df).residuals(),
})
fwl = sp.regress("lwage_resid ~ educ_resid", data=resid)
print(f"slope of residual on residual: {fwl.params['educ_resid']:.10f}")
print(f"coefficient on educ, full fit: {ols.params['educ']:.10f}")
print(f"SD of educ: {df['educ'].std():.2f}   "
      f"SD of educ after removing the controls: {resid['educ_resid'].std():.2f}")

# %%
# Figure: The multiple-regression coefficient as a slope.
resid["bin"] = pd.qcut(resid["educ_resid"], 20, labels=False)
bins = resid.groupby("bin")[["educ_resid", "lwage_resid"]].mean()

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.scatter(resid["educ_resid"], resid["lwage_resid"], s=5, color=MUTED, alpha=0.18,
           linewidths=0)
grid = np.array([-6.5, 5.5])
ax.plot(grid, fwl.params["educ_resid"] * grid, color=INK, lw=1.6)
ax.scatter(bins["educ_resid"], bins["lwage_resid"], color=BLUE, s=34, zorder=3)
ax.annotate(f"slope {fwl.params['educ_resid']:.3f}", (4.3, fwl.params["educ_resid"] * 4.3),
            xytext=(0, 24), textcoords="offset points", ha="center", color=INK)
ax.set_xlabel("Schooling not predicted by the controls (years)")
ax.set_ylabel("Log wage not predicted by the controls")
ax.set_ylim(-1.3, 1.3)
plt.tight_layout()
plt.show()

# %%
gap = pd.DataFrame({
    "coefficient in full fit": ols.params[["exper", "expersq", "black", "south", "smsa"]],
})
gap["slope on educ"] = [np.polyfit(df["educ"], df[k], 1)[0] for k in gap.index]
gap["contribution"] = gap["coefficient in full fit"] * gap["slope on educ"]
print(gap.round(4))
print(f"\nsum of contributions:        {gap['contribution'].sum():.4f}")
print(f"short minus long coefficient: {short.params['educ'] - ols.params['educ']:.4f}")

# %%
# Figure: Why the coefficient on schooling rises from 0.052 to 0.074 when the controls are added.
parts = pd.Series({
    "experience\n(exper + expersq)": gap.loc[["exper", "expersq"], "contribution"].sum(),
    "black": gap.loc["black", "contribution"],
    "south": gap.loc["south", "contribution"],
    "smsa": gap.loc["smsa", "contribution"],
})[::-1]
fig, ax = plt.subplots(figsize=(7, 2.9))
ax.barh(parts.index, parts.values, color=[BLUE if v > 0 else ORANGE for v in parts.values],
        height=0.6)
for i, v in enumerate(parts.values):
    ax.text(v + (0.001 if v > 0 else -0.001), i, f"{v:+.3f}", va="center",
            ha="left" if v > 0 else "right", fontsize=9, color=INK)
ax.axvline(0, color="#bbbbbb", lw=1)
ax.set_xlim(-0.05, 0.02)
ax.text(-0.049, 0.4, f"total: {parts.sum():+.3f} = 0.052 - 0.074", fontsize=9, color=INK)
ax.set_xlabel("Contribution to (coefficient without controls) - (coefficient with controls)")
plt.tight_layout()
plt.show()

# %% [markdown]
# ### What the standard error measures

# %%
X = np.column_stack([np.ones(len(df)),
                     df[["educ", "exper", "expersq", "black", "south", "smsa"]].to_numpy()])
y = df["lwage"].to_numpy()

boot_rng = np.random.default_rng(303)
boot = np.empty(600)
for r in range(600):
    rows = boot_rng.integers(0, len(df), len(df))       # resample men with replacement
    boot[r] = np.linalg.lstsq(X[rows], y[rows], rcond=None)[0][1]

classical = sp.regress("lwage ~ educ + exper + expersq + black + south + smsa", data=df)
se_table = pd.Series({
    "SD of 600 bootstrap coefficients": boot.std(ddof=1),
    "robust (HC1) standard error": ols.std_errors["educ"],
    "classical standard error": classical.std_errors["educ"],
}, name="educ")
print(se_table.round(5))
print(f"\nfirst three resamples: {boot[:3].round(4)}")
print(f"range of the 600:      {boot.min():.4f} to {boot.max():.4f}")

# %%
# Figure: The coefficient on schooling in 600 bootstrap resamples of the Card data.
fig, ax = plt.subplots(figsize=(7, 3.5))
edges = np.arange(0.060, 0.0881, 0.001)
ax.hist(boot, bins=edges, color=BLUE, alpha=0.8, edgecolor="white", linewidth=0.5)
zz = np.linspace(0.060, 0.088, 300)
ax.plot(zz, len(boot) * 0.001 * stats.norm.pdf(zz, b, se), color=INK, lw=1.5)
ax.plot([b - se, b + se], [4, 4], color=ORANGE, lw=4, solid_capstyle="butt")
ax.annotate("coefficient -/+ one robust\nstandard error", (b + se, 4), xytext=(0.0815, 44),
            color=ORANGE, fontsize=9, va="center",
            arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
ax.set_xlabel("Coefficient on educ in a resample")
ax.set_ylabel("Resamples")
plt.tight_layout()
plt.show()

# %%
# Figure: The standard deviation of the residuals at each year of schooling from 8 to 18.
spread = (pd.DataFrame({"educ": df["educ"], "resid": ols.residuals()})
          .query("educ >= 8").groupby("educ")["resid"].std())
rmse = np.sqrt((ols.residuals() ** 2).sum() / ols.df_resid)
fig, ax = plt.subplots(figsize=(7, 3))
ax.axhline(rmse, color=MUTED, lw=1.2, ls="--")
ax.text(18.3, rmse + 0.006, f"all men: {rmse:.3f}", color=MUTED, fontsize=9, ha="right")
ax.scatter(spread.index, spread.values, color=BLUE, s=40, zorder=3)
ax.set_ylim(0.25, 0.5)
ax.set_xticks(range(8, 19))
ax.set_xlabel("Years of schooling")
ax.set_ylabel("SD of residuals")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## In Stata and in R: regress and feols

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# df.to_stata("card_1995.dta", write_index=False)
# ```

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# ols = sp.regress("lwage ~ educ + exper + expersq + black + south + smsa", data=df, robust="hc1")
# print(ols.summary())
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use card_1995, clear
# regress lwage educ exper expersq black south smsa, vce(robust)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# df <- read_dta("card_1995.dta")
# ols <- feols(lwage ~ educ + exper + expersq + black + south + smsa,
#              data = df, vcov = "HC1")
# ols
# ```

# %% [markdown]
# ## Reading the two outputs side by side

# %%
print(f"Root MSE: {np.sqrt((ols.residuals() ** 2).sum() / ols.df_resid):.5f}")

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# for v in ols.params.index:
#     print(f"{v:<12} {ols.params[v]:15.12f}  {ols.std_errors[v]:15.12f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# foreach v in educ exper expersq black south smsa _cons {
#     display "`v'" _col(12) %15.12f _b[`v'] "  " %15.12f _se[`v']
# }
# ```

# %% [markdown]
# *R:*
#
# ```r
# for (v in names(coef(ols))) {
#   cat(sprintf("%-12s %15.12f  %15.12f\n", v, coef(ols)[v], se(ols)[v]))
# }
# ```

# %%
stata = pd.DataFrame(
    {"b": [0.074008994201, 0.083595839193, -0.002240884444, -0.189631536194,
           -0.124861514686, 0.161422956389, 4.733664331807],
     "se": [0.003642033531, 0.006732621414, 0.000318113534, 0.017432434247,
            0.015350755145, 0.015175095718, 0.070157662677]},
    index=["educ", "exper", "expersq", "black", "south", "smsa", "Intercept"],
)

compare = pd.DataFrame({
    "StatsPAI b": ols.params,
    "Stata b": stata["b"],
    "StatsPAI se": ols.std_errors,
    "Stata se": stata["se"],
}).loc[stata.index]
compare["largest gap"] = pd.concat(
    [(compare["StatsPAI b"] - compare["Stata b"]).abs(),
     (compare["StatsPAI se"] - compare["Stata se"]).abs()], axis=1).max(axis=1)

pd.set_option("display.float_format", lambda v: f"{v:.10f}")
compare

# %%
pd.reset_option("display.float_format")
print(f"Largest gap over all coefficients and standard errors: "
      f"{compare['largest gap'].max():.1e}")

# %% [markdown]
# ## Asking the agent for the same regression

# %% [markdown]
# *Configuration:*
#
# ```json
# {"tool": "load_data", "arguments": {"dataset": "card_1995"}}
# ```

# %% [markdown]
# *Configuration:*
#
# ```json
# {
#   "data_id": "d_06f55f19",
#   "n_rows": 3010,
#   "n_cols": 9,
#   "columns": ["lwage", "educ", "exper", "expersq", "black", "south", "smsa",
#               "nearc4", "nearc2"],
#   "missing": {},
#   "data_provenance": {"source": "sp.load_dataset('card_1995')",
#                       "source_type": "builtin_dataset",
#                       "statspai_version": "1.64.0", "simulated": false}
# }
# ```

# %% [markdown]
# *Configuration:*
#
# ```json
# {"tool": "regress",
#  "arguments": {"data_id": "d_06f55f19",
#                "formula": "lwage ~ educ + exper + expersq + black + south + smsa",
#                "robust": "hc1"}}
# ```

# %% [markdown]
# *Configuration:*
#
# ```json
# {
#   "n_obs": 3010,
#   "estimate": null,
#   "headline_note": "No focal coefficient: the fit has 6 regressors (educ, exper, expersq, black, ...) and records no treatment, so estimate / se / pvalue / ci are null. Read the term you report from `coefficients` (`coef_head` at detail='minimal').",
#   "coefficients": {
#     "educ": {"estimate": 0.07400899420057876,
#              "std_error": 0.003642033530509053,
#              "conf_low": 0.0668678614233479,
#              "conf_high": 0.08115012697780961}
#   },
#   "replay": "sp.regress(data=data, formula='lwage ~ educ + exper + expersq + black + south + smsa', robust='hc1')  # data = data_id 'd_06f55f19' (lineage in data_provenance)",
#   "result_card": {
#     "sample": {"n_used": 3010, "n_input_rows": 3010, "n_not_used": 0},
#     "inference": {"robust": "hc1", "reference_distribution": "t(3003)"},
#     "provenance": {"function": "sp.regress", "statspai_version": "1.64.0",
#                    "data_hash": "bbd2da12364f"},
#     "assumptions": {
#       "identifying": ["Conditional mean independence: E[u|X] = 0", "..."],
#       "status": "declared by the method; not established by this fit -- a passed diagnostic is a failure to reject, not a proof"
#     }
#   }
# }
# ```

# %% [markdown]
# ## What the agent called, and why

# %%
data = df
replayed = sp.regress(data=data, formula='lwage ~ educ + exper + expersq + black + south + smsa', robust='hc1')
print("coefficient in the agent's reply:", 0.07400899420057876)
print("coefficient from the replay line:", replayed.params["educ"])
print("standard error in the reply:     ", 0.003642033530509053)
print("standard error from the replay:  ", replayed.std_errors["educ"])

# %% [markdown]
# ## How this book shows Stata and R code

# %% [markdown]
# ## What this regression does not tell us

# %%
# Figure: Ability as an omitted variable.
fig, ax = plt.subplots(figsize=(7, 2.7))
nodes = {"Schooling": (0.18, 0.2), "Wage": (0.82, 0.2), "Ability\n(not measured)": (0.5, 0.82)}
for name, (nx, ny) in nodes.items():
    hidden = name.startswith("Ability")
    ax.text(nx, ny, name, ha="center", va="center", fontsize=10,
            color=ORANGE if hidden else INK,
            bbox=dict(boxstyle="round,pad=0.5", fc="white",
                      ec=ORANGE if hidden else INK, ls="--" if hidden else "-", lw=1.2))
arrow = dict(arrowstyle="-|>", lw=1.5, shrinkA=0, shrinkB=0, mutation_scale=14)
ax.annotate("", xy=(0.74, 0.2), xytext=(0.28, 0.2), arrowprops=dict(color=BLUE, **arrow))
ax.annotate("", xy=(0.2, 0.3), xytext=(0.41, 0.72),
            arrowprops=dict(color=ORANGE, ls="--", **arrow))
ax.annotate("", xy=(0.8, 0.3), xytext=(0.59, 0.72),
            arrowprops=dict(color=ORANGE, ls="--", **arrow))
ax.text(0.51, 0.25, "the effect we want", ha="center", color=BLUE, fontsize=9)
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
plt.tight_layout()
plt.show()

# %% [markdown]
# ## Summary

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: a regression on a yes-or-no variable
#
# Five workers. Two took a training course and earn 24 and 26. Three did not
# and earn 18, 20 and 22. Code the course as $x = 1$ for the trained and
# $x = 0$ for the others.
#
# \(a\) Compute the least-squares slope and intercept with the formula of this
# chapter. (b) Compare them with the mean earnings of the two groups. (c)
# Compute the five residuals. What do they sum to within each group? (d)
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/01-causal-questions.html#sec-causal-questions) said that the difference in means "is the coefficient
# on `training` in a regression with no other variables". Is that a fact
# about these five workers or about any data?

# %% [markdown]
# ### By hand: predict the readout
#
# In the last interactive figure of this chapter, schooling is
# $13 + \alpha \times \text{ability} + 2 e_1$ and the log wage is
# $5.4 + 0.06 \times \text{schooling} + \gamma \times \text{ability} + 0.3 e_2$,
# where ability, $e_1$ and $e_2$ are independent with mean 0 and standard
# deviation 1. The sliders set $\alpha$ and $\gamma$.
#
# \(a\) At the opening settings, $\alpha = 1.5$ and $\gamma = 0.15$, use the
# omitted variable formula to predict the coefficient on schooling when
# ability is left out. The chapter reports 0.098 in the 600 simulated people.
# (b) Predict it for $\gamma = -0.10$. (c) A classmate computes the bias as
# $\gamma \times \alpha = 0.15 \times 1.5 = 0.225$. What went wrong? (d) Does
# more noise in schooling ($e_1$ with a larger coefficient) make the bias
# larger or smaller, and why?

# %% [markdown]
# ### Five statements
#
# Say whether each statement is right or wrong, and why.
#
# (a) The R-squared of 0.29 is low, so the coefficient on schooling is not
# reliable.
#
# (b) The agent's coefficient equals the Python coefficient to sixteen
# digits, which confirms that the Python result is correct.
#
# (c) A coefficient of $-0.30$ in a regression for the log wage means a wage
# 30 per cent lower, and $+0.30$ means a wage 30 per cent higher.
#
# (d) Adding a control that is unrelated to schooling changes nothing in the
# `educ` row of the printout.
#
# (e) The p-value on `educ` is below 0.0001, so we can be nearly certain that
# schooling raises wages.

# %% [markdown]
# ### Compute: one control, done by subtraction
#
# The Intuition box under [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html#fig-fwl) claims that controlling for `south` alone
# amounts to comparing men with others in their region. Check it. (a)
# Subtract from each man's log wage and schooling the means of his region,
# and compute the slope of the first difference on the second with the
# formula for one regressor. Compare it with the coefficient on `educ` in
# `sp.regress("lwage ~ educ + south")`. (b) Compute the slope of log wage on
# schooling separately in each region. How does the answer to (a) relate to
# the two? (c) The coefficient without any control is 0.052. Using the
# regional means, say why it is larger.

# %%
region_means = df.groupby("south")[["educ", "lwage"]].mean()
within = df[["educ", "lwage"]] - df.groupby("south")[["educ", "lwage"]].transform("mean")
slope_within = (within["educ"] * within["lwage"]).sum() / (within["educ"] ** 2).sum()
with_south = sp.regress("lwage ~ educ + south", data=df)

print(region_means.round(3))
print(f"\nslope after subtracting regional means: {slope_within:.10f}")
print(f"coefficient on educ, with south:        {with_south.params['educ']:.10f}")
for region, men in df.groupby("south"):
    print(f"south = {region}: slope {np.polyfit(men['educ'], men['lwage'], 1)[0]:.4f}, "
          f"sum of squared schooling deviations {((men['educ'] - men['educ'].mean()) ** 2).sum():,.0f}")
between = region_means.loc[1] - region_means.loc[0]
print(f"between the regions: {between['lwage']:.3f} in log wage over {between['educ']:.3f} "
      f"years = {between['lwage'] / between['educ']:.3f} per year")

# %% [markdown]
# ### Compute: drop one control at a time
#
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/03-first-analysis.html#fig-short-long) splits the gap between the two coefficients on schooling
# into one bar per control. A reader concludes: "so if I drop `south` from the
# full regression, the coefficient on schooling rises by 0.005". Check this by
# refitting the full regression four times, leaving out in turn experience
# (both terms), `black`, `south` and `smsa`. (a) Compare each change with the
# bar in the figure. (b) For `south`, find the number that makes the omitted
# variable formula exact. (c) Why do the four changes not add up to
# $-0.022$?

# %%
all_controls = ["exper", "expersq", "black", "south", "smsa"]
leave_out = {"experience": ["exper", "expersq"], "black": ["black"],
             "south": ["south"], "smsa": ["smsa"]}
drop_one = {}
for name, dropped in leave_out.items():
    kept = " + ".join(c for c in all_controls if c not in dropped)
    refit = sp.regress(f"lwage ~ educ + {kept}", data=df)
    drop_one[name] = {"educ, control left out": refit.params["educ"],
                      "change": refit.params["educ"] - ols.params["educ"],
                      "bar in the figure": gap.loc[dropped, "contribution"].sum()}
drop_one = pd.DataFrame(drop_one).T
print(drop_one.round(4))
print(f"sum of the changes: {drop_one['change'].sum():.4f}   sum of the bars: "
      f"{drop_one['bar in the figure'].sum():.4f}")

alone = np.polyfit(df["educ"], df["south"], 1)[0]
given = sp.regress("south ~ educ + exper + expersq + black + smsa", data=df).params["educ"]
print(f"\nslope of south on educ: alone {alone:.4f}, given the other controls {given:.4f}")
print(f"coefficient on south x slope given the others: {ols.params['south'] * given:.4f}")
print(f"share Black: South {df.loc[df.south == 1, 'black'].mean():.2f}, "
      f"elsewhere {df.loc[df.south == 0, 'black'].mean():.2f}")


# %% [markdown]
# ### Compute: a standard error from three numbers
#
# For one coefficient, the classical standard error is the standard deviation
# of the regression's residuals (the Root MSE), divided by the standard
# deviation of the leftover part of the regressor after the controls have
# been removed and by the square root of $n - 1$.
#
# \(a\) Check this for `educ` in the full regression, using `resid` from the
# Frisch-Waugh-Lovell cell. (b) Do the same for the regression without
# controls. Its residuals are larger. Is its standard error? (c) Refit the
# full regression with robust standard errors on a random quarter of the
# men. Predict the standard error before looking.

# %%
def root_mse(fit):
    return np.sqrt((fit.residuals() ** 2).sum() / fit.df_resid)

short_classical = sp.regress("lwage ~ educ", data=df)
three = pd.DataFrame({
    "Root MSE": [root_mse(classical), root_mse(short_classical)],
    "SD of schooling": [resid["educ_resid"].std(), df["educ"].std()],
    "SE on the printout": [classical.std_errors["educ"],
                           short_classical.std_errors["educ"]],
}, index=["with controls", "without controls"])
three["SE from three numbers"] = (three["Root MSE"] / three["SD of schooling"]
                                  / np.sqrt(len(df) - 1))
print(three.round(5).to_string())

quarter = df.sample(len(df) // 4, random_state=3)
ols_quarter = sp.regress("lwage ~ educ + exper + expersq + black + south + smsa",
                         data=quarter, robust="hc1")
print(f"\n{len(quarter)} men: coefficient {ols_quarter.params['educ']:.4f}, robust SE "
      f"{ols_quarter.std_errors['educ']:.5f};  all {len(df)}: robust SE {ols.std_errors['educ']:.5f}")

# %% [markdown]
# ### Simulation: when the classical standard error is wrong
#
# The chapter says that when the spread of the residuals changes with a
# regressor, "the classical formula can be far off in either direction and
# the robust one is not". Show both directions. Draw 200 values of $x$ from
# a standard normal and keep them fixed. Let $y = 1 + 0.5x + e$, with the
# standard deviation of $e$ equal to (i) $0.4 + 1.2\,|x|$, growing away from
# the centre of $x$, (ii) $2/(1 + 1.5\,|x|)$, shrinking away from it, and
# (iii) 1 everywhere. For each case draw 500 samples of $e$, fit the line
# with classical and with HC1 standard errors, and compare the standard
# deviation of the 500 slopes with the average of each standard error. How
# often does each 95 per cent interval contain 0.5?

# %%
rng_h = np.random.default_rng(311)
x_h = rng_h.normal(0, 1, 200)

def spread_world(sd_e, reps=500):
    draws = []
    for _ in range(reps):
        d_h = pd.DataFrame({"x": x_h, "y": 1 + 0.5 * x_h + rng_h.normal(0, sd_e)})
        one = {}
        for kind, fit in [("classical", sp.regress("y ~ x", data=d_h)),
                          ("robust", sp.regress("y ~ x", data=d_h, robust="hc1"))]:
            low, high = fit.conf_int().loc["x"]
            one |= {"slope": fit.params["x"], f"{kind} SE": fit.std_errors["x"],
                    f"{kind} covers": low < 0.5 < high}
        draws.append(one)
    draws = pd.DataFrame(draws)
    return {"SD of the 500 slopes": draws["slope"].std(),
            "mean classical SE": draws["classical SE"].mean(),
            "mean robust SE": draws["robust SE"].mean(),
            "classical covers": draws["classical covers"].mean(),
            "robust covers": draws["robust covers"].mean()}

pd.DataFrame({"(i) spread grows away from the centre": spread_world(0.4 + 1.2 * np.abs(x_h)),
              "(ii) spread shrinks away from the centre": spread_world(2 / (1 + 1.5 * np.abs(x_h))),
              "(iii) same spread everywhere": spread_world(np.ones(200))}).T.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of schooling on wages in the Card
# data". It returns this.
#
# > I regressed `lwage` on `educ` and all the other variables in the file.
# > Each year of schooling raises wages by 7.3 per cent (coefficient 0.0735,
# > SE 0.0035, p < 0.001). The effect is highly significant, and R-squared
# > is 0.29, so the model fits well. I also tried the wage in levels and a
# > version without `expersq`; the log specification with all controls gave
# > the cleanest result, so that is the one I report. I verified the estimate
# > by recomputing it with numpy and got the same number.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.

# %%
everything = "lwage ~ educ + exper + expersq + black + south + smsa + nearc4 + nearc2"
as_reported = sp.regress(everything, data=df)
with_robust = sp.regress(everything, data=df, robust="hc1")
print(f"coefficient {as_reported.params['educ']:.4f}, classical SE "
      f"{as_reported.std_errors['educ']:.4f}, robust SE {with_robust.std_errors['educ']:.4f}, "
      f"R-squared {as_reported.r2:.2f}, n = {as_reported.nobs}")
