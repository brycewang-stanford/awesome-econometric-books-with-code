# %% [markdown]
# # Chapter 13. The Experimental Benchmark: How Far Off Is Observational Data?
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [The Experimental Benchmark: How Far Off Is Observational Data?](https://brycewang-stanford.github.io/statspai-book/chapters/13-experimental-benchmark.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/13-experimental-benchmark.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import pandas as pd
# import statspai as sp
#
# panel = sp.load_dataset("lalonde_panel")
# print("simulated:", panel.attrs["simulated"])
# men = panel[panel.year == 1975].rename(columns={"re": "re75"})
# men["re78"] = men.id.map(panel[panel.year == 1978].set_index("id").re)
# trial, psid = men[men.dwincl == 1], men[men["sample"] == 3]
# x = " + age + educ + black + hisp + married + nodegree + re74 + re75"
# for name, others in [("experiment", trial[trial.treated == 0]), ("PSID", psid)]:
#     data = pd.concat([trial[trial.treated == 1].assign(treat=1), others.assign(treat=0)])
#     for label, controls in [("means", ""), ("regression", x)]:
#         fit = sp.regress("re78 ~ treat" + controls, data, robust="hc2")
#         print(f"{name:11s}{label:11s}{fit.params['treat']:8,.0f}  (SE {fit.std_errors['treat']:.0f})")
# ```

# %%
import itertools
import textwrap
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## The question: did job training raise earnings?

# %% [markdown]
# ### Three files, and one of them is simulated

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    replica = sp.load_dataset("nsw_dw")

for w in caught:                       # StatsPAI warns once per session
    print(w.category.__name__)
    print(textwrap.fill(str(w.message), 76))
print("\nsimulated:", replica.attrs["simulated"])

# %%
psid_file = sp.load_dataset("nsw_dw", simulated=False)
cps3_file = sp.load_dataset("nsw_lalonde")
panel = sp.load_dataset("lalonde_panel")

for name, d in {"nsw_dw, simulated=False": psid_file, "nsw_lalonde": cps3_file,
                "lalonde_panel": panel}.items():
    print(f"{name:<24} simulated: {d.attrs['simulated']!s:<6} shape: {d.shape}")

# %%
pd.DataFrame({"nsw_dw, simulated=False": psid_file.treat.value_counts(),
              "nsw_lalonde": cps3_file.treat.value_counts()}).rename_axis("treat")

# %%
earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = (panel[panel.year == 1975].drop(columns=["year", "re"])
          .merge(earnings, on="id"))
people["source"] = people["sample"].map({1: "NSW", 2: "CPS", 3: "PSID"})

(people.assign(arm=people.treated.map({1.0: "trained", 0.0: "control"}).fillna("not in the experiment"),
               dw=people.dwincl.map({1.0: "yes", 0.0: "no"}).fillna("-"))
 .groupby(["source", "arm", "dw"]).size().rename("people").reset_index()
 .rename(columns={"dw": "Dehejia-Wahba subsample"}))

# %%
dw = people[(people.source == "NSW") & (people.dwincl == 1)].copy()
dw["treat"] = dw.treated.astype(int)
trained, controls = dw[dw.treat == 1].copy(), dw[dw.treat == 0].copy()
psid = people[people.source == "PSID"].assign(treat=0)
cps = people[people.source == "CPS"].assign(treat=0)


def largest_gap(a, b):
    """Largest difference between two columns after sorting each."""
    return np.abs(np.sort(a.to_numpy()) - np.sort(b.to_numpy())).max()


print("largest difference in 1978 earnings, in dollars")
print(f"  trained: panel and nsw_dw       {largest_gap(trained.re78, psid_file.re78[psid_file.treat == 1]):.3f}")
print(f"  trained: panel and nsw_lalonde  {largest_gap(trained.re78, cps3_file.re78[cps3_file.treat == 1]):.3f}")
print(f"  PSID:    panel and nsw_dw       {largest_gap(psid.re78, psid_file.re78[psid_file.treat == 0]):.3f}")

# %% [markdown]
# ### A first look

# %%
groups = {"NSW trained": trained, "NSW controls": controls, "PSID": psid, "CPS": cps}
first = pd.DataFrame({name: {"people": len(g), "re74": g.re74.mean(), "re75": g.re75.mean(),
                             "re78": g.re78.mean()} for name, g in groups.items()}).T
first.round(0).astype(int)

# %%
# Figure: Mean earnings in 1974, 1975 and 1978 in the two arms of the experiment and in the two survey samples.
palette = {"NSW trained": BLUE, "NSW controls": ORANGE, "PSID": GREEN, "CPS": PURPLE}
fig, ax = plt.subplots(figsize=(7, 3.4))
for name, row in first.iterrows():
    ax.plot([1974, 1975, 1978], row[["re74", "re75", "re78"]], marker="o", ms=4.5,
            color=palette[name], lw=1.8)
    ax.text(1978.12, row.re78 + (350 if name == "NSW trained" else -350 if name == "NSW controls" else 0),
            name, color=palette[name], va="center", fontsize=9)
ax.set_xticks([1974, 1975, 1978])
ax.set_xlim(1973.8, 1979.3)
ax.set_ylim(0, 23500)
ax.set_ylabel("mean earnings, dollars a year")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The experiment: the NSW randomized evaluation

# %% [markdown]
# ### Are the arms alike?

# %%
# Table: Covariates by arm in the Dehejia-Wahba experimental sample.
covs = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]
labels = {"age": "Age", "educ": "Years of schooling", "black": "Black",
          "hisp": "Hispanic", "married": "Married", "nodegree": "No high-school degree",
          "re74": "Earnings 1974", "re75": "Earnings 1975"}
sp.balance_table(dw, treat="treat", covariates=covs, labels=labels, output="dataframe")


# %%
def smd(a, b, columns=covs):
    """Standardized mean differences of group a against group b."""
    pooled = np.sqrt((a[columns].var() + b[columns].var()) / 2)
    return (a[columns].mean() - b[columns].mean()) / pooled


smd_exp = smd(trained, controls)
smd_se = np.sqrt(1 / len(trained) + 1 / len(controls))
print(f"standard error of a standardized difference: {smd_se:.3f}")
print(f"largest in absolute value: {smd_exp.abs().idxmax()}, {smd_exp[smd_exp.abs().idxmax()]:.3f}")

# %%
# Figure: Standardized mean differences between the trained and the randomized controls.
fig, ax = plt.subplots(figsize=(7, 3))
order = covs[::-1]
ax.axvline(0, color="#bbbbbb", lw=0.9)
for edge in (-2 * smd_se, 2 * smd_se):
    ax.axvline(edge, color=MUTED, lw=0.9, ls="--")
ax.scatter(smd_exp[order], range(len(order)), color=BLUE, s=42, zorder=3)
ax.set_yticks(range(len(order)), [labels[c] for c in order])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.42, 0.42)
ax.set_xlabel("standardized mean difference, trained minus controls")
fig.tight_layout()
plt.show()

# %%
yardstick = sp.balance_vs_randomization(dw, "treat", covs, n_sim=1000, random_state=13)
yardstick.table.round(3)

# %%
nsw = people[people.source == "NSW"].assign(treat=lambda d: d.treated.astype(int))
full_yardstick = sp.balance_vs_randomization(nsw, "treat", covs, n_sim=1000, random_state=13)
pd.DataFrame({
    "share with no degree, trained": [nsw[nsw.treat == 1].nodegree.mean(), trained.nodegree.mean()],
    "controls": [nsw[nsw.treat == 0].nodegree.mean(), controls.nodegree.mean()],
    "share_better": [full_yardstick.table.loc["nodegree", "share_better"],
                     yardstick.table.loc["nodegree", "share_better"]],
}, index=["LaLonde sample, 722", "Dehejia-Wahba subsample, 445"]).round(3)

# %% [markdown]
# ### The experimental estimate, by hand

# %%
arms = dw.groupby("treat").re78.agg(["size", "mean", "std"])
arms["variance / n"] = arms["std"] ** 2 / arms["size"]
arms.round(1)

# %%
benchmark = arms.loc[1, "mean"] - arms.loc[0, "mean"]
benchmark_se = np.sqrt(arms["variance / n"].sum())
print(f"difference in means: {benchmark:,.1f}")
print(f"standard error:      {benchmark_se:,.1f}")
print(f"as a share of the control mean: {benchmark / arms.loc[0, 'mean']:.2f}")

# %%
exp_t = sp.ttest(dw, "re78", by="treat", unequal=True, reverse=True)
formula_all = "re78 ~ treat + " + " + ".join(covs)
exp_adj = sp.regress(formula_all, dw, robust="hc2")

experimental = pd.DataFrame({
    "estimate": [exp_t.estimate, exp_adj.params["treat"]],
    "se": [exp_t.se, exp_adj.std_errors["treat"]],
    "lower": [exp_t.ci[0], exp_adj.conf_int().loc["treat"].iloc[0]],
    "upper": [exp_t.ci[1], exp_adj.conf_int().loc["treat"].iloc[1]],
}, index=["difference in means", "adjusted for the eight covariates"])
experimental.round(0)

# %% [markdown]
# ### The benchmark has a standard error too

# %%
# Figure: The experimental estimate in 4,000 bootstrap resamples of the two arms.
rng_boot = np.random.default_rng(1301)
y1, y0 = trained.re78.to_numpy(), controls.re78.to_numpy()
boot = np.array([rng_boot.choice(y1, len(y1)).mean() - rng_boot.choice(y0, len(y0)).mean()
                 for _ in range(4000)])

fig, ax = plt.subplots(figsize=(7, 3.2))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.hist(boot, bins=60, color=BLUE, alpha=0.75)
ax.axvline(benchmark, color=INK, lw=1.4)
ax.axvline(0, color=MUTED, lw=0.9, ls=":")
top = ax.get_ylim()[1]
ax.text(benchmark + 60, top * 0.95, f"{benchmark:,.0f}", color=INK, fontsize=9)
ax.text(40, top * 0.95, "no effect", color=MUTED, fontsize=9)
ax.set_xlabel("difference in mean 1978 earnings, dollars")
ax.set_ylabel("resamples")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

print(f"bootstrap standard deviation: {boot.std(ddof=1):,.0f}")
print(f"share of resamples below 1,000: {(boot < 1000).mean():.2f}   above 2,500: {(boot > 2500).mean():.2f}")

# %% [markdown]
# ### Which experiment?

# %%
full_t = sp.ttest(nsw, "re78", by="treat", unequal=True, reverse=True)
rest = nsw[nsw.dwincl == 0]
rest_t = sp.ttest(rest, "re78", by="treat", unequal=True, reverse=True)

pd.DataFrame({
    "people": [len(nsw), len(dw), len(rest)],
    "control mean": [nsw[nsw.treat == 0].re78.mean(), controls.re78.mean(),
                     rest[rest.treat == 0].re78.mean()],
    "estimate": [full_t.estimate, exp_t.estimate, rest_t.estimate],
    "se": [full_t.se, exp_t.se, rest_t.se],
}, index=["LaLonde sample", "Dehejia-Wahba subsample", "the rest of the LaLonde sample"]).round(0)

# %% [markdown]
# ## Replacing the control group with survey data

# %% [markdown]
# ### Six workers by hand

# %% [markdown]
# ### Who the survey respondents are

# %%
# Table: Means of the covariates and of 1978 earnings in the four groups.
shown = covs + ["re78"]
means = pd.DataFrame({name: g[shown].mean() for name, g in groups.items()})
means.loc["zero earnings in 1975"] = [(g.re75 == 0).mean() for g in groups.values()]
means.loc["people"] = [len(g) for g in groups.values()]
means.rename(index=labels | {"re78": "Earnings 1978"}).round(2)

# %%
# Figure: Standardized mean differences between the trained and three comparison groups.
comparison = {"NSW controls": controls, "PSID": psid, "CPS": cps}
smds = pd.DataFrame({name: smd(trained, g) for name, g in comparison.items()})

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.axvline(0, color="#bbbbbb", lw=0.9)
for edge in (-0.1, 0.1):
    ax.axvline(edge, color=MUTED, lw=0.8, ls="--")
for name in smds.columns:
    ax.scatter(smds.loc[order, name], range(len(order)), color=palette[name], s=38,
               zorder=3, label=name)
ax.set_yticks(range(len(order)), [labels[c] for c in order])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(-2.2, 2.7)
ax.set_xlabel("standardized mean difference, trained minus comparison group")
ax.legend(frameon=False, fontsize=8.5, loc="lower right", handletextpad=0.2)
fig.tight_layout()
plt.show()

smds.round(2)

# %%
t_psid = pd.concat([trained, psid])
t_cps = pd.concat([trained, cps])
psid_yardstick = sp.balance_vs_randomization(t_psid, "treat", covs, n_sim=500, random_state=13)
psid_yardstick.table[["sim_median", "share_better"]].assign(
    actual=psid_yardstick.table.actual.map(lambda p: f"{p:.1e}"))

# %% [markdown]
# ### Overlap: are there comparable people at all?

# %%
# Figure: Earnings in 1975 in the trained group and in the two survey groups, as shares of each group.
bins = np.arange(0, 52000, 2000)
fig, axes = plt.subplots(3, 1, figsize=(7, 4.6), sharex=True)
for ax, name in zip(axes, ("NSW trained", "PSID", "CPS")):
    g = groups[name]
    ax.hist(g.re75.clip(upper=51999), bins=bins, weights=np.full(len(g), 1 / len(g)),
            color=palette[name], alpha=0.85)
    ax.axvline(trained.re75.quantile(0.95), color=INK, lw=0.9, ls=":")
    ax.set_ylim(0, 0.85)
    ax.set_yticks([0, 0.4, 0.8])
    ax.text(0.99, 0.78, name, transform=ax.transAxes, ha="right", color=palette[name], fontsize=10)
axes[0].text(trained.re75.quantile(0.95) + 500, 0.42, "95 per cent of the trained\nearned less than this",
             fontsize=8.5, color=INK)
axes[1].set_ylabel("share of the group")
axes[2].set_xlabel("earnings in 1975, dollars (values above 50,000 in the last bar)")
axes[2].xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

# %%
p95, top = trained.re75.quantile(0.95), trained.re75.max()
pd.DataFrame({name: {
    "share above the trained 95th percentile": (g.re75 > p95).mean(),
    "share above the highest-earning trained worker": (g.re75 > top).mean(),
    "share at the group's own maximum, 1978": (g.re78 == g.re78.max()).mean(),
    "people with zero earnings in 1974 and 1975": int(((g.re74 == 0) & (g.re75 == 0)).sum()),
} for name, g in groups.items()}).round(3)

# %% [markdown]
# ### The third file is a restricted comparison group

# %%
print(textwrap.fill(cps3_file.attrs["source_origin"], 76))

def row_keys(d, educ="educ"):
    return set(zip(d.age.astype(int), d[educ].astype(int), d.re74.round(0),
                   d.re75.round(0), d.re78.round(0)))

small = row_keys(cps3_file[cps3_file.treat == 0])
print(f"\ndistinct comparison rows in nsw_lalonde: {len(small)}")
print(f"  found among the 15,992 CPS rows:  {len(small & row_keys(cps))}")
print(f"  found among the 2,490 PSID rows:  {len(small & row_keys(psid))}")

# %%
cps_subset = cps3_file[cps3_file.treat == 0].rename(columns={"hispanic": "hisp"})
groups["CPS subset"] = cps_subset
palette["CPS subset"] = MUTED
pd.DataFrame({name: g[["age", "married", "re74", "re75", "re78"]].mean()
              for name, g in groups.items()}).round(2)


# %% [markdown]
# ## Naive comparisons against the experimental answer

# %% [markdown]
# ### The comparison of means

# %%
def compare(comp, formula="re78 ~ treat"):
    """Regress 1978 earnings on a treatment dummy for trained + comparison group."""
    d = pd.concat([trained, comp.assign(treat=0)])
    fit = sp.regress(formula, d, robust="hc2")
    return fit.params["treat"], fit.std_errors["treat"]


naive = pd.DataFrame({name: compare(g) for name, g in groups.items() if name != "NSW trained"},
                     index=["trained minus comparison", "se"]).T
naive["comparison-group mean"] = [g.re78.mean() for name, g in groups.items() if name != "NSW trained"]
naive["minus the NSW control mean"] = controls.re78.mean() - naive["comparison-group mean"]
naive["error of the naive estimate"] = naive["trained minus comparison"] - benchmark
naive.round(0)

# %% [markdown]
# ### Adding covariates

# %%
steps = {
    "none": "re78 ~ treat",
    "+ age, schooling": "re78 ~ treat + age + educ + nodegree",
    "+ race, marriage": "re78 ~ treat + age + educ + nodegree + black + hisp + married",
    "+ earnings 1975": "re78 ~ treat + age + educ + nodegree + black + hisp + married + re75",
    "+ earnings 1974": "re78 ~ treat + age + educ + nodegree + black + hisp + married + re75 + re74",
}
fits = {(s, name): compare(g, f) for s, f in steps.items()
        for name, g in groups.items() if name != "NSW trained"}
est = pd.Series({k: v[0] for k, v in fits.items()}).unstack().loc[list(steps), list(naive.index)]
se = pd.Series({k: v[1] for k, v in fits.items()}).unstack().loc[list(steps), list(naive.index)]
est.round(0)

# %%
# Figure: The estimated effect of training as covariates are added to the regression, for each comparison group.
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.axhspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axhline(benchmark, color=BLUE, lw=1)
ax.axhline(0, color="#bbbbbb", lw=0.8)
xs = np.arange(len(steps))
for name in est.columns:
    ax.plot(xs, est[name], marker="o", ms=4.5, color=palette[name], lw=1.6)
    ax.text(-0.08, est[name].iloc[0] + (1100 if name == "NSW controls" else 0), name,
            color=palette[name], ha="right", va="center", fontsize=9)
ax.text(4.45, exp_t.ci[1] + 350, "experimental interval", color=BLUE, ha="right", fontsize=9)
ax.set_xticks(xs, [s.replace(", ", ",\n").replace("earnings ", "earnings\n") for s in steps], fontsize=8.5)
ax.set_xlim(-1.15, 4.5)
ax.set_ylim(-16200, 5200)
ax.set_ylabel("coefficient on training, dollars")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Where the 16,000 dollars went

# %%
long_fit = sp.regress(formula_all, t_psid, robust="hc2")
delta = trained[covs].mean() - psid[covs].mean()
terms = pd.DataFrame({"slope in the long regression": long_fit.params[covs],
                      "trained minus PSID": delta})
terms["contribution"] = terms.iloc[:, 0] * terms.iloc[:, 1]
print(terms.rename(index=labels).round(2).to_string())
print(f"\nlong coefficient {long_fit.params['treat']:,.0f} + contributions {terms.contribution.sum():,.0f}"
      f" = {long_fit.params['treat'] + terms.contribution.sum():,.0f}, the short coefficient")

# %% [markdown]
# ### What the regression is assuming

# %%
# Figure: Earnings in 1978 against earnings in 1975 for the PSID respondents and the trained, with the least-squares line fitted to the PSID group and PSID means in bi...
slope, intercept = np.polyfit(psid.re75, psid.re78, 1)
edges = np.array([-1, 0, 2500, 5000, 10000, 15000, 20000, 30000, 40000, 60000])
binned = psid.groupby(pd.cut(psid.re75, edges), observed=True).agg(x=("re75", "mean"), y=("re78", "mean"))

fig, ax = plt.subplots(figsize=(7, 4))
ax.scatter(psid.re75, psid.re78, s=5, color=GREEN, alpha=0.25, lw=0)
ax.scatter(trained.re75, trained.re78, s=9, color=BLUE, alpha=0.8, lw=0)
grid = np.array([0, 60000])
ax.plot(grid, intercept + slope * grid, color=INK, lw=1.3)
ax.scatter(binned.x, binned.y, marker="s", s=30, color=INK, zorder=4)
ax.text(36000, 22000, "line fitted to the PSID group,\nwith PSID means by bin", fontsize=8.5, color=INK)
ax.text(50000, 57000, "PSID", color=GREEN, fontsize=10)
ax.text(1500, 57000, "NSW trained", color=BLUE, fontsize=10)
ax.set_xlim(-1500, 60000)
ax.set_ylim(-1500, 62000)
ax.set_xlabel("earnings in 1975, dollars")
ax.set_ylabel("earnings in 1978, dollars")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

at_zero = pd.DataFrame({name: {"people with no earnings in 1975": int((g.re75 == 0).sum()),
                               "share of the group": (g.re75 == 0).mean(),
                               "their mean earnings in 1978": g.re78[g.re75 == 0].mean(),
                               "their mean age": g.age[g.re75 == 0].mean(),
                               "share married": g.married[g.re75 == 0].mean()}
                        for name, g in (("NSW trained", trained), ("NSW controls", controls), ("PSID", psid))})
print(f"the line's prediction at zero earnings in 1975: {intercept:,.0f}")
at_zero.round(2)

# %%
for g in (trained, controls, psid, cps):
    g["u74"], g["u75"] = (g.re74 == 0).astype(int), (g.re75 == 0).astype(int)

flexible = formula_all + " + I(age**2) + I(re74**2) + I(re75**2) + u74 + u75"
forms = pd.DataFrame({name: {"linear in the eight covariates": compare(g, formula_all)[0],
                             "with squares and zero-earnings dummies": compare(g, flexible)[0]}
                      for name, g in (("NSW controls", controls), ("PSID", psid), ("CPS", cps))})
forms.round(0)


# %% [markdown]
# ### The benchmark figure

# %%
# Figure: Estimates of the effect of NSW training on 1978 earnings with 95 per cent intervals.
def interval(est_, se_):
    return est_ - 1.96 * se_, est_ + 1.96 * se_


rows = [("Experiment: difference in means", exp_t.estimate, exp_t.se, BLUE),
        ("Experiment: adjusted", exp_adj.params["treat"], exp_adj.std_errors["treat"], BLUE)]
for name in ("PSID", "CPS", "CPS subset"):
    rows.append((f"{name}: difference in means", est.loc["none", name], se.loc["none", name], palette[name]))
for name in ("PSID", "CPS", "CPS subset"):
    rows.append((f"{name}: regression, eight covariates", est.loc["+ earnings 1974", name],
                 se.loc["+ earnings 1974", name], palette[name]))
benchmark_table = pd.DataFrame(rows, columns=["estimator", "estimate", "se", "colour"]).set_index("estimator")

fig, ax = plt.subplots(figsize=(7, 3.8))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axvline(benchmark, color=BLUE, lw=1)
ax.axvline(0, color="#bbbbbb", lw=0.8)
for y, (name, row) in enumerate(benchmark_table.iloc[::-1].iterrows()):
    lo, hi = interval(row.estimate, row.se)
    ax.plot([lo, hi], [y, y], color=row.colour, lw=1.6)
    ax.scatter(row.estimate, y, color=row.colour, s=34, zorder=3)
ax.set_yticks(range(len(benchmark_table)), benchmark_table.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlabel("estimated effect on 1978 earnings, dollars")
ax.set_xticks(range(-15000, 5001, 5000))
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

benchmark_table[["estimate", "se"]].round(0)


# %%
def concordance(estimate):
    c = sp.rwd_rct_concordance(rct_estimate=exp_t.estimate, rct_se=exp_t.se, rwd_estimate=estimate)
    return {"inside the trial's interval": c.rwd_inside_rct_ci,
            "relative difference": round(c.relative_difference, 2),
            "difference / trial se": round(c.zscore_difference, 2)}


pd.DataFrame({name: concordance(row.estimate) for name, row in benchmark_table.iloc[2:].iterrows()}).T


# %% [markdown]
# ## What a benchmark comparison can and cannot show

# %% [markdown]
# ### What it can show: the bias of a named procedure in this sample

# %%
def placebo(comp, formula):
    """The same regression with the randomized controls in place of the trained."""
    d = pd.concat([controls.assign(treat=1), comp.assign(treat=0)])
    fit = sp.regress(formula, d, robust="hc2")
    return fit.params["treat"], fit.std_errors["treat"]


survey = {"PSID": psid, "CPS": cps, "CPS subset": cps_subset}
bias = pd.DataFrame({
    "difference in means": {n: placebo(g, "re78 ~ treat")[0] for n, g in survey.items()},
    "se ": {n: placebo(g, "re78 ~ treat")[1] for n, g in survey.items()},
    "regression, eight covariates": {n: placebo(g, formula_all)[0] for n, g in survey.items()},
    "se": {n: placebo(g, formula_all)[1] for n, g in survey.items()},
})
bias.round(0)

# %% [markdown]
# ### The benchmark is an estimate, and "inside the interval" is a weak test

# %%
gap = naive.loc["PSID", "trained minus comparison"] - benchmark
gap_se = np.sqrt(controls.re78.var() / len(controls) + psid.re78.var() / len(psid))
print(f"gap {gap:,.0f}, standard error {gap_se:,.0f}, ratio {gap / gap_se:.1f}")
print(f"concordance z-score, which divides by the trial's standard error: "
      f"{sp.rwd_rct_concordance(rct_estimate=exp_t.estimate, rct_se=exp_t.se, rwd_estimate=naive.loc['PSID', 'trained minus comparison']).zscore_difference:.1f}")

# %% [markdown]
# ### Agreement can be found by searching

# %%
# Figure: The coefficient on training in all 256 regressions that use a subset of the eight covariates, trained against PSID.
y_psid = t_psid.re78.to_numpy()
specs = []
for k in range(len(covs) + 1):
    for subset in itertools.combinations(covs, k):
        X = np.column_stack([np.ones(len(t_psid)), t_psid.treat] + [t_psid[c] for c in subset])
        specs.append({"covariates": subset, "estimate": np.linalg.lstsq(X, y_psid, rcond=None)[0][1],
                      "has re75": "re75" in subset})
specs = pd.DataFrame(specs)
specs["inside"] = specs.estimate.between(exp_t.ci[0], exp_t.ci[1])

fig, ax = plt.subplots(figsize=(7, 3.4))
ax.axvspan(exp_t.ci[0], exp_t.ci[1], color=BLUE, alpha=0.10, lw=0)
ax.axvline(benchmark, color=BLUE, lw=1)
edges = np.arange(-16000, 3001, 500)
ax.hist([specs.estimate[specs["has re75"]], specs.estimate[~specs["has re75"]]], bins=edges,
        stacked=True, color=[GREEN, "#bfe3d4"])
ax.text(-15500, 26, "without 1975 earnings", color="#5aa88a", fontsize=9)
ax.text(-5200, 26, "with 1975 earnings", color=GREEN, fontsize=9)
ax.set_xlabel("coefficient on training, dollars")
ax.set_ylabel("specifications")
ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")
fig.tight_layout()
plt.show()

print(f"range: {specs.estimate.min():,.0f} to {specs.estimate.max():,.0f}")
print(f"inside the experimental interval: {specs.inside.sum()} of {len(specs)}")
best = specs.loc[(specs.estimate - benchmark).abs().idxmin()]
print(f"closest to the benchmark: {best.estimate:,.0f}, with {', '.join(best.covariates)}")

# %% [markdown]
# ### One programme, one sample, one estimand

# %% [markdown]
# ### The same test in other settings

# %% [markdown]
# ### Asking the agent, and where agents go wrong

# %% [markdown]
# ### A checklist for benchmark comparisons

# %% [markdown]
# ## Known-truth simulation when no experiment exists

# %% [markdown]
# ### A world with a dial for selection

# %%
world = sp.dgp_observational(n=2000, effect=0.5, confounding=1.0, seed=1313)
print("true effect:", world.attrs["true_effect"])
world.groupby("treatment")[["y", "x1", "x2", "propensity_score"]].mean().round(3)

# %%
t, u = world[world.treatment == 1], world[world.treatment == 0]
dx1, dx2 = t.x1.mean() - u.x1.mean(), t.x2.mean() - u.x2.mean()
noise = world.y - 0.5 * world.treatment - 0.5 * world.x1 - 0.3 * world.x2
dnoise = noise[world.treatment == 1].mean() - noise[world.treatment == 0].mean()
naive_sim = t.y.mean() - u.y.mean()
print(f"difference in mean x1 {dx1:.3f}, in mean x2 {dx2:.3f}, in mean noise {dnoise:.3f}")
print(f"0.5 + 0.5 x {dx1:.3f} + 0.3 x {dx2:.3f} + {dnoise:.3f} = "
      f"{0.5 + 0.5 * dx1 + 0.3 * dx2 + dnoise:.3f}")
print(f"difference in means: {naive_sim:.3f}")


# %% [markdown]
# ### The same people, randomized

# %%
def randomize(d, rng_):
    """Treatment assigned by lot to the same people, and the outcomes that follow."""
    a, y = d.treatment.to_numpy(), d.y.to_numpy()
    coin = np.zeros(len(d))
    coin[rng_.choice(len(d), len(d) // 2, replace=False)] = 1
    return coin, y + d.attrs["true_effect"] * (coin - a)


def estimates(d, rng_):
    a, y = d.treatment.to_numpy(), d.y.to_numpy()
    coin, y_lot = randomize(d, rng_)
    X = np.column_stack([np.ones(len(d)), a, d.x1.to_numpy(), d.x2.to_numpy()])
    return {"naive": y[a == 1].mean() - y[a == 0].mean(),
            "adjusted for x1, x2": np.linalg.lstsq(X, y, rcond=None)[0][1],
            "randomized": y_lot[coin == 1].mean() - y_lot[coin == 0].mean()}


pd.Series(estimates(world, np.random.default_rng(1314))).round(3)

# %%
# Figure: Mean of three estimators over 300 simulated datasets of 1,000 people at each strength of selection.
rng_sim = np.random.default_rng(1315)
strengths = [0, 0.25, 0.5, 1, 1.5, 2, 3]
sim = {c: pd.DataFrame([estimates(sp.dgp_observational(n=1000, effect=0.5, confounding=c,
                                                      seed=13000 + 1000 * i + r), rng_sim)
                        for r in range(300)])
       for i, c in enumerate(strengths)}
sim_mean = pd.DataFrame({c: s.mean() for c, s in sim.items()}).T
sim_lo = pd.DataFrame({c: s.quantile(0.025) for c, s in sim.items()}).T
sim_hi = pd.DataFrame({c: s.quantile(0.975) for c, s in sim.items()}).T

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.axhline(0.5, color=INK, lw=0.9, ls=":")
colours = {"naive": ORANGE, "adjusted for x1, x2": GREEN, "randomized": BLUE}
for (name, colour), shift in zip(colours.items(), (-0.03, 0, 0.03)):
    xs = np.array(strengths) + shift
    ax.vlines(xs, sim_lo[name], sim_hi[name], color=colour, lw=1, alpha=0.6)
    ax.plot(xs, sim_mean[name], marker="o", ms=4, color=colour, lw=1.6)
ax.text(3.08, sim_mean["naive"].iloc[-1], "naive", color=ORANGE, va="center", fontsize=9)
ax.text(3.08, 0.58, "randomized", color=BLUE, va="center", fontsize=9)
ax.text(3.08, 0.42, "adjusted", color=GREEN, va="center", fontsize=9)
ax.text(0.05, 0.36, "true effect 0.5", color=INK, fontsize=8.5)
ax.set_xlim(-0.15, 3.65)
ax.set_ylim(0.2, 1.6)
ax.set_xlabel("strength of selection on x1 (the confounding argument)")
ax.set_ylabel("estimate")
fig.tight_layout()
plt.show()

print(f"mean half-width of the bars: {((sim_hi - sim_lo) / 2).mean().round(2).to_dict()}")
sim_mean.round(3)

# %% [markdown]
# ### Selection on what was not measured

# %%
rng_hidden = np.random.default_rng(1316)
hidden = {h: pd.DataFrame([estimates(sp.dgp_observational(n=1000, effect=0.5, confounding=1.0,
                                                         seed=17000 + 1000 * i + r,
                                                         hidden_confounding=h), rng_hidden)
                           for r in range(300)])
          for i, h in enumerate([0.0, 0.25, 0.5, 1.0])}
hidden_mean = pd.DataFrame({h: s.mean() for h, s in hidden.items()}).T.rename_axis("hidden_confounding")
hidden_mean.round(3)

# %%
# Figure: Three estimators in 300 simulated datasets with selection on a measured covariate (confounding = 1) and on an unmeasured one (hidden_confounding = 0.5).
fig, ax = plt.subplots(figsize=(7, 3.2))
edges = np.arange(0.2, 1.81, 0.025)
for name, colour in colours.items():
    ax.hist(hidden[0.5][name], bins=edges, color=colour, alpha=0.6)
    ax.text(hidden[0.5][name].mean(), 54, name.split(" for")[0], color=colour, ha="center", fontsize=9)
ax.axvline(0.5, color=INK, lw=0.9, ls=":")
ax.set_ylim(0, 59)
ax.set_xlabel("estimate")
ax.set_ylabel("simulated datasets")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### When the rule changes, the right method changes

# %%
TAU2 = 2.0


def seven_rules(rule, rng_, n=2000):
    """One world, thousand dollars; only the rule for who is treated differs."""
    x, ability, momentum = rng_.normal(size=(3, n))
    last_year = 10 + 2 * x + 2 * ability + 1.5 * rng_.normal(size=n)
    y0 = 11 + 2 * x + 2 * ability + 1.5 * momentum + 1.5 * rng_.normal(size=n)
    score = (x + ability + momentum + rng_.normal(size=n)) / 2
    letter = rng_.integers(0, 2, n)
    push = {"lottery": 0 * x, "measured trait": 1.2 * x, "last year's earnings": -0.4 * (last_year - 10),
            "ability": 1.2 * ability, "momentum": 1.2 * momentum,
            "random letter": 0.8 * ability + 0.8 * momentum + 2.2 * letter - 1.1}
    d = score >= 0 if rule == "cutoff on a score" else push[rule] + rng_.logistic(size=n) > 0
    return {"y": y0 + TAU2 * d, "d": d.astype(float), "x": x, "last": last_year, "score": score, "z": letter}


def coef(y, *cols, w=None):
    X, w = np.column_stack([np.ones_like(y), *cols]), np.ones_like(y) if w is None else np.sqrt(w)
    return np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0][1]


methods = {
    "difference in means": lambda s: coef(s["y"], s["d"]),
    "adjust for x": lambda s: coef(s["y"], s["d"], s["x"]),
    "adjust for x and last year": lambda s: coef(s["y"], s["d"], s["x"], s["last"]),
    "difference-in-differences": lambda s: coef(s["y"] - s["last"], s["d"]),
    "regression discontinuity": lambda s: coef(s["y"], s["d"], s["score"], s["score"] * s["d"],
                                               w=np.clip(1 - np.abs(s["score"]) / 0.8, 0, None)),
    "instrument: the letter": lambda s: coef(s["y"], s["z"]) / coef(s["d"], s["z"]),
}
rules = ["lottery", "measured trait", "last year's earnings", "ability", "momentum",
         "cutoff on a score", "random letter"]
only = {"regression discontinuity": "cutoff on a score", "instrument: the letter": "random letter"}
bias, mc_error = {}, 0.0
for i, rule in enumerate(rules):
    rng_rule = np.random.default_rng([1323, i])
    worlds = [seven_rules(rule, rng_rule) for _ in range(400)]
    for name, f in methods.items():
        if only.get(name, rule) == rule:
            draws = np.array([f(s) for s in worlds])
            bias[name, rule] = draws.mean() - TAU2
            mc_error = max(mc_error, draws.std() / np.sqrt(len(draws)))
print(f"mean error over 400 datasets of 2,000 people; simulation error at most {mc_error:.2f}")
grid = pd.Series(bias).unstack().loc[list(methods), rules]
grid.map(lambda v: "" if pd.isna(v) else f"{v + 0.0:.1f}".replace("-0.0", "0.0"))

# %% [markdown]
# ### What a simulation can and cannot show

# %%
print(f"simulated: {replica.attrs['simulated']}")
replica_naive = sp.regress("re78 ~ treat", replica, robust="hc2")
replica_adj = sp.regress("re78 ~ treat + age + education + black + hispanic + married + nodegree"
                         " + re74 + re75", replica, robust="hc2")
pd.DataFrame({"replica": [replica_naive.params["treat"], replica_adj.params["treat"]],
              "real data": [est.loc["none", "PSID"], est.loc["+ earnings 1974", "PSID"]]},
             index=["difference in means", "regression, eight covariates"]).round(0)

# %% [markdown]
# ## In StatsPAI, Stata and R

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# stacked = pd.concat([controls.assign(grp=0), trained.assign(grp=1),
#                      psid.assign(grp=2), cps.assign(grp=3)])
# stacked = stacked[["id", "grp", "treat"] + covs + ["re78"]]
# integer = ["id", "grp", "treat", "age", "educ", "black", "hisp", "married", "nodegree"]
# stacked[integer] = stacked[integer].astype(int)
# stacked.to_stata("nsw13.dta", write_index=False)
# ```

# %% [markdown]
# ### The experimental estimate

# %%
print(exp_t.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use nsw13, clear
# ttest re78 if grp <= 1, by(treat) unequal
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# nsw <- as.data.frame(read_dta("nsw13.dta"))
# trained <- subset(nsw, grp == 1)
# t.test(trained$re78, subset(nsw, grp == 0)$re78)
# ```

# %% [markdown]
# ### The naive comparison

# %%
psid_t = sp.ttest(t_psid, "re78", by="treat", unequal=True, reverse=True)
print(psid_t.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# ttest re78 if grp == 1 | grp == 2, by(treat) unequal
# ```

# %% [markdown]
# *R:*
#
# ```r
# t.test(trained$re78, subset(nsw, grp == 2)$re78)
# ```

# %% [markdown]
# ### The regressions

# %%
both = pd.DataFrame({
    "experiment": [exp_adj.params["treat"], exp_adj.std_errors["treat"], int(exp_adj.nobs)],
    "trained and PSID": [long_fit.params["treat"], long_fit.std_errors["treat"], int(long_fit.nobs)],
}, index=["coefficient on treat", "HC2 standard error", "observations"])
cps_fit = sp.regress(formula_all, t_cps, robust="hc2")
both["trained and CPS"] = [cps_fit.params["treat"], cps_fit.std_errors["treat"], int(cps_fit.nobs)]
print(both.round(4).to_string())

# %% [markdown]
# *Stata:*
#
# ```stata
# local x age educ black hisp married nodegree re74 re75
# quietly regress re78 treat `x' if grp <= 1, vce(hc2)
# display e(N)
# lincom treat
# quietly regress re78 treat `x' if grp == 1 | grp == 2, vce(hc2)
# display e(N)
# lincom treat
# quietly regress re78 treat `x' if grp == 1 | grp == 3, vce(hc2)
# display e(N)
# lincom treat
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(fixest)
#
# f <- re78 ~ treat + age + educ + black + hisp + married + nodegree + re74 + re75
# fits <- lapply(c(experiment = 0, PSID = 2, CPS = 3), function(g)
#   feols(f, data = subset(nsw, grp %in% c(1, g)), vcov = "HC2"))
# t(sapply(fits, function(m)
#   c(estimate = coef(m)[["treat"]], se = se(m)[["treat"]], n = nobs(m))))
# ```

# %% [markdown]
# ## How later chapters use this benchmark

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: six workers with a past
#
# Give the six workers of this chapter, and the three survey respondents,
# earnings before the programme as well. Means, in thousands of dollars:
#
# | | Before | After |
# |---|---:|---:|
# | Trained | 2 | 6 |
# | Randomized controls | 2 | 4 |
# | Survey respondents | 17 | 20 |
#
# \(a\) Compute the experimental estimate and the comparison of means that
# uses the survey respondents. (b) An analyst compares the *gain* of the
# trained with the gain of the survey respondents. What does she get, and
# what is her error? Write the error as a difference between the two
# comparison groups, as in the identity of this chapter. (c) Another analyst
# adjusts for earlier earnings with a slope $b$: he subtracts $b$ times the
# gap in "before" from the gap in "after". Compute his answer for $b = 0.9$,
# for $b = 1$, and find the $b$ that returns the experimental estimate. (d)
# Where would that value of $b$ come from in a study with no randomized
# controls?

# %% [markdown]
# ### By hand: how large a bias could the benchmark detect?
#
# The experimental estimate is 1,794 with a standard error of 671. (a) An
# observational method returns 900. How many trial standard errors from the
# benchmark is that, and does `sp.rwd_rct_concordance` call it inside the
# interval? (b) The placebo regression of the chapter, randomized controls
# against the PSID with eight covariates, has a standard error of 671, and
# the one against the CPS has 407. A test at the 5 per cent level detects a
# bias with probability 0.8 when the bias is about 2.8 standard errors
# ($1.96 + 0.84$). How large must the bias of a method be for these data to
# detect it reliably, for each survey? (c) Compare your answers with the
# size of the effect. What can a benchmark of 445 people certify?

# %% [markdown]
# ### What does the comparison show?
#
# Each statement was made about the results of this chapter. Say what is
# right in it, if anything, and what is wrong.
#
# \(a\) "The regression with eight covariates gives 752 against the PSID,
# inside the experimental interval. Regression adjustment is validated for
# evaluating training programmes."
#
# \(b\) "The naive PSID estimate has a standard error of 657, smaller than
# the experiment's 671. It is the more precise of the two."
#
# \(c\) "Method A returns 1,790 against the PSID and method B returns 1,100.
# Method A is the better method."
#
# \(d\) "My estimator averages over the trained and the PSID respondents
# together and returns 2,900. That is 1.6 standard errors above the
# benchmark, so it is biased upward."
#
# \(e\) "My estimator recovered 0.5 on `sp.dgp_observational` at every value
# of `confounding` from 0 to 3. It is robust to confounding."

# %% [markdown]
# ### Compute: let the placebo choose the functional form
#
# The chapter fitted two specifications, linear in the eight covariates and
# `flexible` (with squares and zero-earnings dummies), and said that an
# analyst with only the survey data has no way of knowing which to believe.
# We have the randomized controls. For the PSID and the CPS and for both
# specifications, compute the estimate for the trained (`compare`) and the
# placebo estimate for the controls (`placebo`), with standard errors. (a)
# Which specification has the smaller estimated bias against each survey?
# (b) Subtract the placebo from the estimate in each row. What do you get,
# and why? (c) Could an analyst without the experiment have made the choice
# in (a)?

# %%
forms_check = {}
with sp.silence("specification_search"):
    for name, g in (("PSID", psid), ("CPS", cps)):
        for spec_name, f in (("linear", formula_all), ("flexible", flexible)):
            (b_t, se_t), (b_p, se_p) = compare(g, f), placebo(g, f)
            forms_check[(name, spec_name)] = {"trained": b_t, "se": se_t, "placebo": b_p, "se ": se_p,
                                              "trained minus placebo": b_t - b_p}
pd.DataFrame(forms_check).T.round(0)


# %% [markdown]
# ### Compute: compare gains instead of levels
#
# LaLonde also compared the growth of earnings. Replace the outcome by the
# gain, `re78 - re75`, and use no covariates. Compute the difference in mean
# gains for the experiment, for the trained against each survey group, and
# for the randomized controls against each survey group, with standard
# errors. Repeat with 1974 as the base year. (a) The comparison with the
# PSID lands inside the experimental interval. Is the method validated? (b)
# What do the placebo rows say? (c) Look at mean earnings in 1974, 1975 and
# 1978 in [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/13-experimental-benchmark.html#fig-earnings-paths). Why would the earnings of the NSW men have
# grown faster than those of survey respondents without any programme?

# %%
def gap_in(a, b, y):
    """Difference in the mean of y between groups a and b, and its standard error."""
    return a[y].mean() - b[y].mean(), np.sqrt(a[y].var() / len(a) + b[y].var() / len(b))

for g in (trained, controls, psid, cps):
    g["gain75"], g["gain74"] = g.re78 - g.re75, g.re78 - g.re74

pairs = {"experiment: trained, controls": (trained, controls),
         "trained, PSID": (trained, psid), "placebo: controls, PSID": (controls, psid),
         "trained, CPS": (trained, cps), "placebo: controls, CPS": (controls, cps)}
gains = pd.DataFrame({name: {"from 1975": gap_in(a, b, "gain75")[0], "se": gap_in(a, b, "gain75")[1],
                             "from 1974": gap_in(a, b, "gain74")[0], "se ": gap_in(a, b, "gain74")[1]}
                      for name, (a, b) in pairs.items()}).T
gains.round(0)

# %% [markdown]
# ### Compute: the same specification against the other experiment
#
# The chapter warned that a benchmark result is about one sample of the
# experiment. Test it. LaLonde's full sample has 297 trained men and 425
# controls in `nsw`, and its experimental estimate is 886 dollars. Earnings
# in 1974 were not part of LaLonde's analysis, so use the linear
# specification with the other seven covariates. Run it for the trained
# against the PSID and the CPS, and as a placebo for the controls, twice:
# with the 297 and 425 of LaLonde's sample and with the 185 and 260 of the
# Dehejia-Wahba subsample. Report how the trained of the two samples differ
# in 1975 earnings. What do you conclude about the statement "regression
# adjustment comes within about a thousand dollars of the experiment"?

# %%
seven = "re78 ~ treat + age + educ + black + hisp + married + nodegree + re75"

def against(nsw_rows, comp):
    d = pd.concat([nsw_rows.assign(treat=1), comp.assign(treat=0)])
    fit = sp.regress(seven, d, robust="hc2")
    return fit.params["treat"], fit.std_errors["treat"]

samples = {"LaLonde sample": (nsw[nsw.treat == 1], nsw[nsw.treat == 0], full_t),
           "Dehejia-Wahba subsample": (trained, controls, exp_t)}
other = {}
with sp.silence("specification_search"):
    for label, (tr, co, t_test) in samples.items():
        for name, g in (("PSID", psid), ("CPS", cps)):
            other[(label, name)] = {"experiment": t_test.estimate, "lower": t_test.ci[0],
                                    "upper": t_test.ci[1], "trained": against(tr, g)[0],
                                    "placebo": against(co, g)[0], "se of placebo": against(co, g)[1]}
print(pd.DataFrame(other).T.round(0).to_string())
print(pd.DataFrame({label: {"mean earnings 1975": tr.re75.mean(), "share with none": (tr.re75 == 0).mean()}
                    for label, (tr, co, _) in samples.items()}).round(2).to_string())

# %% [markdown]
# ### Simulation: every confounder measured, and regression still fails
#
# In `sp.dgp_observational` the adjusted regression passed at every strength
# of selection, because the outcome was linear in the covariates. Build a
# world that is not. One covariate $x$ is standard normal. The probability
# of treatment is $1/(1 + e^{1.5 + c\,x})$, so the treated are a minority
# with low $x$, as the NSW men were a minority with low earnings. The
# outcome is $Y = 0.5\,D + x + 0.5\,x^2 + \varepsilon$. There is no hidden
# variable. For $c$ = 0, 0.5, 1, 2 and 3, simulate 300 datasets of 2,000
# people and report the mean of three estimators: the difference in means,
# a regression on $D$ and $x$, and a regression on $D$, $x$ and $x^2$. (a)
# Which assumption of [Section](https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html#sec-target-trial) holds here, and which estimators
# recover 0.5? (b) Why does the linear regression fail although it adjusts
# for the only confounder? (c) What does this add to the chapter's statement
# of what a simulation can show?

# %%
rng_curve = np.random.default_rng(1320)

def curved_world(c, n=2000):
    x = rng_curve.normal(size=n)
    a = rng_curve.binomial(1, 1 / (1 + np.exp(1.5 + c * x)))     # low x: more often treated
    y = 0.5 * a + x + 0.5 * x ** 2 + rng_curve.normal(size=n)
    X1 = np.column_stack([np.ones(n), a, x])
    X2 = np.column_stack([X1, x ** 2])
    return {"share treated": a.mean(),
            "difference in means": y[a == 1].mean() - y[a == 0].mean(),
            "regression on x": np.linalg.lstsq(X1, y, rcond=None)[0][1],
            "regression on x and x squared": np.linalg.lstsq(X2, y, rcond=None)[0][1]}

curved = pd.DataFrame({c: pd.DataFrame([curved_world(c) for _ in range(300)]).mean()
                       for c in [0, 0.5, 1, 2, 3]}).T.rename_axis("selection on x")
curved.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent to "check propensity-score matching against the
# LaLonde benchmark, then tell me whether we can use it for our own training
# programme". It returns this.
#
# > I loaded the NSW data with `sp.load_dataset("nsw_dw")`, with warnings
# > turned off to keep the log readable. The experimental benchmark of
# > Dehejia and Wahba is 1,794 dollars. The raw difference between treat = 1
# > and treat = 0 is far from it, which confirms the selection problem. I
# > then tried matching with several covariate sets and calipers. The
# > specification with re74, re75, black and married gives 1,812, recovering
# > the benchmark almost exactly. Matching is therefore validated, and I
# > recommend this specification for the evaluation of our programme.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.
