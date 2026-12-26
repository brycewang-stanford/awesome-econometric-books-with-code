# %% [markdown]
# # Chapter 25. Synthetic Control
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Synthetic Control](https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/25-synthetic-control.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# prop = sp.load_dataset("california_prop99")              # state by year
# sc = sp.synth(prop, outcome="cigsale", unit="state", time="year",
#               treated_unit="California", treatment_time=1989)
#
# print(sc.model_info["weights"].head(4).round(2).to_string(index=False))
# print(f"typical miss before the law  {sc.model_info['pre_treatment_rmse']:.2f}")
# print(f"average gap after it         {sc.estimate:.1f}")
# print(f"placebo p-value              {sc.pvalue:.3f}")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import minimize, nnls
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

def rmspe(gap):
    """Root mean squared prediction error of a series of gaps."""
    return float(np.sqrt(np.mean(np.asarray(gap) ** 2)))


# %% [markdown]
# ## The question: what did Proposition 99 do to smoking?

# %%
prop = sp.load_dataset("california_prop99")
prop["year"] = prop["year"].astype(int)
print("simulated:", prop.attrs["simulated"], "|", prop.attrs["source_origin"])

Y = prop.pivot(index="year", columns="state", values="cigsale")
donors = Y.columns.drop("California")
years = Y.index.to_numpy()
pre, post = years < 1989, years >= 1989
print(f"{Y.shape[1]} states, {years.min()} to {years.max()}: "
      f"{pre.sum()} years before the law and {post.sum()} from 1989 on")
prop.groupby("year")[["cigsale", "retprice", "lnincome", "age15to24", "beer"]].count().T[
    [1970, 1972, 1984, 1990, 1997, 2000]]

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for name in ["basque_terrorism", "german_reunification"]:
        print(f"sp.load_dataset('{name}'): simulated = {sp.load_dataset(name).attrs['simulated']}")
    replica = sp.california_prop99()
print(f"sp.california_prop99(): simulated = {replica.attrs['simulated']}, columns {list(replica.columns)}")

# %%
# Figure: Cigarette sales per person in California and in the 38 donor states.
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.plot(years, Y[donors], color="#d6d8dc", lw=0.6)
ax.plot(years, Y[donors].mean(axis=1), color=ORANGE, lw=2.2)
ax.plot(years, Y["California"], color=BLUE, lw=2.2)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.text(1988.2, 172, "Proposition 99", ha="right", fontsize=8.5, color=INK)
ax.text(2000.3, Y[donors].mean(axis=1).iloc[-1], "average of\n38 states", color=ORANGE, fontsize=8.5, va="center")
ax.text(2000.3, Y["California"].iloc[-1], "California", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(1970, 2005.5)
ax.set_ylim(30, 180)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("packs per person")
fig.tight_layout()
plt.show()

# %%
means = pd.DataFrame({"California": Y["California"], "38 donors": Y[donors].mean(axis=1)})
table = pd.concat([means.loc[[1970, 1980, 1988, 2000]],
                   means[pre].mean().to_frame("1970-1988 average").T,
                   means[post].mean().to_frame("1989-2000 average").T])
table["difference"] = table["California"] - table["38 donors"]
did_hand = table.difference.iloc[-1] - table.difference.iloc[-2]
print(table.round(1).to_string())
print(f"\nchange in the difference between the two periods: {did_hand:.2f}")

# %% [markdown]
# ## The target trial: randomize which one state passes the law

# %% [markdown]
# ## What replaces randomization: a good pre-period fit stands in for the counterfactual

# %% [markdown]
# ### Four towns by hand

# %%
towns = pd.DataFrame({"A": [14, 10, 16], "B": [6, 10, 8], "C": [10, 18, 20]},
                     index=["year 1", "year 2", "year 3"], dtype=float)
treated_town = np.array([11.0, 12.0, 12.0])

def exact_weights(target):
    """Weights summing to one that reproduce the two pre-period values exactly."""
    return np.linalg.solve(np.vstack([towns.iloc[:2].to_numpy(), np.ones(3)]), np.r_[target, 1.0])

w_town = exact_weights(treated_town[:2])
print("weights:", w_town, "| synthetic year 3:", towns.iloc[2].to_numpy() @ w_town,
      "| gap:", treated_town[2] - towns.iloc[2].to_numpy() @ w_town)
print("weights for a town that sold 16 and 12:", exact_weights([16.0, 12.0]))


# %% [markdown]
# ### The general problem

# %%
# Figure: The three donor towns as points, with sales in year 1 across and year 2 up.
def simplex_ls(y1, Y0):
    """Weights w >= 0 that sum to one and minimize the sum of squares of y1 - Y0 @ w."""
    J = Y0.shape[1]
    scale = Y0.std()
    a, b = Y0 / scale, y1 / scale
    fit = minimize(lambda w: ((b - a @ w) ** 2).sum(), np.full(J, 1 / J),
                   jac=lambda w: -2 * a.T @ (b - a @ w), method="SLSQP",
                   bounds=[(0, 1)] * J,
                   constraints={"type": "eq", "fun": lambda w: w.sum() - 1},
                   options={"maxiter": 2000, "ftol": 1e-14})
    return fit.x

corners = towns.iloc[:2].to_numpy().T                       # one row per donor: (year 1, year 2)
outside = np.array([16.0, 12.0])
w_out = simplex_ls(outside, towns.iloc[:2].to_numpy())
nearest = w_out @ corners

fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.fill(corners[:, 0], corners[:, 1], color=ORANGE, alpha=0.12, zorder=1)
ax.plot(np.r_[corners[:, 0], corners[0, 0]], np.r_[corners[:, 1], corners[0, 1]], color=ORANGE, lw=1.4, zorder=2)
ax.scatter(corners[:, 0], corners[:, 1], color=ORANGE, s=55, zorder=3)
for name, (x, y), dx, dy in zip("ABC", corners, [0.25, -0.25, 0.25], [-0.75, -0.75, 0.2]):
    ax.text(x + dx, y + dy, f"donor {name}", color=ORANGE, fontsize=9, ha="left" if dx > 0 else "right")
ax.scatter(*treated_town[:2], color=BLUE, s=60, zorder=4)
ax.text(treated_town[0] - 0.25, treated_town[1] + 0.45, "treated town\nweights ½, ¼, ¼", color=BLUE,
        fontsize=8.5, ha="right")
ax.plot([outside[0], nearest[0]], [outside[1], nearest[1]], color=BLUE, lw=1.2, ls="--", zorder=3)
ax.scatter(*outside, facecolor="white", edgecolor=BLUE, s=60, lw=1.6, zorder=4)
ax.scatter(*nearest, color=BLUE, s=22, zorder=4)
ax.text(outside[0] + 0.3, outside[1] + 0.1, "a town outside the hull:\nnearest mixture is "
        f"{w_out[0]:.1f} A + {w_out[2]:.1f} C", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(4, 22)
ax.set_ylim(8, 19.5)
ax.set_xlabel("sales in year 1")
ax.set_ylabel("sales in year 2")
fig.tight_layout()
plt.show()
print("constrained weights for the outside town:", w_out.round(3), "| distance left:",
      round(float(np.linalg.norm(outside - nearest)), 2))

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    oecd = sp.load_dataset("german_reunification")          # simulated replica, not the real data
    fits = {u: sp.synth(oecd, outcome="gdppc", unit="country", time="year", treated_unit=u,
                        treatment_time=1990, placebo=False) for u in ["West Germany", "Luxembourg"]}
for u, f in fits.items():
    top = f.model_info["weights"].iloc[0]
    print(f"{u:13s} pre-period RMSPE {f.model_info['pre_treatment_rmse']:8.1f}   "
          f"largest weight: {top['unit']} {top['weight']:.2f}   "
          f"share of 1989 GDP per person: {f.model_info['pre_treatment_rmse'] / oecd.query('country == @u and year == 1989').gdppc.iloc[0]:.1%}")

# %% [markdown]
# ### Why a fit before should mean a fit after

# %% [markdown]
# ## Doing it by hand: donor weights by constrained least squares

# %% [markdown]
# ### California from 38 states

# %%
y1_pre = Y.loc[pre, "California"].to_numpy()
Y0_pre = Y.loc[pre, donors].to_numpy()

w_hand = pd.Series(simplex_ls(y1_pre, Y0_pre), index=donors)
synthetic = Y[donors] @ w_hand
gap = Y["California"] - synthetic

print(w_hand[w_hand > 0.001].sort_values(ascending=False).round(3).to_string())
print(f"\nstates with a weight above 0.001: {(w_hand > 0.001).sum()} of {len(donors)}")
print(f"pre-period RMSPE: {rmspe(gap[pre]):.3f} packs")
print(f"average gap, 1989 to 2000: {gap[post].mean():.2f} packs;  gap in 2000: {gap[2000]:.1f}")

# %%
# Figure: California and its synthetic control, a weighted average of six states with weights chosen on 1970 to 1988 only.
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.plot(years, Y[donors].mean(axis=1), color="#b9bcc2", lw=1.2)
ax.plot(years, synthetic, color=ORANGE, lw=2.2)
ax.plot(years, Y["California"], color=BLUE, lw=2.2)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.fill_between(years[post], Y.loc[post, "California"], synthetic[post], color=BLUE, alpha=0.08)
ax.text(2000.3, synthetic.iloc[-1], "synthetic\nCalifornia", color=ORANGE, fontsize=8.5, va="center")
ax.text(2000.3, Y["California"].iloc[-1], "California", color=BLUE, fontsize=8.5, va="center")
ax.text(2000.3, Y[donors].mean(axis=1).iloc[-1], "donor average", color=MUTED, fontsize=8.5, va="center")
ax.text(1996.6, 62, f"average gap\n{gap[post].mean():.1f} packs", color=BLUE, fontsize=8.5, ha="center", va="center")
ax.set_xlim(1970, 2005.5)
ax.set_ylim(30, 145)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("packs per person")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Why most weights are zero

# %%
trio = ["Utah", "Montana", "Nevada"]
w3 = np.round(simplex_ls(y1_pre, Y.loc[pre, trio].to_numpy()), 2)
gap3 = Y["California"] - Y[trio] @ w3
print("best mixture:", ", ".join(f"{s} {w:.2f}" for s, w in zip(trio, w3)))
print(f"pre-period RMSPE {rmspe(gap3[pre]):.2f}, average gap after 1989 {gap3[post].mean():.1f}")

# %% [markdown]
# ### What the constraints prevent

# %%
rng = np.random.default_rng(25)
free = []
for _ in range(200):
    pick = rng.choice(donors, size=19, replace=False)
    b = np.linalg.solve(Y.loc[pre, pick].to_numpy(), y1_pre)
    g = Y["California"] - Y[pick] @ b
    free.append({"largest pre-period miss": np.abs(g[pre]).max(), "average gap after 1989": g[post].mean(),
                 "smallest weight": b.min(), "largest weight": b.max(), "sum of weights": b.sum(), "path": g})
free = pd.DataFrame(free)
print(free.drop(columns="path").describe().loc[["min", "25%", "50%", "75%", "max"]].round(2).to_string())

# %%
# Figure: The gap between California and 200 unconstrained regressions on 19 randomly chosen donors each (grey), and the gap from the synthetic control (blue).
fig, ax = plt.subplots(figsize=(7.2, 3.4))
for g in free.path:
    ax.plot(years, g, color="#b9bcc2", lw=0.5, alpha=0.7)
ax.plot(years, gap, color=BLUE, lw=2.4)
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.text(1971, 60, "200 regressions, each with a perfect\nfit to the 19 pre-period years", color=MUTED, fontsize=8.5)
ax.text(2000.3, gap.iloc[-1], "synthetic\ncontrol", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(1970, 2004.5)
ax.set_ylim(-150, 150)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("California minus prediction, packs")
fig.tight_layout()
plt.show()


# %% [markdown]
# ### A world where the effect is known

# %%
def sc_weights(y1, Y0, big=1e4):
    """The simplex_ls problem by non-negative least squares; the last row forces the sum to one."""
    s = np.abs(Y0).max()
    w, _ = nnls(np.vstack([Y0 / s, np.full(Y0.shape[1], big)]), np.r_[y1 / s, big], maxiter=20000)
    return w / w.sum()

print("largest difference from the SLSQP weights:", f"{np.abs(sc_weights(y1_pre, Y0_pre) - w_hand).max():.1e}")

# %%
T0_MAX, T1, TAU, NOISE = 50, 12, -10.0, 3.0
s_axis = np.arange(-T0_MAX, T1)                    # year relative to the treatment
after = s_axis >= 0

def factor_panel(rng, J=38, treated=(110.0, 0.85)):
    """Untreated outcomes of J + 1 units. Row 0 is the unit that will be treated."""
    level, mu = rng.uniform(90, 130, J + 1), rng.uniform(0, 1, J + 1)
    if treated is not None:
        level[0], mu[0] = treated
    y0 = level[:, None] - 0.5 * s_axis - 1.5 * mu[:, None] * s_axis + rng.normal(0, NOISE, (J + 1, len(s_axis)))
    return y0, mu

def sc_gap(y, T0, unit=0):
    """Synthetic control for one unit, fitted on its last T0 pre-treatment years."""
    fit_years = (s_axis >= -T0) & ~after
    others = np.delete(np.arange(len(y)), unit)
    w = sc_weights(y[unit, fit_years], y[others][:, fit_years].T)
    return w, y[unit] - w @ y[others], fit_years

grid = [2, 3, 5, 8, 12, 19, 30, 50]
rng = np.random.default_rng(2025)
runs = []
for rep in range(500):
    y0, mu = factor_panel(rng)
    y = y0.copy()
    y[0, after] += TAU
    for T0 in grid:
        w, g, fit_years = sc_gap(y, T0)
        did = (y[0, after].mean() - y[0, fit_years].mean()) - (y[1:, after].mean() - y[1:, fit_years].mean())
        runs.append({"pre-period years": T0, "synthetic control": g[after].mean(), "diff-in-diff": did,
                     "pre-period RMSPE": rmspe(g[fit_years]), "loading of the mixture": w @ mu[1:]})
runs = pd.DataFrame(runs)
sim = runs.groupby("pre-period years").mean()
sim["SD of synthetic control"] = runs.groupby("pre-period years")["synthetic control"].std()
print(f"true effect {TAU}; treated unit's loading 0.85")
sim.loc[[30]].round(2)

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.synth and sp.sdid; synth and sdid; Synth and synthdid

# %% [markdown]
# ### The synthetic control

# %%
kw = dict(outcome="cigsale", unit="state", time="year", treated_unit="California", treatment_time=1989)
sc = sp.synth(prop, **kw)
w_sp = sc.model_info["weights"].set_index("unit").weight.reindex(donors).fillna(0)
print(f"outcomes only:   estimate {sc.estimate:.3f}, pre-period RMSPE {sc.model_info['pre_treatment_rmse']:.4f}, "
      f"largest difference from the hand weights {np.abs(w_sp - w_hand).max():.1e}")

adh = [("beer", slice(1984, 1988), "mean"), ("lnincome", slice(1980, 1988), "mean"),
       ("retprice", slice(1980, 1988), "mean"), ("age15to24", slice(1980, 1988), "mean"),
       ("cigsale", 1988, "mean"), ("cigsale", 1980, "mean"), ("cigsale", 1975, "mean")]
sc_x = sp.synth(prop, **kw, special_predictors=adh, v_method="regression")
print(f"seven predictors: estimate {sc_x.estimate:.3f}, pre-period RMSPE {sc_x.model_info['pre_treatment_rmse']:.5f}")
print(sc_x.model_info["weights"].round(3).to_string(index=False))

# %% [markdown]
# *Stata:*
#
# ```stata
# use prop99, clear
# encode state, generate(sid)
# tsset sid year
# quietly synth cigsale beer(1984(1)1988) lnincome retprice age15to24 ///
#     cigsale(1988) cigsale(1980) cigsale(1975), ///
#     trunit(3) trperiod(1989) xperiod(1980(1)1988) keep(synthout, replace)
# display "pre-period RMSPE " %7.5f el(e(RMSPE), 1, 1)
# use synthout, clear
# list _Co_Number _W_Weight if _W_Weight > 0 & !missing(_W_Weight), noobs
# generate gap = _Y_treated - _Y_synthetic
# summarize gap if _time >= 1989
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(Synth)
#
# prop <- as.data.frame(read_dta("prop99.dta"))
# prop <- prop[order(prop$state, prop$year), ]  # dataprep() needs the rows sorted by state
# prop$id <- as.integer(factor(prop$state))  # alphabetical: California is 3
# donors <- setdiff(unique(prop$id), 3)
#
# prep <- function(unit, pool) dataprep(
#   foo = prop, dependent = "cigsale", unit.variable = "id", unit.names.variable = "state",
#   time.variable = "year", treatment.identifier = unit, controls.identifier = pool,
#   predictors = c("lnincome", "retprice", "age15to24"), predictors.op = "mean",
#   time.predictors.prior = 1980:1988,
#   special.predictors = list(list("beer", 1984:1988, "mean"), list("cigsale", 1988, "mean"),
#                             list("cigsale", 1980, "mean"), list("cigsale", 1975, "mean")),
#   time.optimize.ssr = 1970:1988, time.plot = 1970:2000)
#
# dp <- prep(3, donors)
# invisible(capture.output(out <- synth(dp)))
# weights <- synth.tab(out, dp)$tab.w
# weights[weights$w.weights > 0.001, c("unit.names", "w.weights")]
# gap <- drop(dp$Y1plot - dp$Y0plot %*% out$solution.w)
# c(pre_rmspe = sqrt(mean(gap[1:19]^2)), average_gap = mean(gap[20:31]))
# ```

# %% [markdown]
# ### Leave one donor out, and move the date back

# %%
loo = sp.synth_loo(prop, **kw).set_index("dropped_unit")
moved = loo[np.abs(loo.att - sc.estimate) > 0.01].sort_values("att")
print(moved[["att", "pre_rmse"]].round(2).T.to_string())

backdated = sp.synth_time_placebo(prop, **kw).set_index("placebo_time")
print()
print(backdated[["att"]].T.round(1).rename(index={"att": "gap before 1989"}).to_string())

# %%
# Figure: A synthetic California fitted on 1970 to 1979 only.
early = years < 1980
w_80 = pd.Series(sc_weights(Y.loc[early, "California"].to_numpy(), Y.loc[early, donors].to_numpy()), index=donors)
gap_80 = Y["California"] - Y[donors] @ w_80
held = (years >= 1980) & pre

fig, ax = plt.subplots(figsize=(7.2, 3.4))
ax.axvspan(1979.5, 1988.5, color="#eef0f3", zorder=0)
ax.plot(years, Y[donors] @ w_80, color=ORANGE, lw=2.2)
ax.plot(years, Y["California"], color=BLUE, lw=2.2)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.text(1984, 137, "not used for fitting,\nno law yet", ha="center", fontsize=8.5, color=MUTED)
ax.text(2000.3, (Y[donors] @ w_80).iloc[-1], "synthetic, fitted\non 1970-1979", color=ORANGE, fontsize=8.5, va="center")
ax.text(2000.3, Y["California"].iloc[-1], "California", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(1970, 2006)
ax.set_ylim(30, 145)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("packs per person")
fig.tight_layout()
plt.show()
print("gaps 1980 to 1988:", gap_80[held].round(1).to_numpy())
print(f"average {gap_80[held].mean():.1f}; average gap 1989 to 2000 with these weights {gap_80[post].mean():.1f}")


# %% [markdown]
# ### Synthetic difference-in-differences

# %%
def double_difference(omega, lam):
    """The formula above for unit weights omega (donors) and time weights lam (pre-period years)."""
    change = Y[post].mean() - Y[pre].mul(lam, axis=0).sum()
    return change["California"] - change[donors] @ omega

sdid = sp.sdid(prop, **kw, method="sdid", seed=1)
omega = sdid.model_info["unit_weights"].set_index("unit").weight.reindex(donors).fillna(0)
lam = sdid.model_info["time_weights"]
uniform_units = pd.Series(1 / len(donors), index=donors)
uniform_years = pd.Series(1 / pre.sum(), index=years[pre])

print(f"time weights: {lam[lam > 0.001].round(3).to_dict()}")
print(f"donors with a unit weight above 0.001: {(omega > 0.001).sum()}; largest: "
      f"{omega.sort_values(ascending=False).head(4).round(3).to_dict()}")
pd.DataFrame({"uniform years": [double_difference(uniform_units, uniform_years), double_difference(omega, uniform_years)],
              "SDID time weights": [double_difference(uniform_units, lam), double_difference(omega, lam)]},
             index=["uniform units", "SDID unit weights"]).round(2)

# %%
# Figure: What the SDID unit weights do.
weighted = Y[donors] @ omega
shift = (weighted[pre] * lam).sum() - (Y.loc[pre, "California"] * lam).sum()

fig, ax = plt.subplots(figsize=(7.2, 3.4))
ax.axvspan(1985.5, 1988.5, color="#eef0f3", zorder=0)
ax.plot(years, weighted, color=ORANGE, lw=2.2)
ax.plot(years, weighted - shift, color=ORANGE, lw=1.6, ls="--")
ax.plot(years, Y["California"], color=BLUE, lw=2.2)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.text(2000.3, weighted.iloc[-1], "donors with\nSDID weights", color=ORANGE, fontsize=8.5, va="center")
ax.text(2000.3, (weighted - shift).iloc[-1], f"the same,\nminus {shift:.1f}", color=ORANGE, fontsize=8.5, va="center")
ax.text(2000.3, Y["California"].iloc[-1], "California", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(1970, 2006)
ax.set_ylim(30, 160)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("packs per person")
fig.tight_layout()
plt.show()
print(f"constant: {shift:.1f} packs; spread of the pre-period gap around it, 1971 to 1988: "
      f"{(weighted - Y['California'])[pre][1:].std():.1f}")

# %%
rows = {}
for method in ["did", "sc", "sdid"]:
    r = sp.sdid(prop, **kw, method=method, seed=1)
    rows[method] = {"estimate": r.estimate, "placebo se": r.se, "lower": r.ci[0], "upper": r.ci[1]}
print(pd.DataFrame(rows).T.round(3).to_string())

# %% [markdown]
# *Stata:*
#
# ```stata
# use prop99, clear
# egen id = group(state)
# foreach m in did sc sdid {
#     quietly sdid cigsale id year treated, vce(placebo) reps(200) seed(1) method(`m')
#     display "`m'" _col(8) %9.5f e(ATT) "   placebo se " %8.5f e(se)
# }
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(synthdid)
#
# prop$treated <- as.integer(prop$state == "California" & prop$year >= 1989)
# setup <- panel.matrices(prop[, c("state", "year", "cigsale", "treated")])
# set.seed(1)
# for (m in c("did", "sc", "synthdid")) {
#   fit <- get(paste0(m, "_estimate"))(setup$Y, setup$N0, setup$T0)
#   cat(sprintf("%-9s %9.5f   placebo se %8.5f\n", m, fit,
#               sqrt(vcov(fit, method = "placebo", replications = 200))))
# }
# ```

# %% [markdown]
# ### Augmented synthetic control

# %%
aug = sp.augsynth(prop, **kw)
w_aug = pd.Series(aug.model_info["weights_dict"])
print(f"estimate {aug.estimate:.2f}; pre-period RMSPE {aug.model_info['pre_treatment_rmse']:.2f} "
      f"(synthetic control: {aug.model_info['scm_pre_treatment_rmse']:.2f}); ridge penalty {aug.model_info['ridge_lambda']:.0f}")
print(f"weights: {(w_aug < -1e-6).sum()} negative, smallest {w_aug.min():.3f} ({w_aug.idxmin()}), "
      f"sum {w_aug.sum():.3f}, sum of the negative ones {w_aug[w_aug < 0].sum():.3f}")

# %% [markdown]
# ### Subtract the level first

# %%
demeaned = {"as it is": (sc.estimate, sc.model_info["pre_treatment_rmse"])}
for name, variant in (("own mean subtracted", "demeaned"), ("own mean and trend subtracted", "detrended")):
    fit = sp.demeaned_synth(prop, **kw, variant=variant, placebo=False)
    demeaned[name] = (fit.estimate, fit.model_info["pre_treatment_rmse"])
pd.DataFrame(demeaned, index=["estimate", "pre-period RMSPE"]).T.round(2)

# %% [markdown]
# ### Fill in the missing cells

# %%
mc = sp.mc_synth(prop, **kw, placebo=False, seed=0)
penalties = np.array([1000, 300, 200, 100, 50, 25, 12, 6, 3])
path = pd.DataFrame([{"penalty": p, "estimate": f.estimate, "patterns": f.model_info["rank"],
                      "RMSPE": f.model_info["pre_treatment_rmspe"]}
                     for p in penalties for f in [sp.mc_synth(prop, **kw, placebo=False, lambda_reg=float(p))]])
print(f"cross-validated penalty {mc.model_info['lambda_reg']:.0f}: estimate {mc.estimate:.2f}, "
      f"{mc.model_info['rank']} patterns, pre-period RMSPE {mc.model_info['pre_treatment_rmspe']:.2f}")
path.round(2).T

# %%
# Figure: Matrix completion on the cigarette panel as the penalty on patterns is relaxed, from left to right.
fig, ax = plt.subplots(figsize=(6.6, 2.9))
ax.plot(path.penalty, path.estimate, color=BLUE, lw=2.2, marker="o", ms=4)
ax.axhline(sc.estimate, color=INK, lw=0.9, ls=":")
ax.text(1000, sc.estimate + 0.35, "synthetic control", fontsize=8.5, color=INK)
ax.text(900, path.estimate[0] - 1.5, "no patterns: difference-in-differences", fontsize=8.5, color=BLUE)
ax.plot(mc.model_info["lambda_reg"], mc.estimate, "o", color=ORANGE, ms=8)
ax.annotate("chosen by cross-validation", (mc.model_info["lambda_reg"], mc.estimate), xytext=(0, -20),
            textcoords="offset points", ha="center", fontsize=8.5, color=ORANGE)
ax.set_xscale("log")
ax.set_xlim(1300, 2.5)
ax.set_xticks([1000, 300, 100, 30, 10, 3])
ax.set_xticklabels(["1000", "300", "100", "30", "10", "3"])
ax.minorticks_off()
ax.set_ylim(-30, -15)
ax.set_xlabel("penalty on patterns (weaker to the right)")
ax.set_ylabel("estimated effect, packs")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Seven answers

# %% [markdown]
# ## Asking the agent, and where agents go wrong: overfitting the pre-period and choosing donors after the fact

# %% [markdown]
# ### A perfect fit to a short pre-period

# %%
# Figure: Five hundred simulated panels with a true effect of −10, fitted with the last 2 to 50 pre-treatment years.
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.2), sharex=True)
axes[0].plot(sim.index, sim["synthetic control"], color=BLUE, lw=2.2, marker="o", ms=4)
axes[0].axhline(TAU, color=INK, lw=0.9, ls=":")
axes[0].text(2, TAU + 0.15, "truth", fontsize=8.5, color=INK)
axes[0].set_ylabel("average estimate")
axes[0].set_ylim(-14.5, -9.3)
axes[1].plot(sim.index, sim["pre-period RMSPE"], color=ORANGE, lw=2.2, marker="o", ms=4)
axes[1].axhline(NOISE, color=INK, lw=0.9, ls=":")
axes[1].text(2, NOISE + 0.08, "noise in the data", fontsize=8.5, color=INK)
axes[1].set_ylabel("average pre-period RMSPE")
axes[1].set_ylim(0, 3.4)
for ax in axes:
    ax.set_xscale("log")
    ax.set_xticks(grid)
    ax.set_xticklabels(grid)
    ax.minorticks_off()
    ax.set_xlabel("pre-period years used")
fig.tight_layout()
plt.show()

# %%
sim[["synthetic control", "pre-period RMSPE", "loading of the mixture"]].round(2).T

# %%
y0_demo, _ = factor_panel(np.random.default_rng(11))
y_demo = y0_demo.copy()
y_demo[0, after] += TAU
of_cases = {}
for T0 in grid:
    w, g, fit_years = sc_gap(y_demo, T0)
    of_cases[str(T0)] = {"synth": np.round(y_demo[0] - g, 2).tolist(), "rmspe": round(rmspe(g[fit_years]), 2),
                         "est": round(float(g[after].mean()), 1),
                         "avg": round(float(sim.loc[T0, "synthetic control"]), 1),
                         "mu": round(float(sim.loc[T0, "loading of the mixture"]), 2)}

# %%
rows = {}
for k in [3, 5, 10, 15]:
    window = years < 1970 + k
    w = pd.Series(sc_weights(Y.loc[window, "California"].to_numpy(), Y.loc[window, donors].to_numpy()), index=donors)
    g = Y["California"] - Y[donors] @ w
    rows[f"1970 to {1969 + k}"] = {"RMSPE in the fitted years": rmspe(g[window]),
                                   "RMSPE in the rest of 1970-1988": rmspe(g[pre & ~window]),
                                   "average gap, 1989 to 2000": g[post].mean()}
pd.DataFrame(rows).T.round(2)


# %% [markdown]
# ### Donors chosen after seeing the answer

# %%
def synth_fit(pool):
    w = pd.Series(sc_weights(y1_pre, Y.loc[pre, pool].to_numpy()), index=pool)
    g = Y["California"] - Y[pool] @ w
    return w, g[post].mean(), rmspe(g[pre])

def search(direction, steps=10):
    """Drop, one at a time, the donor whose removal moves the estimate furthest in one direction."""
    pool, path = list(donors), []
    for _ in range(steps):
        w, _, _ = synth_fit(pool)
        trials = {d: synth_fit([p for p in pool if p != d]) for d in w[w > 1e-6].index}
        drop = max(trials, key=lambda d: direction * trials[d][1])
        pool.remove(drop)
        path.append({"dropped": drop, "estimate": trials[drop][1], "pre-period RMSPE": trials[drop][2]})
    return pd.DataFrame(path, index=range(1, steps + 1))

smaller, larger = search(+1), search(-1)
rng = np.random.default_rng(6)
at_random = np.array([synth_fit(list(rng.choice(donors, size=len(donors) - 6, replace=False)))[1]
                      for _ in range(500)])
print(pd.concat({"towards zero": smaller, "away from zero": larger}, axis=1).round(2).to_string())
print(f"\nsix donors dropped at random, 500 times: 5th to 95th percentile of the estimate "
      f"{np.percentile(at_random, 5):.1f} to {np.percentile(at_random, 95):.1f}")

# %%
# Figure: The estimate as donors are removed one at a time, each chosen to push it towards zero (orange) or away from zero (blue).
fig, ax = plt.subplots(figsize=(7.2, 3.4))
ax.axhspan(np.percentile(at_random, 5), np.percentile(at_random, 95), color="#e3e5e9", zorder=0)
for path, colour, va, dy in [(smaller, ORANGE, "bottom", 0.5), (larger, BLUE, "top", -0.6)]:
    steps = np.r_[0, path.index]
    ax.plot(steps, np.r_[gap[post].mean(), path.estimate], color=colour, lw=2.2, marker="o", ms=4)
    for k in [2, 4, 6, 8]:
        ax.text(k, path.estimate[k] + dy, f"{path['pre-period RMSPE'][k]:.1f}", color=colour, fontsize=8,
                ha="center", va=va)
ax.text(10.25, smaller.estimate[10], "chosen to shrink\nthe effect", color=ORANGE, fontsize=8.5, va="center")
ax.text(10.25, larger.estimate[10], "chosen to\nenlarge it", color=BLUE, fontsize=8.5, va="center")
ax.text(5, np.percentile(at_random, 5) + 0.35, "six dropped at random", color=MUTED, fontsize=8.5, ha="center")
ax.set_xlim(-0.3, 12.6)
ax.set_ylim(-35, -13.5)
ax.set_xticks(range(0, 11))
ax.set_xlabel("donors dropped")
ax.set_ylabel("average gap, 1989 to 2000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What to ask for

# %% [markdown]
# ## Against the experimental benchmark: placebo-in-space as a randomization test

# %% [markdown]
# ### Thirty-nine possible experiments

# %%
placebo = {}
for s in Y.columns:
    pool = Y.columns.drop(s)                               # every other state, California included
    w = sc_weights(Y.loc[pre, s].to_numpy(), Y.loc[pre, pool].to_numpy())
    placebo[s] = Y[s] - Y[pool].to_numpy() @ w
placebo = pd.DataFrame(placebo)

ranks = pd.DataFrame({"pre RMSPE": placebo[pre].apply(rmspe), "post RMSPE": placebo[post].apply(rmspe),
                      "average gap": placebo[post].mean()})
ranks["ratio"] = ranks["post RMSPE"] / ranks["pre RMSPE"]
ranks = ranks.sort_values("ratio", ascending=False)
print(ranks.head(5).round(2).to_string())
print("...")
print(ranks.tail(3).round(2).to_string())

# %%
# Figure: The gap between each state and its own synthetic control, for all 39 states.
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.plot(years, placebo.drop(columns="California"), color="#b9bcc2", lw=0.7)
ax.plot(years, placebo["California"], color=BLUE, lw=2.4)
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(1988.5, color=INK, lw=0.9, ls=":")
ax.text(2000.3, placebo["California"].iloc[-1], "California", color=BLUE, fontsize=8.5, va="center")
ax.text(1971, 47, "38 states that passed no such law", color=MUTED, fontsize=8.5)
ax.set_xlim(1970, 2004.5)
ax.set_ylim(-60, 60)
ax.set_xticks(range(1970, 2001, 5))
ax.set_ylabel("state minus its synthetic control, packs")
fig.tight_layout()
plt.show()

# %%
# Figure: The ratio of post-period to pre-period RMSPE for each of the 39 states, when each is treated in turn as if it had passed the law.
p_hand = (ranks.ratio >= ranks.ratio["California"]).mean()
fig, ax = plt.subplots(figsize=(7.2, 2.2))
others = ranks.drop(index="California")
ax.scatter(others.ratio, np.zeros(len(others)), color="#9a9ea6", s=36, alpha=0.75, zorder=2)
ax.scatter(ranks.ratio["California"], 0, color=BLUE, s=70, zorder=3)
for name in ranks.index[:4]:
    ax.text(ranks.ratio[name], 0.28, name, ha="center", fontsize=8.5, color=BLUE if name == "California" else MUTED)
ax.set_ylim(-0.5, 0.7)
ax.set_xlim(0, 26)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xlabel("post-period RMSPE divided by pre-period RMSPE")
fig.tight_layout()
plt.show()
print(f"California: ratio {ranks.ratio['California']:.2f}, rank {int((ranks.ratio >= ranks.ratio['California']).sum())} "
      f"of {len(ranks)}, p = {p_hand:.4f}; smallest possible p = 1/{len(ranks)} = {1 / len(ranks):.4f}")

# %% [markdown]
# ### In StatsPAI, Stata and R

# %%
table = sc.model_info["placebo_table"]
print(f"outcomes only:    p = {sc.pvalue:.4f}; largest difference from the hand ratios "
      f"{np.abs(np.sqrt(table.ratio) - ranks.ratio.reindex(table.index)).max():.1e}")

table_x = sc_x.model_info["placebo_table"].assign(ratio=lambda d: np.sqrt(d.ratio),
                                                  pre_rmspe=lambda d: np.sqrt(d.pre_mspe),
                                                  post_rmspe=lambda d: np.sqrt(d.post_mspe))
print(f"seven predictors: p = {sc_x.pvalue:.4f}")
print(table_x.sort_values("ratio", ascending=False)[["pre_rmspe", "post_rmspe", "ratio"]].head(5).round(3).to_string())
print(f"\nprinted by summary(): se {sc.se:.2f}, interval {sc.ci[0]:.1f} to {sc.ci[1]:.1f} ({sc.model_info['ci_method']})")

# %% [markdown]
# *Stata:*
#
# ```stata
# use prop99, clear
# encode state, generate(sid)
# tsset sid year
# quietly synth_runner cigsale beer(1984(1)1988) lnincome retprice age15to24 ///
#     cigsale(1988) cigsale(1980) cigsale(1975), ///
#     trunit(3) trperiod(1989) xperiod(1980(1)1988) gen_vars
# display "placebos: " e(n_pl)
# display "share with a post/pre RMSPE ratio at least California's: " %6.4f e(pval_joint_post_std)
# display "share with a post-period RMSPE at least California's:    " %6.4f e(pval_joint_post)
# keep if year == 1989
# generate ratio = post_rmspe / pre_rmspe
# gsort -ratio
# list state pre_rmspe post_rmspe ratio in 1/5, noobs
# ```

# %% [markdown]
# *R:*
#
# ```r
# # the placebo loop: each state in turn plays the treated one
# rmspe <- function(unit) {
#   dp <- prep(unit, setdiff(donors, unit))
#   invisible(capture.output(out <- synth(dp)))
#   gap <- drop(dp$Y1plot - dp$Y0plot %*% out$solution.w)
#   c(pre = sqrt(mean(gap[1:19]^2)), post = sqrt(mean(gap[20:31]^2)))
# }
# placebo <- as.data.frame(t(sapply(sort(unique(prop$id)), rmspe)))
# placebo$state <- levels(factor(prop$state))
# placebo$ratio <- placebo$post / placebo$pre
# placebo <- placebo[order(-placebo$ratio), ]
# head(placebo[, c("state", "pre", "post", "ratio")], 5)
# which(placebo$state == "California") / nrow(placebo)
# ```

# %%
order = ["California"] + sorted(donors)


# %% [markdown]
# ### An interval for the average effect

# %%
def average_effect(frame, state):
    return sp.synth_ttest(frame, outcome="cigsale", unit="state", time="year",
                          treated_unit=state, treatment_time=1989, n_folds=3)

tt = average_effect(prop, "California")
print(tt.detail[["holdout_start", "holdout_end", "post_gap", "bias", "tau"]].round(1).to_string(index=False))
print(f"\nestimate {tt.estimate:.1f}, interval {tt.ci[0]:.1f} to {tt.ci[1]:.1f}, p = {tt.pvalue:.3f}")

no_law = prop[prop.state != "California"]
placebo_p_values = np.array([average_effect(no_law, s).pvalue for s in no_law.state.unique()])
print(f"states without the law with p < 0.05: {(placebo_p_values < 0.05).sum()} of {len(placebo_p_values)}")


# %% [markdown]
# ### What the benchmark does not license

# %%
def placebo_p(y, T0=19):
    """Rank-based p-value of unit 0 among all units, each fitted on the last T0 pre-treatment years."""
    ratio = []
    for u in range(len(y)):
        _, g, fit_years = sc_gap(y, T0, unit=u)
        ratio.append(rmspe(g[after]) / rmspe(g[fit_years]))
    return np.mean(np.array(ratio) >= ratio[0])

situations = {"treated unit drawn at random": None,
              "loading 0.85, inside the donors' range": (110.0, 0.85),
              "loading 1.1, outside the donors' range": (110.0, 1.1)}
size = {}
for name, treated in situations.items():
    rng = np.random.default_rng(39)
    p = np.array([placebo_p(factor_panel(rng, treated=treated)[0]) for _ in range(1000)])
    size[name] = {"share with p <= 2/39": np.mean(p <= 2 / 39 + 1e-9), "share with p <= 4/39": np.mean(p <= 4 / 39 + 1e-9)}
print(f"no effect in any panel; nominal rates {2 / 39:.3f} and {4 / 39:.3f}")
pd.DataFrame(size).T.round(3)

# %% [markdown]
# ### If the state could be chosen

# %%
design = sp.synth_experimental_design(prop[prop.year < 1989], unit="state", time="year",
                                      outcome="cigsale", k=1, random_state=0)
ranking = design.ranking.reset_index(drop=True)
print(design.summary().splitlines()[0])
print(ranking[["unit", "pre_rmse", "effective_donors"]].head(4).round(2).to_string())
where = ranking.index[ranking.unit == "California"][0]
print(f"...\nCalifornia is number {where + 1} of {len(ranking)}, with pre_rmse {ranking.pre_rmse[where]:.2f}")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: one year is not enough
#
# Keep the three donor towns of this chapter and take a new treated town.
#
# |         | Year 1 | Year 2 | Year 3, after the law |
# |---------|-------:|-------:|----------------------:|
# | Donor A |     14 |     10 |                    16 |
# | Donor B |      6 |     10 |                     8 |
# | Donor C |     10 |     18 |                    20 |
# | Treated |     10 |     12 |                    12 |
#
# \(a\) Suppose only year 1 had been recorded before the law. Find every set
# of non-negative weights summing to one that reproduces the treated town's
# 10 exactly. (b) What does each imply for the effect of the law in year 3?
# (c) Now use year 2 as well. Find the weights and the estimate. (d) What
# did the pre-period fit tell you in (a), and what does this say about a
# synthetic control fitted on three years with 38 donors?

# %%
w_new = exact_weights([10.0, 12.0])
print("weights:", w_new, "| synthetic year 3:", towns.iloc[2].to_numpy() @ w_new,
      "| gap:", 12.0 - towns.iloc[2].to_numpy() @ w_new)

# %% [markdown]
# ### By hand: five ratios
#
# A synthetic control study has one treated unit and four donors. The
# placebo-in-space loop gives these root mean squared prediction errors.
#
# | unit    | pre-period RMSPE | post-period RMSPE |
# |---------|-----------------:|------------------:|
# | Treated |              2.0 |              12.0 |
# | Donor 1 |              0.5 |               4.0 |
# | Donor 2 |              4.0 |               8.0 |
# | Donor 3 |              3.0 |               3.0 |
# | Donor 4 |             10.0 |              15.0 |
#
# \(a\) Compute the five ratios and the placebo p-value. (b) What is the
# smallest p-value this study could have produced, and how many donors
# would a study need before a p-value of 0.05 or less is possible? (c) After
# seeing the table, the analyst removes Donor 1 because "a fit of 0.5 is
# suspiciously tight" and Donor 4 because "it was never fitted well". What
# is the p-value now, and what is wrong with the procedure?

# %% [markdown]
# ### Which condition fails?
#
# For each story, say which of the conditions listed in this chapter fails
# (enough pre-period years, the treated unit inside the hull, untouched
# donors, no anticipation), or that none does, and what happens to the
# estimated effect of Proposition 99. Each story is a supposition, not a
# fact about these states.
#
# (a) After the tax, Californians living near the border buy their
# cigarettes in Nevada, which has a fifth of the weight.
#
# (b) In December 1988, with the tax a month away, Californian smokers stock
# up.
#
# (c) Montana, with nearly a quarter of the weight, raises its own cigarette
# tax by 40 cents in 1994.
#
# (d) A recession in 1991 lowers cigarette sales by three packs per person
# in every state.
#
# (e) The same law is passed in the state that sells more cigarettes per
# person than any other in every year, and we want its effect there.
#
# (f) An analyst has sales from 1985 to 1988 only, and reports that
# synthetic California misses the real one by 0.01 packs in those years.

# %% [markdown]
# ### Compute: which statistic, and which states
#
# The table `ranks` holds, for each of the 39 states, the pre-period RMSPE,
# the post-period RMSPE and the average gap after 1989 from the placebo
# loop. (a) Rank California among the 39 on three statistics: the RMSPE
# ratio, the post-period RMSPE alone, and the average gap with its sign
# reversed, so that a large fall ranks high. (b) A common refinement keeps
# only the states that were fitted about as well as the treated unit. Keep
# the states whose pre-period RMSPE is at most twice California's and rank
# again. (c) How many different p-values are available, and which would you
# report?

# %%
stat = pd.DataFrame({"RMSPE ratio": ranks.ratio, "post-period RMSPE": ranks["post RMSPE"],
                     "average gap, sign reversed": -ranks["average gap"]})
well_fitted = ranks["pre RMSPE"] <= 2 * ranks.loc["California", "pre RMSPE"]

def rank_of_california(s):
    r, n = int((s >= s["California"]).sum()), len(s)
    return f"{r} of {n}, p = {r / n:.3f}"

print(pd.DataFrame({"all 39 states": stat.apply(rank_of_california),
                    "fitted within twice California's RMSPE": stat[well_fitted].apply(rank_of_california)}
                   ).to_string())
dropped = ranks[~well_fitted]
print(f"\nstates dropped: {len(dropped)}; their largest ratio: {dropped.ratio.max():.2f} "
      f"(California: {ranks.ratio['California']:.2f})")

# %% [markdown]
# ### Compute: backdate every state
#
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html#fig-sc-backdate) fitted synthetic California on 1970 to 1979 and found a
# gap of 9 packs by 1988, before any law. Is that unusual? Do the same for
# every state: fit its synthetic control on 1970 to 1979 from the other 38
# and record the RMSPE in the fitted years, the RMSPE over 1980 to 1988 and
# the gap in 1988. (a) Where does California stand among the 39? (b) For
# some states the ratio of the second RMSPE to the first is in the
# billions. Why? (c) What does the result say about the warning this
# chapter attached to [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/25-synthetic-control.html#fig-sc-backdate), and about how far ahead a synthetic
# control can be trusted?

# %%
# Figure: The gap between each state and a synthetic control fitted on 1970 to 1979 only, for all 39 states.
back, back_gap = {}, {}
for s in Y.columns:
    pool = Y.columns.drop(s)
    w = sc_weights(Y.loc[early, s].to_numpy(), Y.loc[early, pool].to_numpy())
    back_gap[s] = Y[s] - Y[pool].to_numpy() @ w
    back[s] = {"RMSPE 1970-79, fitted": rmspe(back_gap[s][early]),
               "RMSPE 1980-88, held out": rmspe(back_gap[s][held]), "gap in 1988": back_gap[s][1988]}
back, back_gap = pd.DataFrame(back).T, pd.DataFrame(back_gap)

fig, ax = plt.subplots(figsize=(7.2, 3.2))
ax.axvspan(1979.5, 1988.5, color="#eef0f3", zorder=0)
ax.plot(years[pre], back_gap.loc[pre].drop(columns="California"), color="#b9bcc2", lw=0.7)
ax.plot(years[pre], back_gap.loc[pre, "California"], color=BLUE, lw=2.4)
ax.axhline(0, color=INK, lw=0.8)
ax.text(1984, 33, "not used for fitting, no law yet", ha="center", fontsize=8.5, color=MUTED)
ax.text(1988.2, back_gap.loc[1988, "California"], "California", color=BLUE, fontsize=8.5, va="center")
ax.set_xlim(1970, 1990.6)
ax.set_xticks(range(1970, 1989, 3))
ax.set_ylim(-40, 40)
ax.set_ylabel("state minus its synthetic control, packs")
fig.tight_layout()
plt.show()

held_out, gap_88 = back["RMSPE 1980-88, held out"], back["gap in 1988"].abs()
print(back.loc[["California"]].round(2).to_string())
print(f"\nheld-out RMSPE: California is number {int((held_out >= held_out['California']).sum())} of 39 "
      f"from the largest; median over states {held_out.median():.2f}")
print(f"size of the 1988 gap: California is number {int((gap_88 >= gap_88['California']).sum())} of 39; "
      f"median {gap_88.median():.2f}")
print("smallest fitted RMSPEs:", back["RMSPE 1970-79, fitted"].nsmallest(3).round(3).to_dict())

# %% [markdown]
# ### Simulation: a level no donor has
#
# In the simulated world of this chapter, donors' levels run from 90 to 130
# and the treated unit's level is 110. Keep its loading at 0.85 and the
# true effect at $-10$, and raise its level to 135 and then to 150, above
# every donor. Use `factor_panel` and `sc_gap` with 19 pre-period years,
# 300 panels at each level and `np.random.default_rng(2506)`. For each
# panel compute three estimates: the synthetic control, the
# difference-in-differences against the average donor, and a synthetic
# control fitted after subtracting from every unit its own pre-period mean, the
# demeaned synthetic control of this chapter.
# (a) Before running: which of the three will be affected by the level?
# (b) What does the pre-period RMSPE of the ordinary synthetic control tell
# the analyst, and what does it not tell them? (c) Which row of the table
# of weights in the section on synthetic difference-in-differences does the
# third estimator belong to?

# %%
rng_lv = np.random.default_rng(2506)
draws = []
for rep in range(300):
    for level_1 in (110.0, 135.0, 150.0):
        y0_lv, mu_lv = factor_panel(rng_lv, treated=(level_1, 0.85))
        y_lv = y0_lv.copy()
        y_lv[0, after] += TAU
        w_lv, g_lv, fit_lv = sc_gap(y_lv, 19)
        centred = y_lv - y_lv[:, fit_lv].mean(axis=1, keepdims=True)    # each unit minus its pre-period mean
        w_c, g_c, _ = sc_gap(centred, 19)
        draws.append({"treated unit's level": level_1,
                      "synthetic control": g_lv[after].mean(), "its pre-period RMSPE": rmspe(g_lv[fit_lv]),
                      "diff-in-diff": centred[0, after].mean() - centred[1:, after].mean(),
                      "centred synthetic control": g_c[after].mean(),
                      "its pre-period RMSPE ": rmspe(g_c[fit_lv]), "its loading": w_c @ mu_lv[1:]})
pd.DataFrame(draws).groupby("treated unit's level").mean().round(2).T

# %% [markdown]
# ### By hand: Miami and its four cities
#
# The table of card1990impact shown in this chapter gives the unemployment
# rate of black workers, in per cent, with standard errors.
#
# | | 1979 | 1980 | 1981 | 1982 | 1983 | 1984 | 1985 |
# |---|---:|---:|---:|---:|---:|---:|---:|
# | Miami | 8.3 (1.7) | 5.6 (1.3) | 9.6 (1.8) | 16.0 (2.3) | 18.4 (2.5) | 14.2 (2.3) | 7.8 (2.3) |
# | four cities | 10.3 (0.8) | 12.6 (0.9) | 12.6 (0.9) | 12.7 (0.9) | 18.4 (1.1) | 12.1 (0.9) | 13.3 (1.3) |
#
# The boats arrived between April and October 1980. (a) Compute the
# difference in differences from 1979 to 1983, and its standard error, taking
# the four entries as independent. (b) Compute it again with 1980 as the year
# before. Which base year is right? (c) Average the five years from 1981 to
# 1985 and compare with 1979. (d) Would a synthetic Miami settle the matter?

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "the effect of Proposition 99 on smoking, by
# synthetic control". It returns this.
#
# > I matched California's cigarette sales in all 19 pre-period years
# > against the 38 donor states. The first fit gave an average gap of −19.5
# > packs. Connecticut, Colorado, New Hampshire and Nevada looked like
# > outliers (cross-border sales and tourism), so I removed them. The
# > estimate strengthened to −26.1 packs, with a pre-period RMSPE of 3.2,
# > which confirms that the synthetic control reproduces California. With
# > the placebo standard error of 10.8, z = −2.4 and p = 0.015: the effect
# > is significant at the 5 per cent level. A tax of this kind would cut
# > smoking by about 26 packs per person in a state that adopts it.
#
# Find five problems. For the inference, compute what the placebo test
# gives on the agent's own donor pool. Then write the instruction you would
# have given at the start.

# %%
from scipy.stats import norm

kept = [d for d in donors if d not in ["Connecticut", "Colorado", "New Hampshire", "Nevada"]]
_, est_kept, fit_kept = synth_fit(kept)
ratio_kept = {}
for s in ["California"] + kept:
    pool = [u for u in ["California"] + kept if u != s]
    g = Y[s] - Y[pool].to_numpy() @ sc_weights(Y.loc[pre, s].to_numpy(), Y.loc[pre, pool].to_numpy())
    ratio_kept[s] = rmspe(g[post]) / rmspe(g[pre])
ratio_kept = pd.Series(ratio_kept)
rank_kept = int((ratio_kept >= ratio_kept["California"]).sum())
print(f"the agent's pool: estimate {est_kept:.1f}, pre-period RMSPE {fit_kept:.2f}")
print(f"the agent's p-value: {2 * norm.cdf(est_kept / sc.se):.3f}")
print(f"placebo test: California is number {rank_kept} of {len(ratio_kept)}, p = {rank_kept / len(ratio_kept):.3f}; "
      f"smallest possible p = {1 / len(ratio_kept):.3f}")
