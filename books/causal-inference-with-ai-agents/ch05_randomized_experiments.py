# %% [markdown]
# # Chapter 5. The Completely Randomized Experiment
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [The Completely Randomized Experiment](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/05-randomized-experiments.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# df = sp.datasets.thornton_hiv(complete_case=True)
# ru = df[df["rumphi"] == 1]       # one district
# fit = sp.difference_in_means(ru, "got", "any")
# test = sp.ri_test(ru, y="got", treat="any", n_perms=10_000, seed=2026)
# hits = round(test["p_value"] * test["n_perms"])
# print(f"difference {fit.estimate:.3f}  ({fit.ci[0]:.3f} to {fit.ci[1]:.3f})")
# print(f"as large by chance: {hits} of {test['n_perms']:,} re-draws")
# ```

# %%
from itertools import combinations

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
# ## The question: do cash incentives make people collect their HIV test results?

# %%
df = sp.datasets.thornton_hiv(complete_case=True)
df["any"] = df["any"].astype(int)
df["got"] = df["got"].astype(int)
df["district"] = np.where(df["rumphi"] == 1, "Rumphi",
                          np.where(df["balaka"] == 1, "Balaka", "Mchinji"))

by_district = df.groupby("district").agg(
    people=("any", "size"),
    share_offered=("any", "mean"),
    collected=("got", "mean"),
    schooling=("educ2004", "mean"),
).round(3)
by_district

# %%
ru = df[df["district"] == "Rumphi"].reset_index(drop=True)
y, d = ru["got"].to_numpy(), ru["any"].to_numpy()
n1, n0 = d.sum(), (1 - d).sum()
print(f"Rumphi: {len(ru)} people, {n1} offered an incentive, {n0} not")

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# df.to_stata("thornton.dta", write_index=False)
# ```

# %% [markdown]
# ## The design: complete randomization and exchangeability

# %%
from math import comb

n_assignments = comb(986, 628)
print(f"ways to choose 628 people from 986: a number with "
      f"{len(str(n_assignments))} digits")

# %%
plan = sp.randomize(ru[["age", "male"]], method="complete",
                    prob=[358 / 986, 628 / 986], seed=2026)
print(plan.summary())

# %%
rng_ex = np.random.default_rng(501)
ex_y0 = rng_ex.binomial(1, 0.30, len(ru))
ex_y1 = np.maximum(ex_y0, rng_ex.binomial(1, 0.64, len(ru)))
ex_a = np.zeros(len(ru), bool)
ex_a[rng_ex.choice(len(ru), 628, replace=False)] = True

ex_table = pd.DataFrame(
    {"mean of Y(0)": [ex_y0[ex_a].mean(), ex_y0[~ex_a].mean(), ex_y0.mean()],
     "mean of Y(1)": [ex_y1[ex_a].mean(), ex_y1[~ex_a].mean(), ex_y1.mean()]},
    index=["drew money", "drew nothing", "all 986"]).round(3)
ex_table

# %%
# Figure: Exchangeability.
fig_ex, axes_ex = plt.subplots(1, 2, figsize=(9, 3.3))

ax_ex = axes_ex[0]
age_bins = np.arange(10, 85, 5)
for arm, colour, name in [(1, BLUE, "drew money"), (0, ORANGE, "drew nothing")]:
    ax_ex.hist(ru.loc[ru["any"] == arm, "age"], bins=age_bins, density=True,
               histtype="step", color=colour, lw=1.8)
ax_ex.text(48, 0.030, "drew money", color=BLUE, fontsize=9)
ax_ex.text(48, 0.027, "drew nothing", color=ORANGE, fontsize=9)
ax_ex.set_xlabel("age")
ax_ex.set_ylabel("density")
ax_ex.set_title("A covariate: observed in both arms", loc="left",
                color=INK, fontsize=10)

ax_ex = axes_ex[1]
bar_x = [0, 1, 2.5, 3.5]
bar_h = [ex_y0[ex_a].mean(), ex_y0[~ex_a].mean(),
         ex_y1[ex_a].mean(), ex_y1[~ex_a].mean()]
bar_c = [BLUE, ORANGE, BLUE, ORANGE]
seen = [False, True, True, False]
for bx, bh, bc, shown in zip(bar_x, bar_h, bar_c, seen):
    ax_ex.bar(bx, bh, width=0.8, color=bc if shown else "none",
              edgecolor=bc, lw=1.8)
    ax_ex.text(bx, bh + 0.02, f"{bh:.3f}", ha="center", color=INK, fontsize=9)
ax_ex.set_xticks([0.5, 3.0], ["Y(0): would collect unpaid",
                              "Y(1): would collect if paid"])
ax_ex.set_ylim(0, 1)
ax_ex.set_ylabel("share")
ax_ex.text(-0.4, 0.92, "blue: drew money   orange: drew nothing",
           color=MUTED, fontsize=9)
ax_ex.set_title("Potential outcomes: one of each pair observed", loc="left",
                color=INK, fontsize=10)
fig_ex.tight_layout()
plt.show()

# %%
# Table: Covariates by arm, Rumphi.
covs = ["age", "male", "mar", "educ2004", "hiv2004", "distvct"]
labels = {"age": "Age", "male": "Male", "mar": "Married",
          "educ2004": "Years of schooling", "hiv2004": "HIV positive",
          "distvct": "Distance to centre, km"}
sp.balance_table(ru, treat="any", covariates=covs, labels=labels,
                 output="dataframe")

# %% [markdown]
# ### How alike should two arms be?

# %%
smd_se = np.sqrt(1 / 628 + 1 / 358)
print(f"standard error of a standardized difference in Rumphi: {smd_se:.3f}")

# %%
# Figure: Chance imbalance in age under randomization, by sample size.
rng_imb = np.random.default_rng(502)
age_all = ru["age"].to_numpy()
sizes = [20, 50, 100, 200, 500, 986]

fig_imb, ax_imb = plt.subplots(figsize=(7, 3.4))
spread = {}
for size in sizes:
    m1 = round(size * 628 / 986)
    smd = np.empty(400)
    for rep in range(400):
        group = rng_imb.choice(age_all, size, replace=False)
        arm = np.zeros(size, bool)
        arm[rng_imb.choice(size, m1, replace=False)] = True
        smd[rep] = (group[arm].mean() - group[~arm].mean()) / group.std(ddof=1)
    spread[size] = smd.std()
    ax_imb.scatter(size * np.exp(rng_imb.uniform(-0.08, 0.08, 400)), smd,
                   s=5, color=BLUE, alpha=0.35, linewidths=0)

grid = np.geomspace(17, 1150, 200)
band = 2 * np.sqrt(1 / (grid * 628 / 986) + 1 / (grid * 358 / 986))
ax_imb.plot(grid, band, color=INK, lw=1)
ax_imb.plot(grid, -band, color=INK, lw=1)
ax_imb.axhline(0, color=MUTED, lw=0.8)
ax_imb.text(60, 0.66, "two standard errors", color=INK, fontsize=9)
ax_imb.set_xscale("log")
ax_imb.set_xticks(sizes, [str(s) for s in sizes])
ax_imb.minorticks_off()
ax_imb.set_xlabel("people in the experiment")
ax_imb.set_ylabel("standardized difference in mean age")
fig_imb.tight_layout()
plt.show()

print("SD of the standardized difference:",
      "  ".join(f"n={k}: {v:.3f}" for k, v in spread.items()))

# %% [markdown]
# ## Doing it by hand: the difference in means, Neyman's variance and Fisher's randomization test

# %% [markdown]
# ### The estimate

# %%
ybar1, ybar0 = y[d == 1].mean(), y[d == 0].mean()
tau_hat = ybar1 - ybar0
print(f"offered: {ybar1:.3f}   not offered: {ybar0:.3f}   "
      f"difference: {tau_hat:.3f}")

# %% [markdown]
# ### Six people, twenty experiments

# %%
six = pd.DataFrame({"Y(0)": [0, 0, 0, 1, 0, 1],
                    "Y(1)": [1, 1, 1, 1, 0, 0]},
                   index=pd.Index(range(1, 7), name="person"))
six["effect"] = six["Y(1)"] - six["Y(0)"]
print(six.to_string())
print(f"\naverage effect: {six['effect'].mean():.4f}")

# %%
six_y0, six_y1 = six["Y(0)"].to_numpy(), six["Y(1)"].to_numpy()
six_rows = []
for chosen in combinations(range(6), 3):
    arm = np.zeros(6, bool)
    arm[list(chosen)] = True
    treated, control = six_y1[arm], six_y0[~arm]
    six_rows.append({
        "offered": " ".join(str(i + 1) for i in chosen),
        "mean, offered": treated.mean(),
        "mean, not": control.mean(),
        "estimate": treated.mean() - control.mean(),
        "var_hat": treated.var(ddof=1) / 3 + control.var(ddof=1) / 3,
    })
six_all = pd.DataFrame(six_rows)
print(six_all.head(6).round(3).to_string(index=False))
print("...")
print(f"\nmean of the 20 estimates: {six_all['estimate'].mean():.4f}")
print(f"SD of the 20 estimates  : {six_all['estimate'].std(ddof=0):.4f}")

# %%
# Figure: The difference in means in each of the 20 possible experiments on six people.
fig_six, ax_six = plt.subplots(figsize=(7, 2.9))
six_truth = six["effect"].mean()
six_sd = six_all["estimate"].std(ddof=0)
for value, group in six_all.groupby(six_all["estimate"].round(4)):
    ax_six.scatter([value] * len(group), np.arange(1, len(group) + 1),
                   s=130, color=BLUE)
    ax_six.text(value, len(group) + 0.9, f"{len(group)} experiments",
                ha="center", color=INK, fontsize=9)
ax_six.axvline(six_truth, color=INK, lw=1, ls="--", zorder=0)
ax_six.text(six_truth + 0.012, 11.6, "average effect, 1/3", color=INK,
            fontsize=9, va="top")
ax_six.annotate("", xy=(six_truth - six_sd, -0.9), xytext=(six_truth + six_sd, -0.9),
                arrowprops=dict(arrowstyle="<->", color=ORANGE, lw=1.5))
ax_six.text(six_truth + six_sd + 0.02, -0.9,
            f"one SD either side: {six_sd:.3f}",
            color=ORANGE, fontsize=9, va="center")
ax_six.set_xlim(-0.2, 1.05)
ax_six.set_ylim(-2, 12)
ax_six.set_yticks([])
ax_six.spines["left"].set_visible(False)
ax_six.set_xticks([0, 1 / 3, 2 / 3], ["0", "1/3", "2/3"])
ax_six.set_xlabel("difference in means")
fig_six.tight_layout()
plt.show()

# %% [markdown]
# ### Neyman: how precise is the estimate?

# %%
s1, s0 = y[d == 1].var(ddof=1), y[d == 0].var(ddof=1)
se = np.sqrt(s1 / n1 + s0 / n0)
lo, hi = tau_hat - 1.96 * se, tau_hat + 1.96 * se
print(f"standard error: {se:.4f}   95% interval: {lo:.3f} to {hi:.3f}")

# %%
S1, S0 = six_y1.var(ddof=1), six_y0.var(ddof=1)
S_tau = (six_y1 - six_y0).var(ddof=1)
print(f"S1^2 = {S1:.4f}   S0^2 = {S0:.4f}   S_tau^2 = {S_tau:.4f}")
print(f"formula, all three terms        : {S1 / 3 + S0 / 3 - S_tau / 6:.4f}")
print(f"variance of the 20 estimates    : {six_all['estimate'].var(ddof=0):.4f}")
print(f"first two terms only            : {S1 / 3 + S0 / 3:.4f}")
print(f"Neyman's estimator, mean over 20: {six_all['var_hat'].mean():.4f}")

# %%
# Table: True and estimated standard errors in three populations that share the observed outcome rates.
rng = np.random.default_rng(2026)
n = len(ru)
k1, k0 = round(ybar1 * n), round(ybar0 * n)

y1_pop = np.zeros(n, int)
y1_pop[:k1] = 1                                   # collect if paid

y0_none = np.zeros(n, int)
y0_none[:k0] = 1                                  # nobody deterred by money
y0_many = np.zeros(n, int)
y0_many[n - k0:] = 1                              # as many deterred as possible
y0_indep = np.zeros(n, int)
y0_indep[rng.choice(n, k0, replace=False)] = 1    # unrelated


def repeat_experiment(y0_pop, y1_pop, reps=5000):
    est, se_hat = np.empty(reps), np.empty(reps)
    for r in range(reps):
        a = np.zeros(n, bool)
        a[rng.choice(n, n1, replace=False)] = True
        t, c = y1_pop[a], y0_pop[~a]
        est[r] = t.mean() - c.mean()
        se_hat[r] = np.sqrt(t.var(ddof=1) / n1 + c.var(ddof=1) / n0)
    truth = (y1_pop - y0_pop).mean()
    cover = np.mean(np.abs(est - truth) <= 1.96 * se_hat)
    return [(y0_pop > y1_pop).sum(), est.std(), se_hat.mean(), cover]


rows = {"Nobody deterred": repeat_experiment(y0_none, y1_pop),
        "Unrelated": repeat_experiment(y0_indep, y1_pop),
        "Many deterred": repeat_experiment(y0_many, y1_pop)}
pd.DataFrame(rows, index=["people deterred by money", "true SE",
                          "Neyman SE, average", "coverage of 95% interval"]
             ).T.round(4).astype({"people deterred by money": int})


# %%
# Figure: The true standard error of the difference in means and the Neyman standard error, for every population with Rumphi's outcome rates.
def true_se(deterred):
    """Exact SE of the difference in means when `deterred` people have
    Y(0) = 1 and Y(1) = 0, holding the two outcome rates fixed."""
    helped = k1 - (k0 - deterred)
    tau_i = np.r_[np.ones(helped), -np.ones(deterred),
                  np.zeros(n - helped - deterred)]
    return np.sqrt(y1_pop.var(ddof=1) / n1 + y0_none.var(ddof=1) / n0
                   - tau_i.var(ddof=1) / n)


deterred_grid = np.arange(0, n - k1 + 1)
true_curve = np.array([true_se(m) for m in deterred_grid])
neyman_level = np.sqrt(y1_pop.var(ddof=1) / n1 + y0_none.var(ddof=1) / n0)

fig_np, ax_np = plt.subplots(figsize=(7, 3.3))
ax_np.fill_between(deterred_grid, true_curve, neyman_level, color=ORANGE,
                   alpha=0.12, lw=0)
ax_np.plot(deterred_grid, true_curve, color=BLUE, lw=2)
ax_np.axhline(neyman_level, color=ORANGE, lw=2)
marks = {"Nobody deterred": 0, "Unrelated": int((y0_indep > y1_pop).sum()),
         "Many deterred": n - k1}
for name, m in marks.items():
    ax_np.scatter([m], [true_se(m)], color=BLUE, s=35, zorder=3)
    ax_np.annotate(name, xy=(m, true_se(m)),
                   xytext=(5, 6) if m < 200 else (-8, -13),
                   textcoords="offset points", color=INK, fontsize=9,
                   ha="left" if m < 200 else "right")
ax_np.text(120, neyman_level + 0.0008, "Neyman standard error: first two terms",
           color=ORANGE, fontsize=9)
ax_np.text(95, 0.0165, "true standard error", color=BLUE, fontsize=9)
ax_np.text(125, 0.0245, "the term that cannot be estimated", color=MUTED,
           fontsize=9)
ax_np.set_ylim(0, 0.034)
ax_np.set_xlabel("people deterred by money")
ax_np.set_ylabel("standard error")
fig_np.tight_layout()
plt.show()

print("true SE by formula:",
      "  ".join(f"{name}: {true_se(m):.4f}" for name, m in marks.items()))

# %% [markdown]
# ### What a 95 per cent interval promises

# %%
# Figure: One hundred 95 per cent intervals from repeated randomizations of two populations with the same outcome rates.
rng_cov = np.random.default_rng(503)
fig_cov, axes_cov = plt.subplots(2, 1, figsize=(7, 4.6), sharex=True, sharey=True)
missed = {}
for ax_cov, (name, y0_this) in zip(axes_cov, [("Nobody deterred", y0_none),
                                             ("Many deterred", y0_many)]):
    truth = (y1_pop - y0_this).mean()
    miss_count = 0
    for i in range(100):
        arm = np.zeros(n, bool)
        arm[rng_cov.choice(n, n1, replace=False)] = True
        t_out, c_out = y1_pop[arm], y0_this[~arm]
        est_i = t_out.mean() - c_out.mean()
        se_i = np.sqrt(t_out.var(ddof=1) / n1 + c_out.var(ddof=1) / n0)
        miss = abs(est_i - truth) > 1.96 * se_i
        miss_count += miss
        ax_cov.plot([i, i], [est_i - 1.96 * se_i, est_i + 1.96 * se_i],
                    color=ORANGE if miss else MUTED, lw=2.2 if miss else 1.1)
        ax_cov.plot([i], [est_i], ".", color=ORANGE if miss else INK, ms=3)
    missed[name] = int(miss_count)
    ax_cov.axhline(truth, color=BLUE, lw=1.2)
    ax_cov.set_title(f"{name}: {miss_count} of 100 intervals miss", loc="left",
                     color=INK, fontsize=10)
    ax_cov.set_ylabel("difference in means")
axes_cov[1].set_xlabel("randomization")
fig_cov.tight_layout()
plt.show()
print(missed)

# %% [markdown]
# ### Fisher: did the treatment do anything?

# %%
v = ru[ru["villnum"] == 142]
yv, dv = v["got"].to_numpy(), v["any"].to_numpy()
print("offered  :", dv)
print("collected:", yv)
obs_v = yv[dv == 1].mean() - yv[dv == 0].mean()
print(f"difference in means: {obs_v:.2f}")

# %%
science = pd.DataFrame({
    "offered": dv,
    "collected": yv,
    "Y(0), data": np.where(dv == 0, yv.astype(str), "?"),
    "Y(1), data": np.where(dv == 1, yv.astype(str), "?"),
    "Y(0), sharp null": yv,
    "Y(1), sharp null": yv,
}, index=pd.Index(range(1, 13), name="person"))
print(science.to_string())

# %%
perm_v = []
for treated in combinations(range(len(yv)), int(dv.sum())):
    a = np.zeros(len(yv), bool)
    a[list(treated)] = True
    perm_v.append(yv[a].mean() - yv[~a].mean())
perm_v = np.array(perm_v)

as_extreme = np.abs(perm_v) >= abs(obs_v) - 1e-12
print(f"{len(perm_v)} assignments, {as_extreme.sum()} at least as extreme, "
      f"p = {as_extreme.mean():.4f}")

# %%
perm = np.empty(10_000)
for r in range(len(perm)):
    a = rng.permutation(d)
    perm[r] = y[a == 1].mean() - y[a == 0].mean()
print(f"largest |difference| in 10,000 reassignments: {np.abs(perm).max():.3f}")
print(f"observed: {tau_hat:.3f}")

# %%
# Figure: Differences in means under the sharp null.
fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))

ax = axes[0]
vals, counts = np.unique(np.round(perm_v, 4), return_counts=True)
colours = [ORANGE if abs(x) >= abs(obs_v) - 1e-9 else BLUE for x in vals]
ax.bar(vals, counts, width=0.1, color=colours)
ax.annotate("observed, 0.50", xy=(0.5, counts[np.isclose(vals, 0.5)][0]),
            xytext=(0.5, 150), ha="center", color=INK, fontsize=9,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax.set_title("Village 142: 12 people", loc="left", color=INK, fontsize=10)
ax.set_xlabel("difference in means")
ax.set_ylabel("assignments")

ax = axes[1]
ax.hist(perm, bins=25, color=BLUE)
ax.axvline(tau_hat, color=ORANGE, lw=2)
ax.text(tau_hat - 0.012, ax.get_ylim()[1] * 0.9, "observed, 0.45",
        ha="right", color=INK, fontsize=9)
ax.set_title("Rumphi: 986 people", loc="left", color=INK, fontsize=10)
ax.set_xlabel("difference in means")
ax.set_xlim(-0.2, 0.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Two questions, two answers

# %%
rng_fn = np.random.default_rng(505)
fn_n, fn_n1 = 100, 20
fn_y0 = rng_fn.normal(0, 1, fn_n)
fn_effect = rng_fn.normal(0, 3, fn_n)
fn_effect -= fn_effect.mean()                 # average effect exactly zero
fn_y1 = fn_y0 + fn_effect
print(f"average effect: {abs(fn_effect.mean()):.3f}   "
      f"people with a non-zero effect: {(fn_effect != 0).sum()}   "
      f"SD of Y(0): {fn_y0.std(ddof=1):.2f}   SD of Y(1): {fn_y1.std(ddof=1):.2f}")


def diff_and_t(outcome, arms):
    """Difference in means and Neyman t statistic for each row of `arms`."""
    m1, m0 = arms.sum(1), (~arms).sum(1)
    mean1 = (arms * outcome).sum(1) / m1
    mean0 = (~arms * outcome).sum(1) / m0
    var1 = (arms * (outcome - mean1[:, None]) ** 2).sum(1) / (m1 - 1)
    var0 = (~arms * (outcome - mean0[:, None]) ** 2).sum(1) / (m0 - 1)
    diff = mean1 - mean0
    return diff, diff / np.sqrt(var1 / m1 + var0 / m0)


fn_base = np.zeros(fn_n, bool)
fn_base[:fn_n1] = True
fn_reject = np.zeros((2000, 3), bool)
for e in range(len(fn_reject)):
    arm = rng_fn.permutation(fn_base)
    observed = np.where(arm, fn_y1, fn_y0)
    diff_obs, t_obs = diff_and_t(observed, arm[None, :])
    shuffles = rng_fn.permuted(np.tile(fn_base, (500, 1)), axis=1)
    diff_null, t_null = diff_and_t(observed, shuffles)
    fn_reject[e] = [abs(t_obs[0]) > 1.96,
                    np.mean(np.abs(diff_null) >= abs(diff_obs[0])) < 0.05,
                    np.mean(np.abs(t_null) >= abs(t_obs[0])) < 0.05]

fn_rates = pd.Series(fn_reject.mean(0), index=[
    "Neyman: |t| > 1.96",
    "Fisher, difference in means",
    "Fisher, t statistic"]).round(3)
print(fn_rates.to_string())

# %%
# Figure: A population in which the average effect is zero and the sharp null is false.
fig_fn, axes_fn = plt.subplots(1, 2, figsize=(9, 3.2),
                               gridspec_kw={"width_ratios": [1, 1.15]})
ax_fn = axes_fn[0]
fn_bins = np.linspace(-9, 9, 28)
ax_fn.hist(fn_y1, bins=fn_bins, color=BLUE, alpha=0.75)
ax_fn.hist(fn_y0, bins=fn_bins, histtype="step", color=ORANGE, lw=1.8)
ax_fn.text(-8.8, 22, "Y(0), untreated", color=ORANGE, fontsize=9)
ax_fn.text(2.6, 9, "Y(1), treated", color=BLUE, fontsize=9)
ax_fn.set_xlabel("potential outcome")
ax_fn.set_ylabel("people")
ax_fn.set_title("Same mean, different spread", loc="left", color=INK, fontsize=10)

ax_fn = axes_fn[1]
ax_fn.barh(range(3), fn_rates.values[::-1], color=[BLUE, ORANGE, BLUE], height=0.6)
for i, rate in enumerate(fn_rates.values[::-1]):
    ax_fn.text(max(rate, 0.05) + 0.005, i, f"{rate:.3f}", va="center",
               color=INK, fontsize=9)
ax_fn.axvline(0.05, color=INK, lw=1, ls="--")
ax_fn.text(0.054, 2.42, "nominal 5 per cent", color=INK, fontsize=9)
ax_fn.set_yticks(range(3), fn_rates.index[::-1])
ax_fn.set_ylim(-0.5, 2.7)
ax_fn.set_xlim(0, 0.25)
ax_fn.set_xlabel("share of experiments rejecting")
ax_fn.set_title("Rejections when the average effect is zero", loc="left",
                color=INK, fontsize=10)
fig_fn.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.ttest and sp.ri_test; ttest and ritest; t.test and difference_in_means

# %% [markdown]
# ### The estimate and its interval

# %%
res = sp.ttest(ru, "got", by="any", unequal=True, reverse=True)
print(res.summary())

# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton, clear
# keep if district == "Rumphi"
# ttest got, by(any) unequal
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# df <- read_dta("thornton.dta")
# ru <- subset(df, district == "Rumphi")
# t.test(ru$got[ru$any == 1], ru$got[ru$any == 0])
# ```

# %%
dim = sp.difference_in_means(ru, "got", "any")
print(f"estimate {dim.estimate:.4f}   se {dim.se:.4f}   "
      f"95% CI {dim.ci[0]:.4f} to {dim.ci[1]:.4f}")

# %% [markdown]
# ### The randomization test

# %%
ri = sp.ri_test(ru, y="got", treat="any", n_perms=10_000, seed=2026)
print(ri.summary())

# %%
ri_v = sp.ri_test(v, y="got", treat="any", n_perms=10_000, seed=2026)
print(f"village 142: p = {ri_v['p_value']:.4f}, "
      f"exact = {ri_v['exact']}, assignments = {ri_v['n_perms']}")

# %% [markdown]
# *Stata:*
#
# ```stata
# * official Stata
# permute any diff = (r(mu_2) - r(mu_1)), reps(10000) seed(2026) nodots: ///
#     ttest got, by(any)
#
# * community command: ssc install ritest
# ritest any _b[any], reps(10000) seed(2026) nodots: regress got any
# ```

# %% [markdown]
# *R:*
#
# ```r
# gap <- function(arm, got) mean(got[arm == 1]) - mean(got[arm == 0])
# set.seed(2026)
# draws <- replicate(10000, gap(sample(ru$any), ru$got))
# c(observed = gap(ru$any, ru$got), largest_draw = max(abs(draws)),
#   as_large = sum(abs(draws) >= abs(gap(ru$any, ru$got))))
#
# # village 142 has 12 people: list the assignments instead of drawing them
# v <- subset(ru, villnum == 142)
# all_arms <- combn(nrow(v), sum(v$any), function(i) gap(seq_len(nrow(v)) %in% i, v$got))
# c(assignments = length(all_arms), p = mean(abs(all_arms) >= abs(gap(v$any, v$got)) - 1e-9))
# ```

# %%
ri_t = sp.ri_test(ru, y="got", treat="any", stat="t", n_perms=10_000, seed=2026)
print(f"statistic: {ri_t['observed']:.3f}   p-value: {ri_t['p_value']:.4f}   "
      f"draws: {ri_t['n_perms']:,}")

# %% [markdown]
# ### Putting the three districts together

# %%
pooled = sp.difference_in_means(df, "got", "any")
blocked = sp.difference_in_means(df, "got", "any", blocks="district")
print(blocked.detail.round(4).to_string(index=False))
print(f"\nignoring districts: {pooled.estimate:.4f}")
print(f"by district       : {blocked.estimate:.4f}   se {blocked.se:.4f}   "
      f"95% CI {blocked.ci[0]:.4f} to {blocked.ci[1]:.4f}")

# %%
ri_all = sp.ri_test(df, y="got", treat="any", strata="district",
                    n_perms=10_000, seed=2026)
p_all = ri_all["p_value"]
print("randomization p-value, reassigning within district:",
      f"{p_all:.4f}" if p_all > 0 else f"<= 1/{ri_all['n_perms'] + 1:,}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use thornton, clear
# encode district, gen(dist)
# regress got i.any##i.dist, vce(hc2)
# margins, dydx(any)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(estimatr)
#
# difference_in_means(got ~ any, blocks = district, data = df)
# ```

# %%
# Figure: Collection rates by arm in each district and in the pooled sample.
cells = df.groupby(["district", "any"])["got"].agg(["mean", "size"])
mix = pd.crosstab(df["any"], df["district"], normalize="index")
names = ["Balaka", "Mchinji", "Rumphi"]

fig_d, (ax_d, ax_mix) = plt.subplots(
    2, 1, figsize=(7, 4.4), gridspec_kw={"height_ratios": [3.2, 1]})
for pos, name in enumerate(names + ["Pooled"]):
    if name == "Pooled":
        rate = df.groupby("any")["got"].mean()
        size = df.groupby("any")["got"].size()
    else:
        rate, size = cells.loc[name, "mean"], cells.loc[name, "size"]
    ax_d.plot([pos, pos], [rate[0], rate[1]], color=MUTED, lw=1, zorder=1)
    ax_d.scatter([pos, pos], [rate[0], rate[1]], s=[size[0] / 4, size[1] / 4],
                 color=[ORANGE, BLUE], zorder=2)
    ax_d.text(pos + 0.17, (rate[0] + rate[1]) / 2, f"{rate[1] - rate[0]:.3f}",
              color=INK, fontsize=9, va="center")
ax_d.axvline(2.5, color="#bbbbbb", lw=0.8)
ax_d.text(-0.42, 0.93, "offered money", color=BLUE, fontsize=9)
ax_d.text(-0.42, 0.10, "not offered", color=ORANGE, fontsize=9)
ax_d.set_xticks(range(4), names + ["Pooled"])
ax_d.set_xlim(-0.5, 3.6)
ax_d.set_ylim(0, 1)
ax_d.set_ylabel("share collecting result")

left = np.zeros(2)
shades = {"Balaka": "#c9ccd3", "Mchinji": "#9aa0ab", "Rumphi": "#5b6270"}
for name in names:
    width = mix[name].to_numpy()
    ax_mix.barh([0, 1], width, left=left, color=shades[name], height=0.62)
    for row in (0, 1):
        ax_mix.text(left[row] + width[row] / 2, row, f"{name} {width[row]:.0%}",
                    ha="center", va="center", fontsize=8.5,
                    color="white" if name == "Rumphi" else INK)
    left += width
ax_mix.set_yticks([0, 1], ["not offered", "offered money"])
ax_mix.set_xlim(0, 1)
ax_mix.set_xticks([])
ax_mix.spines["bottom"].set_visible(False)
ax_mix.set_title("Where each arm's people live", loc="left", color=INK, fontsize=10)
fig_d.tight_layout()
plt.show()

# %% [markdown]
# ## Asking the agent, and where agents go wrong: testing balance as if it were a hypothesis

# %%
# Table: Covariates by arm, all three districts pooled.
sp.balance_table(df, treat="any", covariates=covs, labels=labels,
                 output="dataframe")

# %%
from scipy import stats

X = ru[covs]
reject = np.empty((2000, len(covs)), bool)
for r in range(len(reject)):
    a = rng.permutation(d)
    for j, c in enumerate(covs):
        x = X[c].to_numpy()
        keep = ~np.isnan(x)
        p = stats.ttest_ind(x[keep & (a == 1)], x[keep & (a == 0)],
                            equal_var=False).pvalue
        reject[r, j] = p < 0.05

print(f"share of tests with p < 0.05         : {reject.mean():.3f}")
print(f"share of tables with at least one    : {reject.any(axis=1).mean():.3f}")

# %%
# Figure: Balance tests on 20 noise covariates in 2,000 randomizations of 986 people.
rng_bal = np.random.default_rng(504)
noise = rng_bal.normal(size=(len(ru), 20))
pvals = np.empty((2000, 20))
for rep in range(len(pvals)):
    arm = rng_bal.permutation(d)
    pvals[rep] = stats.ttest_ind(noise[arm == 1], noise[arm == 0],
                                 equal_var=False).pvalue
stars = (pvals < 0.05).sum(axis=1)

fig_bal, axes_bal = plt.subplots(1, 2, figsize=(9, 3.2))
ax_bal = axes_bal[0]
heights, edges, patches = ax_bal.hist(pvals.ravel(), bins=np.linspace(0, 1, 21),
                                      color=BLUE)
patches[0].set_facecolor(ORANGE)
ax_bal.text(0.07, heights.max() * 1.06, "p < 0.05", color=ORANGE, fontsize=9)
ax_bal.set_ylim(0, heights.max() * 1.18)
ax_bal.set_xlabel("p-value of a balance test")
ax_bal.set_ylabel("tests")
ax_bal.set_title("40,000 tests of a true hypothesis", loc="left", color=INK,
                 fontsize=10)

ax_bal = axes_bal[1]
counts_k = np.arange(0, 7)
share_k = np.array([(stars == k).mean() for k in counts_k])
ax_bal.bar(counts_k, share_k, color=[BLUE] + [ORANGE] * 6, width=0.7)
ax_bal.plot(counts_k, stats.binom.pmf(counts_k, 20, 0.05), "o", color=INK, ms=4)
ax_bal.text(3.1, 0.30, "dots: binomial(20, 0.05)", color=INK, fontsize=9)
ax_bal.set_xlabel('covariates "significantly" unbalanced, of 20')
ax_bal.set_ylabel("share of tables")
ax_bal.set_title("Stars per balance table", loc="left", color=INK, fontsize=10)
fig_bal.tight_layout()
plt.show()

print(f"share of tests with p < 0.05     : {(pvals < 0.05).mean():.3f}")
print(f"tables with at least one         : {(stars > 0).mean():.3f}"
      f"   (1 - 0.95^20 = {1 - 0.95 ** 20:.3f})")
print(f"tables with two or more          : {(stars > 1).mean():.3f}")
print(f"average number per table         : {stars.mean():.2f}")


# %%
def r_squared(a, Z):
    Z1 = np.column_stack([np.ones(len(Z)), Z])
    resid = a - Z1 @ np.linalg.lstsq(Z1, a, rcond=None)[0]
    return 1 - resid.var() / a.var()


full = ru.dropna(subset=covs)
Z, a_obs = full[covs].to_numpy(), full["any"].to_numpy().astype(float)
obs_r2 = r_squared(a_obs, Z)
perm_r2 = np.array([r_squared(rng.permutation(a_obs), Z) for _ in range(5000)])
print(f"R-squared of treatment on the covariates: {obs_r2:.4f}")
print(f"randomization p-value                   : {(perm_r2 >= obs_r2).mean():.3f}")

# %% [markdown]
# ## The experiments behind the 2019 prize

# %% [markdown]
# ### The same design on a screen

# %% [markdown]
# ## Where this returns in observational data: exchangeability becomes an assumption

# %%
# Figure: The same 986 people and the same 628 vouchers, assigned by lot or by a field worker who favours people likely to collect anyway.
rng_sel = np.random.default_rng(506)
sel_truth = (y1_pop - y0_indep).mean()
keen = np.where(y0_indep == 1, 2.0, 1.0)


def assign(by_lot):
    arm = np.zeros(n, bool)
    weights = None if by_lot else keen / keen.sum()
    arm[rng_sel.choice(n, n1, replace=False, p=weights)] = True
    return arm


sel = {}
for rule in ("by lot", "by choice"):
    out = np.empty((2000, 3))
    for i in range(len(out)):
        arm = assign(rule == "by lot")
        out[i] = [y0_indep[arm].mean(), y0_indep[~arm].mean(),
                  y1_pop[arm].mean() - y0_indep[~arm].mean()]
    sel[rule] = out

fig_sel, axes_sel = plt.subplots(1, 2, figsize=(9, 3.3))
ax_sel = axes_sel[0]
for pos, rule in zip([0, 2.6], sel):
    y0_treated, y0_control = sel[rule][:, 0].mean(), sel[rule][:, 1].mean()
    ax_sel.bar([pos, pos + 0.9], [y0_treated, y0_control], width=0.8,
               color=[BLUE, ORANGE])
    for bx, bh in zip([pos, pos + 0.9], [y0_treated, y0_control]):
        ax_sel.text(bx, bh + 0.01, f"{bh:.2f}", ha="center", color=INK, fontsize=9)
ax_sel.set_xticks([0.45, 3.05], ["assigned by lot", "assigned by choice"])
ax_sel.set_ylim(0, 0.5)
ax_sel.set_ylabel("share with Y(0) = 1")
ax_sel.text(-0.4, 0.46, "blue: given a voucher   orange: not", color=MUTED,
            fontsize=9)
ax_sel.set_title("Who would collect without money", loc="left", color=INK,
                 fontsize=10)

ax_sel = axes_sel[1]
sel_bins = np.linspace(0.36, 0.66, 61)
ax_sel.hist(sel["by lot"][:, 2], bins=sel_bins, color=BLUE)
ax_sel.hist(sel["by choice"][:, 2], bins=sel_bins, color=MUTED)
ax_sel.axvline(sel_truth, color=INK, lw=1, ls="--")
top = ax_sel.get_ylim()[1]
ax_sel.set_ylim(0, top * 1.22)
ax_sel.text(sel_truth, top * 1.13, f"true effect, {sel_truth:.3f}", color=INK,
            fontsize=9, ha="center")
ax_sel.text(sel["by lot"][:, 2].mean() - 0.05, top * 0.75, "by lot",
            color=BLUE, fontsize=9, ha="right")
ax_sel.text(sel["by choice"][:, 2].mean() - 0.045, top * 0.75, "by choice",
            color=MUTED, fontsize=9, ha="right")
ax_sel.set_xlabel("difference in means")
ax_sel.set_ylabel("assignments")
ax_sel.set_title("What the comparison estimates", loc="left", color=INK,
                 fontsize=10)
fig_sel.tight_layout()
plt.show()

for rule in sel:
    print(f"{rule:9s}: Y(0)=1 among treated {sel[rule][:, 0].mean():.3f}, "
          f"among untreated {sel[rule][:, 1].mean():.3f}; "
          f"mean estimate {sel[rule][:, 2].mean():.3f}, "
          f"SD {sel[rule][:, 2].std():.3f}")
print(f"true average effect: {sel_truth:.3f}")

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: four people, the same two columns
#
# Ana, Ben, Chi and Dev have $Y(0)$ equal to 2, 4, 6 and 8. Two of them will
# be treated, as in the table of six assignments at the start of the chapter.
# In population A the treatment adds 3 for everyone, so $Y(1)$ is 5, 7, 9 and
# 11. In population B the same four values of $Y(1)$ belong to the four people
# in the opposite order: 11, 9, 7 and 5. (a) For each population list the six
# estimates and check that they average to the average effect. (b) Compute the
# true variance of the estimator in each population, from the six estimates
# and from Neyman's formula with all three terms. (c) What does Neyman's
# variance estimator average to in each population? (d) Could data from one
# experiment tell the two populations apart?

# %% [markdown]
# ### By hand: a randomization test on seven people
#
# Seven people, three of them offered money by lot. All three collect their
# result. Of the four not offered, one collects. (a) Compute the difference in
# means. (b) Under the sharp null, how many assignments are there, and how
# many give a difference at least as far from zero as the observed one? What
# is the p-value? (c) With four people and two treated, what is the smallest
# p-value any data could give? How many people does an experiment with equal
# arms need before a two-sided p-value below 0.05 is possible?

# %% [markdown]
# ### Five statements about Rumphi
#
# In Rumphi the difference in means is 0.448, the Neyman standard error is
# 0.030, the 95 per cent interval runs from 0.389 to 0.506, and none of 10,000
# reassignments reaches the observed difference. Say what is wrong, if
# anything, with each statement.
#
# (a) "There is a 95 per cent probability that the average effect in Rumphi
# is between 0.389 and 0.506."
#
# (b) "These 986 people are not a random sample of any population, so the
# standard error has no meaning."
#
# (c) "The standard error may be too small, because the third term of the
# variance was left out."
#
# (d) "The randomization test rejects, so the average effect is not zero."
#
# (e) "In village 142 the p-value is 0.22, so the incentive did not work
# there."

# %% [markdown]
# ### Compute: a placebo outcome
#
# Years of schooling were fixed long before anyone drew a token, so the
# incentive cannot have changed them. Run the randomization test on the three
# districts together with schooling, `educ2004`, as the outcome, first
# reassigning `any` across all the people and then within districts. Drop the
# rows where schooling is missing. (a) What should a test of an effect that
# cannot exist report? (b) What do the two tests report, and why do they
# differ? (c) Which of the two is the test of this experiment?

# %%
school = df.dropna(subset=["educ2004"])
for strata in (None, "district"):
    pl = sp.ri_test(school, y="educ2004", treat="any", strata=strata,
                    n_perms=5000, seed=2026)
    print(f"reassigned {'within districts' if strata else 'across everyone':17s}: "
          f"observed {pl['observed']:.2f}, "
          f"mean of the reassignments {pl['perm_distribution'].mean():.2f}, "
          f"p = {pl['p_value']:.4f}")

pl_blocked = sp.difference_in_means(school, "educ2004", "any", blocks="district")
print(f"difference in schooling, by district and averaged: "
      f"{pl_blocked.estimate:.2f} (standard error {pl_blocked.se:.2f})")


# %% [markdown]
# ### Compute: move the small arm
#
# The population behind [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html#fig-two-nulls) has an average effect of exactly zero
# and a much larger spread with treatment than without. The chapter treated
# 20 of the 100 people and said that "with arms of equal size the three tests
# nearly agree". Using `fn_y0`, `fn_y1`, `fn_effect` and `diff_and_t`, repeat
# the comparison of the three tests with 20, 50 and 80 people treated. For
# each design also compute the true standard error from the formula, the
# Neyman standard error (the first two terms) and the standard deviation of
# the reshuffled differences in means. (a) Is the chapter's claim right?
# (b) Explain the rejection rates of the randomization test on the difference
# in means from the three standard errors.

# %%
def arm_sizes(n_treated, experiments=1000):
    """The three tests of fig-two-nulls when `n_treated` of the 100 are treated."""
    gen = np.random.default_rng(507)
    base = np.zeros(fn_n, bool)
    base[:n_treated] = True
    reject, shuffle_sd = np.zeros((experiments, 3), bool), np.empty(experiments)
    for e in range(experiments):
        arm = gen.permutation(base)
        observed = np.where(arm, fn_y1, fn_y0)
        diff_obs, t_obs = diff_and_t(observed, arm[None, :])
        diff_null, t_null = diff_and_t(
            observed, gen.permuted(np.tile(base, (500, 1)), axis=1))
        reject[e] = [abs(t_obs[0]) > 1.96,
                     np.mean(np.abs(diff_null) >= abs(diff_obs[0])) < 0.05,
                     np.mean(np.abs(t_null) >= abs(t_obs[0])) < 0.05]
        shuffle_sd[e] = diff_null.std()
    two_terms = (fn_y1.var(ddof=1) / n_treated
                 + fn_y0.var(ddof=1) / (fn_n - n_treated))
    return list(reject.mean(0)) + [
        np.sqrt(two_terms - fn_effect.var(ddof=1) / fn_n),
        np.sqrt(two_terms), shuffle_sd.mean()]


pd.DataFrame({f"{k} treated": arm_sizes(k) for k in (20, 50, 80)},
             index=list(fn_rates.index) + ["true SE", "Neyman SE",
                                           "SD of reshuffled differences"]).round(3)

# %% [markdown]
# ### Simulation: vouchers by village
#
# Suppose the vouchers had been given to whole villages. Keep the 986 people
# of Rumphi and their real outcomes, and invent a treatment that does
# nothing: pick half of the 41 villages (`villnum`) by lot and call everyone
# in them "treated". Because the made-up treatment has no effect on anyone,
# every estimate is pure chance. Repeat 2,000 times. For each draw compute the
# difference in means in `got` and the Neyman standard error as if people had
# been assigned one by one. (a) Compare the standard deviation of the 2,000
# estimates with the average Neyman standard error. (b) How often does
# $|t| > 1.96$? (c) For the last draw, run `sp.ri_test` with and without
# `cluster="villnum"`. Which analysis matches the design?

# %%
# Figure: A made-up treatment assigned to whole villages in Rumphi, 2,000 times.
rng_vil = np.random.default_rng(508)
got_ru, village = ru["got"].to_numpy(), ru["villnum"].to_numpy()
village_ids = np.unique(village)

vil_est, vil_se = np.empty(2000), np.empty(2000)
for r in range(len(vil_est)):
    fake = np.isin(village, rng_vil.choice(village_ids, len(village_ids) // 2,
                                           replace=False))
    t_out, c_out = got_ru[fake], got_ru[~fake]
    vil_est[r] = t_out.mean() - c_out.mean()
    vil_se[r] = np.sqrt(t_out.var(ddof=1) / len(t_out)
                        + c_out.var(ddof=1) / len(c_out))

fig_vil, ax_vil = plt.subplots(figsize=(7, 3.0))
vil_bins = np.linspace(-0.16, 0.16, 41)
outside = np.abs(vil_est / vil_se) > 1.96
ax_vil.axvspan(-1.96 * vil_se.mean(), 1.96 * vil_se.mean(), color=BLUE, alpha=0.10, lw=0)
ax_vil.hist([vil_est[~outside], vil_est[outside]], bins=vil_bins, stacked=True,
            color=[BLUE, ORANGE])
ax_vil.set_xlabel("difference in means for a treatment that does nothing")
ax_vil.set_ylabel("draws")
fig_vil.tight_layout()
plt.show()

print(f"SD of the 2,000 estimates {vil_est.std():.4f}   "
      f"average Neyman SE {vil_se.mean():.4f}")
print(f"share of draws with |t| > 1.96: {outside.mean():.3f}")

ru_fake = ru.assign(fake=fake.astype(int))
for cluster in (None, "villnum"):
    pv = sp.ri_test(ru_fake, y="got", treat="fake", cluster=cluster,
                    n_perms=5000, seed=2026)
    print(f"last draw, difference {pv['observed']:.3f}: reassigning "
          f"{'villages' if cluster else 'people  '} gives p = {pv['p_value']:.3f}")

# %% [markdown]
# ### By hand: camps, lentils and what a child costs
#
# Take the published numbers of banerjee2010improving from
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/05-randomized-experiments.html#sec-nobel-2019). The share of children fully immunised at the end was 0.06
# among 860 children in the control villages, 0.18 among 379 in the villages
# with a reliable camp (A), and 0.39 among 382 in the villages where the camp
# also gave lentils and plates (B). (a) Three comparisons of two arms are
# possible. Compute each, and say what question it answers. (b) Compute
# Neyman's standard error and a 95 per cent interval for each, as if the
# children had been randomized one by one. (c) Which fact about the design do
# those intervals ignore? (d) Fully immunising a child cost 55.83 dollars on
# average in A and 27.94 in B, although only B paid for lentils. The authors
# put the cost of one more fully immunised child, in a camp that is open
# anyway, at 1.30 dollars in A and 6.60 in B. If the fixed cost of keeping a
# camp open is the same in both arms, how many times more children did a
# B camp fully immunise?

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent Thornton's full sample with the prompt "check the
# randomization and estimate the effect of the incentive". It returns this.
#
# > Randomization check: schooling differs between the arms by 1.1 years
# > (p < 0.001) and age by 1.6 years (p = 0.007), so randomization failed on
# > these two variables and I added them as controls. The other four
# > covariates have p > 0.05, so the groups are comparable on them. Effect of
# > the incentive: 0.450 (SE 0.022), controlling for schooling and age,
# > n = 2,545. A randomization test with 1,000 permutations of the treatment
# > across the sample gives p = 0.000, which proves the incentive raised the
# > collection rate.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.
