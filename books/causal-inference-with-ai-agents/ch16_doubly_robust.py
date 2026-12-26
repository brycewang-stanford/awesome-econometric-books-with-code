# %% [markdown]
# # Chapter 16. Doubly Robust Estimation: AIPW and TMLE
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Doubly Robust Estimation: AIPW and TMLE](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/16-doubly-robust.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# nh = sp.load_dataset("nhefs").dropna(subset=["wt82_71"])
# x = ["sex", "race", "age", "I(age**2)", "C(education)", "smokeintensity",
#      "I(smokeintensity**2)", "smokeyrs", "I(smokeyrs**2)", "C(exercise)",
#      "C(active)", "wt71", "I(wt71**2)"]
# kw = dict(y="wt82_71", treat="qsmk", covariates=x)
# fits = {"outcome model": sp.g_computation(nh, by_arm=True, se_method="analytic", **kw),
#         "treatment model": sp.ipw(nh, se_method="sandwich", **kw),
#         "both (AIPW)": sp.aipw(nh, cross_fit=False, trim=0, se_method="sandwich", **kw)}
# for name, fit in fits.items():
#     print(f"{name:16s}{fit.estimate:.2f} kg  (SE {fit.se:.2f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import patsy
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

def expit(v):
    return 1 / (1 + np.exp(-v))

def log_odds(p):
    return np.log(p / (1 - p))

def logit_fit(Z, a, w=None, offset=0.0):
    """Coefficients of a logistic regression of a on the columns of Z, by Newton's method."""
    w = np.ones(len(a)) if w is None else w
    b = np.zeros(Z.shape[1])
    for _ in range(30):
        p = expit(Z @ b + offset)
        b += np.linalg.solve((Z * (w * p * (1 - p))[:, None]).T @ Z, Z.T @ (w * (a - p)))
    return b


# %% [markdown]
# ## The question: what if both of our models are a little wrong?

# %%
def world(n=1000, seed=0, steep=1.0, hidden=0.0, effect=1.0):
    """One covariate x; treatment and outcome both depend on x and on s = |x| - 0.8."""
    r = np.random.default_rng(seed)
    x = r.normal(0, 1, n)
    s = np.abs(x) - 0.8
    u = r.normal(0, 1, n)                                  # enters only if hidden > 0
    e = expit(steep * (0.5 * x + 1.0 * s) + hidden * u)    # true probability of treatment
    a = r.binomial(1, e)
    y = effect * a + x + 1.5 * s + hidden * u + r.normal(0, 1, n)
    return pd.DataFrame({"y": y, "a": a, "x": x, "s": s, "e": e})

def three(d, outcome_right=True, treatment_right=True):
    """Regression, weighting and AIPW estimates of the average effect in one dataset."""
    a, y, one = d.a.to_numpy(), d.y.to_numpy(), np.ones(len(d))
    Zm = np.column_stack([one, d.x, d.s] if outcome_right else [one, d.x])
    Ze = np.column_stack([one, d.x, d.s] if treatment_right else [one, d.x])
    m1 = Zm @ np.linalg.lstsq(Zm[a == 1], y[a == 1], rcond=None)[0]   # outcome model, treated
    m0 = Zm @ np.linalg.lstsq(Zm[a == 0], y[a == 0], rcond=None)[0]   # outcome model, untreated
    e = expit(Ze @ logit_fit(Ze, a))                                  # treatment model
    w1, w0 = a / e, (1 - a) / (1 - e)
    return {"regression": (m1 - m0).mean(),
            "weighting": (w1 * y).sum() / w1.sum() - (w0 * y).sum() / w0.sum(),
            "AIPW": (m1 - m0 + w1 * (y - m1) - w0 * (y - m0)).mean()}

one_world = world(seed=16)
print(f"{len(one_world):,} people, {one_world.a.mean():.0%} treated; "
      f"difference in means {one_world.y[one_world.a == 1].mean() - one_world.y[one_world.a == 0].mean():.2f}")

# %%
# Figure: One sample of 1,000 from the simulated world.
xs = np.linspace(-3, 3, 200)
Zx = np.column_stack([np.ones(len(one_world)), one_world.x])
b_ps = logit_fit(Zx, one_world.a.to_numpy())
untreated = one_world[one_world.a == 0]
b_out = np.polyfit(untreated.x, untreated.y, 1)

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
bins = pd.cut(one_world.x, np.linspace(-2.5, 2.5, 16))
share = one_world.groupby(bins, observed=True).agg(x=("x", "mean"), a=("a", "mean"))
axes[0].scatter(share.x, share.a, color=BLUE, s=22, zorder=3)
axes[0].plot(xs, expit(0.5 * xs + np.abs(xs) - 0.8), color=INK, lw=1.4)
axes[0].plot(xs, expit(b_ps[0] + b_ps[1] * xs), color=INK, lw=1.2, ls="--")
axes[0].text(-2.9, 0.93, "true probability", color=INK, fontsize=8.5)
axes[0].text(0.3, 0.2, "logit with x alone", color=INK, fontsize=8.5)
axes[0].set_ylim(0, 1)
axes[0].set_ylabel("share treated")
axes[1].scatter(untreated.x, untreated.y, s=7, color=ORANGE, alpha=0.4, linewidth=0)
axes[1].plot(xs, xs + 1.5 * (np.abs(xs) - 0.8), color=INK, lw=1.4)
axes[1].plot(xs, b_out[1] + b_out[0] * xs, color=INK, lw=1.2, ls="--")
axes[1].text(-2.9, 5.6, "true mean", color=INK, fontsize=8.5)
axes[1].text(0.7, -3.4, "straight line", color=INK, fontsize=8.5)
axes[1].set_ylim(-5, 7)
axes[1].set_ylabel("outcome of the untreated")
for ax in axes:
    ax.set_xlabel("covariate x")
fig.tight_layout()
plt.show()

wrong = three(one_world, outcome_right=False, treatment_right=False)
print(f"truth 1.00; regression with a straight line {wrong['regression']:.2f}; "
      f"weighting with a logit in x alone {wrong['weighting']:.2f}")

# %% [markdown]
# ## The target trial: the same trial as the last two chapters

# %%
panel = sp.load_dataset("lalonde_panel")
earnings = (panel.pivot(index="id", columns="year", values="re")
            .rename(columns={1975: "re75", 1978: "re78"}))
people = panel[panel.year == 1975].drop(columns=["year", "re"]).merge(earnings, on="id")

nsw = people[(people["sample"] == 1) & (people.dwincl == 1)]
trained = nsw[nsw.treated == 1].assign(treat=1)
controls = nsw[nsw.treated == 0].assign(treat=0)
psid = people[people["sample"] == 3].assign(treat=0)
cps = people[people["sample"] == 2].assign(treat=0)
x_nsw = ["age", "educ", "black", "hisp", "married", "nodegree", "re74", "re75"]

trial = pd.concat([trained, controls]).reset_index(drop=True)
experiment = sp.regress("re78 ~ treat", trial, robust="hc2")
benchmark, benchmark_se = experiment.params["treat"], experiment.std_errors["treat"]
in_trial = sp.aipw(trial, y="re78", treat="treat", covariates=x_nsw,
                   propensity=len(trained) / len(trial), cross_fit=False)
print(f"simulated data: {panel.attrs['simulated']}")
print(f"difference in means            : {benchmark:,.0f} (SE {benchmark_se:,.0f})")
print(f"AIPW with the known probability: {in_trial.estimate:,.0f} (SE {in_trial.se:,.0f})")

# %% [markdown]
# ## What replaces randomization: unconfoundedness, with either the outcome model or the treatment model correct

# %% [markdown]
# ### Four worlds

# %%
combos = {"both models right": (True, True),
          "outcome model wrong": (False, True),
          "treatment model wrong": (True, False),
          "both models wrong": (False, False)}
samples = [world(seed=s) for s in range(500)]
draws = {name: pd.DataFrame([three(d, *c) for d in samples]) for name, c in combos.items()}

worlds = pd.concat({name: pd.DataFrame({"mean": d.mean(), "sd": d.std()}) for name, d in draws.items()})
worlds.unstack().round(3)

# %%
# Figure: Sampling distributions of three estimators over 500 simulated samples, in four worlds that differ in which model has the right shape.
colours = {"regression": ORANGE, "weighting": GREEN, "AIPW": BLUE}
fig, axes = plt.subplots(2, 2, figsize=(7.4, 4.6), sharex=True, sharey=True)
bins = np.linspace(0.5, 2.0, 61)
for ax, (name, d) in zip(axes.ravel(), draws.items()):
    for est, colour in colours.items():
        ax.hist(d[est], bins=bins, color=colour, alpha=0.5, linewidth=0)
    ax.axvline(1, color=INK, lw=1)
    ax.set_title(name, fontsize=9.5, color=INK, loc="left")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
for est, colour, xpos in [("regression", ORANGE, 0.03), ("weighting", GREEN, 0.3), ("AIPW", BLUE, 0.56)]:
    axes[0, 0].text(xpos + 0.42, 0.86, est, color=colour, fontsize=8.5, transform=axes[0, 0].transAxes)
for ax in axes[1]:
    ax.set_xlabel("estimate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Why: the bias is a product of two errors

# %%
gx = np.linspace(-8, 8, 4001)
dens = np.exp(-gx ** 2 / 2)
dens /= dens.sum()                                   # the distribution of x, on a fine grid
gs = np.abs(gx) - 0.8
e_true = expit(0.5 * gx + gs)
m_true = {1: 1 + gx + 1.5 * gs, 0: gx + 1.5 * gs}
Zg = np.column_stack([np.ones_like(gx), gx])         # the wrong models see x alone

def line_limit(target, w):
    """Coefficients of the weighted least-squares line through `target`."""
    return np.linalg.solve((Zg * w[:, None]).T @ Zg, (Zg * w[:, None]).T @ target)

coef = {"m1": line_limit(m_true[1], dens * e_true),        # straight line fitted to the treated
        "m0": line_limit(m_true[0], dens * (1 - e_true)),  # and to the untreated
        "e": logit_fit(Zg, e_true, w=dens)}                # logit in x alone

def limits(d_out, d_treat):
    """Large-sample bias of the three estimators when the models are partly wrong."""
    m1 = (1 - d_out) * m_true[1] + d_out * (Zg @ coef["m1"])
    m0 = (1 - d_out) * m_true[0] + d_out * (Zg @ coef["m0"])
    e = (1 - d_treat) * e_true + d_treat * expit(Zg @ coef["e"])
    E = lambda f: float((dens * f).sum())
    return {"regression": E(m1 - m0) - 1,
            "weighting": (E(e_true * m_true[1] / e) / E(e_true / e)
                          - E((1 - e_true) * m_true[0] / (1 - e)) / E((1 - e_true) / (1 - e)) - 1),
            "AIPW": E((m_true[1] - m1) * (e_true - e) / e) + E((m_true[0] - m0) * (e_true - e) / (1 - e))}

shares = [0, 0.1, 0.5, 1]
bias_grid = pd.DataFrame([{"outcome model": a, "treatment model": b, **limits(a, b)}
                          for a in shares for b in shares])
print(bias_grid[bias_grid["outcome model"].isin([0.1, 1]) & (bias_grid["treatment model"] > 0)]
      .round(3).to_string(index=False))

# %% [markdown]
# ### What double robustness does not give

# %%
overlap = []
for steep in [0.5, 1, 1.5, 2, 2.5, 3]:
    est = pd.DataFrame([three(world(seed=s, steep=steep)) for s in range(300)])
    e_one = world(seed=1, steep=steep).e
    overlap.append({"steep": steep, "largest possible weight": (1 / np.minimum(e_one, 1 - e_one)).max(),
                    **{f"sd, {k}": est[k].std() for k in est}, **{f"mean, {k}": est[k].mean() for k in est}})
overlap = pd.DataFrame(overlap).set_index("steep")
overlap.round(3)

# %%
# Figure: Standard deviation of the three estimators over 300 samples as overlap gets worse, with both models correct.
fig, ax = plt.subplots(figsize=(7, 3.1))
for est, colour in colours.items():
    ax.plot(overlap.index, overlap[f"sd, {est}"], color=colour, lw=2, marker="o", ms=4)
    ax.text(3.06, overlap[f"sd, {est}"].iloc[-1], est, color=colour, fontsize=8.5, va="center")
ax.set_xlim(0.4, 3.55)
ax.set_ylim(0, 0.52)
ax.set_xlabel("how strongly the covariate drives treatment (1 is the world above)")
ax.set_ylabel("standard deviation of the estimate")
fig.tight_layout()
plt.show()

# %%
hidden = pd.DataFrame([three(world(seed=s, hidden=0.5)) for s in range(300)])
print(hidden.mean().round(3).to_string())

# %% [markdown]
# ## Doing it by hand: the augmented inverse probability weighted estimator

# %% [markdown]
# ### Ten people

# %%
ten = pd.DataFrame({
    "person": range(1, 11),
    "a":  [1, 1, 0, 0, 1, 1, 0, 1, 0, 0],
    "y":  [8, 5, 2, 4, 9, 6, 6, 7, 1, 3],
    "m1": [6, 6, 6, 6, 7, 7, 7, 4, 4, 4],
    "m0": [3, 3, 3, 3, 5, 5, 5, 2, 2, 2],
    "e":  [0.5, 0.5, 0.5, 0.5, 0.8, 0.8, 0.8, 0.25, 0.25, 0.25],
}).set_index("person")

ten["regression"] = ten.m1 - ten.m0
ten["residual"] = ten.y - np.where(ten.a == 1, ten.m1, ten.m0)
ten["weight"] = np.where(ten.a == 1, 1 / ten.e, -1 / (1 - ten.e))
ten["correction"] = ten.weight * ten.residual
ten["score"] = ten.regression + ten.correction
print(ten.round(2).to_string())
print(f"\nmean of regression column: {ten.regression.mean():.3f}")
print(f"mean of correction column: {ten.correction.mean():.3f}")
print(f"mean of score column     : {ten.score.mean():.3f}")

# %% [markdown]
# ### The same number, starting from the weights

# %%
ipw_term = ten.a * ten.y / ten.e - (1 - ten.a) * ten.y / (1 - ten.e)
augmentation = -(ten.a - ten.e) / ten.e * ten.m1 - (ten.a - ten.e) / (1 - ten.e) * ten.m0
print(f"weighting alone              : {ipw_term.mean():.3f}")
print(f"augmentation from the model  : {augmentation.mean():.3f}")
print(f"sum                          : {(ipw_term + augmentation).mean():.3f}")
print(f"largest difference from the score column: {np.abs(ipw_term + augmentation - ten.score).max():.1e}")

# %% [markdown]
# ### The standard error from the scores

# %% [markdown]
# ### NHEFS by hand

# %%
nhefs = sp.load_dataset("nhefs")
nh = nhefs[nhefs.wt82_71.notna()].copy()
nh["qsmk"] = nh.qsmk.astype(int)

covariates = ["sex", "race", "age", "I(age**2)", "C(education)",
              "smokeintensity", "I(smokeintensity**2)", "smokeyrs", "I(smokeyrs**2)",
              "C(exercise)", "C(active)", "wt71", "I(wt71**2)"]
X = np.asarray(patsy.dmatrix(" + ".join(covariates), nh))
y, a = nh.wt82_71.to_numpy(), nh.qsmk.to_numpy()
n = len(y)

m1 = X @ np.linalg.lstsq(X[a == 1], y[a == 1], rcond=None)[0]     # predicted change if quit
m0 = X @ np.linalg.lstsq(X[a == 0], y[a == 0], rcond=None)[0]     # predicted change if not
e = expit(X @ logit_fit(X, a))                                     # probability of quitting

score = m1 - m0 + a * (y - m1) / e - (1 - a) * (y - m0) / (1 - e)
w1, w0 = a / e, (1 - a) / (1 - e)
by_hand = {"regression": (m1 - m0).mean(),
           "weighting": (w1 * y).sum() / w1.sum() - (w0 * y).sum() / w0.sum(),
           "AIPW": score.mean()}
se_hand = score.std(ddof=1) / np.sqrt(n)
print(f"simulated data: {nhefs.attrs['simulated']}; {n:,} people, {X.shape[1]} columns in each model")
for name, value in by_hand.items():
    print(f"{name:<10}: {value:.4f}")
print(f"correction : {by_hand['AIPW'] - by_hand['regression']:+.4f}")
print(f"AIPW standard error from the scores: {se_hand:.4f}")

# %%
# Figure: Each person's AIPW score against the estimated probability of the treatment they received.
p_received = np.where(a == 1, e, 1 - e)
fig, ax = plt.subplots(figsize=(7, 3.4))
for q, colour in [(0, ORANGE), (1, BLUE)]:
    ax.scatter(p_received[a == q], score[a == q], s=7, color=colour, alpha=0.4, linewidth=0)
ax.axhline(score.mean(), color=INK, lw=1)
ax.text(0.01, score.mean() + 7, f"mean {score.mean():.2f}", color=INK, fontsize=8.5)
ax.text(0.07, -150, "quit", color=BLUE, fontsize=9)
ax.text(0.8, -55, "kept smoking", color=ORANGE, fontsize=9)
ax.set_xlim(0, 1)
ax.set_xlabel("estimated probability of the treatment the person received")
ax.set_ylabel("score, kg")
fig.tight_layout()
plt.show()
top = np.argsort(-np.abs(score - score.mean()))[:16]
print(f"largest |score| {np.abs(score).max():.0f}; the 16 most extreme scores (1%) carry "
      f"{((score[top] - score.mean()) ** 2).sum() / ((score - score.mean()) ** 2).sum():.0%} of the variance")


# %% [markdown]
# ### The same idea done inside the model: targeted maximum likelihood

# %%
def binary_world(n=300, seed=0):
    r = np.random.default_rng(seed)
    x = r.normal(0, 1, n)
    a = r.binomial(1, expit(2 * x))
    y = r.binomial(1, expit(-3 + 0.8 * a + 0.9 * x))
    return pd.DataFrame({"y": y, "a": a, "x": x})

big_x = np.random.default_rng(99).normal(0, 1, 400_000)
risk_true = {1: expit(-3 + 0.8 + 0.9 * big_x).mean(), 0: expit(-3 + 0.9 * big_x).mean()}
bw = binary_world(n=2000, seed=16)
print(f"true risks: treated {risk_true[1]:.4f}, untreated {risk_true[0]:.4f}, "
      f"difference {risk_true[1] - risk_true[0]:.4f}")
print(f"one sample of {len(bw):,}: {bw.y.sum()} events, {bw.a.sum()} treated; "
      f"crude risks {bw.y[bw.a == 1].mean():.3f} and {bw.y[bw.a == 0].mean():.3f}")


# %%
def tmle_by_hand(d, outcome_covariates=(), bound=0.025):
    a, y, one = d.a.to_numpy(), d.y.to_numpy(), np.ones(len(d))
    extra = [d[c].to_numpy() for c in outcome_covariates]
    b = logit_fit(np.column_stack([one, a] + extra), y)             # 1. initial outcome model
    Q1 = expit(np.column_stack([one, one] + extra) @ b)
    Q0 = expit(np.column_stack([one, 0 * one] + extra) @ b)
    Zg = np.column_stack([one, d.x])
    g = np.clip(expit(Zg @ logit_fit(Zg, a)), bound, 1 - bound)     # 2. treatment model
    H = a / g - (1 - a) / (1 - g)                                   # 3. the clever covariate
    QA = np.where(a == 1, Q1, Q0)
    eps = logit_fit(H[:, None], y, offset=log_odds(QA))[0]          # 4. one-parameter fluctuation
    Q1s = expit(log_odds(Q1) + eps / g)                             # 5. updated predictions
    Q0s = expit(log_odds(Q0) - eps / (1 - g))
    QAs = np.where(a == 1, Q1s, Q0s)
    return {"eps": eps, "H": H, "g": g, "Q1": Q1, "Q0": Q0, "Q1s": Q1s, "Q0s": Q0s,
            "correction before": (H * (y - QA)).mean(), "correction after": (H * (y - QAs)).mean(),
            "plug-in before": (Q1 - Q0).mean(), "TMLE": (Q1s - Q0s).mean(),
            "risk1 AIPW": (Q1 + a * (y - Q1) / g).mean(), "risk0 AIPW": (Q0 + (1 - a) * (y - Q0) / (1 - g)).mean(),
            "risk1 TMLE": Q1s.mean(), "risk0 TMLE": Q0s.mean()}

t = tmle_by_hand(bw)
for key in ["plug-in before", "correction before", "eps", "correction after", "TMLE"]:
    print(f"{key:<18}: {t[key]: .4f}")
print(f"AIPW from the initial model: {t['plug-in before'] + t['correction before']:.4f}")

# %% [markdown]
# ### Why the bounds matter

# %%
runs = pd.DataFrame([{k: v for k, v in tmle_by_hand(binary_world(seed=s), ["x"], bound=0.01).items()
                      if k.startswith("risk")} for s in range(1000)])
print(pd.DataFrame({"mean": runs.mean(), "sd": runs.std(), "min": runs.min(),
                    "share below 0": (runs < 0).mean()}).round(4).to_string())

# %%
# Figure: Estimated risk of the event without treatment in 1,000 simulated samples of 300, from AIPW and from TMLE with the same two models.
fig, axes = plt.subplots(2, 1, figsize=(7, 3.2), sharex=True)
bins = np.linspace(-0.1, 0.3, 81)
for ax, col, colour, name in [(axes[0], "risk0 AIPW", BLUE, "AIPW"), (axes[1], "risk0 TMLE", PURPLE, "TMLE")]:
    ax.hist(runs[col], bins=bins, color=colour, alpha=0.55, linewidth=0)
    ax.hist(runs[col][runs[col] < 0], bins=bins, color=colour, linewidth=0)
    ax.axvline(0, color=INK, lw=1, ls=":")
    ax.axvline(risk_true[0], color=INK, lw=1)
    ax.text(0.99, 0.75, name, color=colour, fontsize=9, ha="right", transform=ax.transAxes)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[0].text(risk_true[0] + 0.004, 0.8, "truth", color=INK, fontsize=8.5, transform=axes[0].get_xaxis_transform())
axes[1].set_xlabel("estimated risk without treatment")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.aipw and sp.tmle; teffects aipw and eltmle; WeightIt and tmle

# %% [markdown]
# ### sp.aipw and teffects aipw

# %%
kw = dict(y="wt82_71", treat="qsmk", covariates=covariates)
classical = sp.aipw(nh, cross_fit=False, trim=0, **kw)                           # SE from the scores
stacked = sp.aipw(nh, cross_fit=False, trim=0, se_method="sandwich", **kw)       # SE as teffects
crossfit = sp.aipw(nh, **kw)                                                     # the defaults

print(f"by hand               : {by_hand['AIPW']:.6f}   SE {se_hand:.6f}")
print(f"sp.aipw, influence SE : {classical.estimate:.6f}   SE {classical.se:.6f}")
print(f"sp.aipw, sandwich SE  : {stacked.estimate:.6f}   SE {stacked.se:.6f}   "
      f"95% interval {stacked.ci[0]:.4f} to {stacked.ci[1]:.4f}")
print(f"sp.aipw, defaults     : {crossfit.estimate:.6f}   SE {crossfit.se:.6f}")

seeds = np.array([sp.aipw(nh, seed=s, **kw).estimate for s in range(20)])
print(f"defaults over 20 fold assignments: {seeds.min():.3f} to {seeds.max():.3f}, mean {seeds.mean():.3f}")


# %% [markdown]
# *Stata:*
#
# ```stata
# use nhefs16, clear
# teffects aipw (wt82_71 i.sex i.race c.age##c.age i.education ///
#         c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#         i.exercise i.active c.wt71##c.wt71) ///
#     (qsmk i.sex i.race c.age##c.age i.education ///
#         c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#         i.exercise i.active c.wt71##c.wt71)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# nh <- as.data.frame(read_dta("nhefs16.dta"))
# for (v in c("sex", "race", "education", "exercise", "active")) nh[[v]] <- factor(nh[[v]])
# x <- ~ sex + race + age + I(age^2) + education + smokeintensity + I(smokeintensity^2) +
#   smokeyrs + I(smokeyrs^2) + exercise + active + wt71 + I(wt71^2)
#
# e <- fitted(glm(update(x, qsmk ~ .), data = nh, family = binomial))
# m1 <- predict(lm(update(x, wt82_71 ~ .), data = nh, subset = qsmk == 1), nh)
# m0 <- predict(lm(update(x, wt82_71 ~ .), data = nh, subset = qsmk == 0), nh)
# a <- nh$qsmk; y <- nh$wt82_71
# score <- m1 - m0 + a * (y - m1) / e - (1 - a) * (y - m0) / (1 - e)
# c(AIPW = mean(score), se = sd(score) / sqrt(length(score)))
# ```

# %% [markdown]
# ### teffects ipwra: the other doubly robust estimator

# %%
def wls(Z, target, w):
    root = np.sqrt(w)
    return np.linalg.lstsq(Z * root[:, None], target * root, rcond=None)[0]

g1 = wls(X[a == 1], y[a == 1], 1 / e[a == 1])                # weighted fit among quitters
g0 = wls(X[a == 0], y[a == 0], 1 / (1 - e[a == 0]))          # and among the others
ipwra = (X @ g1 - X @ g0).mean()
print(f"IPWRA by hand: {ipwra:.6f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# teffects ipwra (wt82_71 i.sex i.race c.age##c.age i.education ///
#         c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#         i.exercise i.active c.wt71##c.wt71) ///
#     (qsmk i.sex i.race c.age##c.age i.education ///
#         c.smokeintensity##c.smokeintensity c.smokeyrs##c.smokeyrs ///
#         i.exercise i.active c.wt71##c.wt71)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(WeightIt)
# library(marginaleffects)
#
# w <- weightit(update(x, qsmk ~ .), data = nh, method = "glm", estimand = "ATE")
# ipwra <- lm_weightit(update(x, wt82_71 ~ qsmk * (.)), data = nh, weightit = w)
# print(avg_comparisons(ipwra, variables = "qsmk"), digits = 7)
# ```

# %% [markdown]
# ### sp.tmle and eltmle

# %%
lo, hi = y.min(), y.max()
unit = lambda v: np.clip((v - lo) / (hi - lo), 1e-5, 1 - 1e-5)      # onto the 0-1 scale
H = a / e - (1 - a) / (1 - e)
eps = logit_fit(H[:, None], unit(y), offset=log_odds(unit(np.where(a == 1, m1, m0))))[0]
tmle_hand = (hi - lo) * (expit(log_odds(unit(m1)) + eps / e) - expit(log_odds(unit(m0)) - eps / (1 - e))).mean()

same_models = sp.tmle(nh, y="wt82_71", treat="qsmk", covariates=["age"],
                      Q=np.column_stack([m0, m1]), g1W=e)
print(f"TMLE by hand                 : {tmle_hand:.6f}   epsilon {eps:.6f}")
print(f"sp.tmle, the same two models : {same_models.estimate:.6f}   SE {same_models.se:.6f}   "
      f"epsilon {same_models.model_info['epsilon']:.6f}")

raw = ["sex", "race", "age", "education", "smokeintensity", "smokeyrs", "exercise", "active", "wt71"]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    learned = sp.tmle(nh, y="wt82_71", treat="qsmk", covariates=raw)
print(f"sp.tmle, default super learner: {learned.estimate:.6f}   SE {learned.se:.6f}   "
      f"95% interval {learned.ci[0]:.3f} to {learned.ci[1]:.3f}")
print("estimated probabilities of quitting:",
      {k: round(v, 3) for k, v in learned.model_info["propensity_diagnostics"].items()
       if k in ("pscore_min", "pscore_max")})

# %% [markdown]
# *Stata:*
#
# ```stata
# use nhefs16, clear
# generate age2 = age^2
# generate wt71_2 = wt71^2
# generate si2 = smokeintensity^2
# generate sy2 = smokeyrs^2
# eltmle wt82_71 qsmk sex race age age2 education smokeintensity si2 ///
#     smokeyrs sy2 exercise active wt71 wt71_2, tmle
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(tmle)
#
# fit <- tmle(Y = y, A = a, W = model.matrix(x, nh)[, -1], Q = cbind(m0, m1), g1W = e)
# with(fit$estimates$ATE, c(estimate = psi, se = sqrt(var.psi), lower = CI[1], upper = CI[2]))
# ```

# %% [markdown]
# ### sp.super_learner

# %%
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.linear_model import LinearRegression

features = np.column_stack([a, X[:, 1:]])                # treatment and the 18 covariate columns
library = {"linear regression": LinearRegression(),
           "random forest": RandomForestRegressor(n_estimators=100, min_samples_leaf=5, random_state=0),
           "boosted trees": GradientBoostingRegressor(random_state=0)}
sl = sp.super_learner(features, y, library=list(library.values()), n_folds=5, random_state=16)
print(pd.DataFrame({"cross-validated squared error": sl.cv_risks_, "weight": sl.weights_},
                   index=list(library)).round(3).to_string())

# %%
# Figure: Six estimates of the effect of quitting smoking on weight change from the same 1,566 people, with 95 per cent intervals.
ra = sp.g_computation(nh, estimand="ATE", by_arm=True, se_method="analytic", **kw)
ipw = sp.ipw(nh, se_method="sandwich", **kw)
nhefs_rows = pd.DataFrame([
    ("regression (standardization)", ra.estimate, ra.se, MUTED),
    ("inverse probability weighting", ipw.estimate, ipw.se, MUTED),
    ("AIPW, parametric models", stacked.estimate, stacked.se, BLUE),
    ("AIPW, cross-fitted (default)", crossfit.estimate, crossfit.se, BLUE),
    ("TMLE, the same parametric models", same_models.estimate, same_models.se, PURPLE),
    ("TMLE, super learner (default)", learned.estimate, learned.se, PURPLE),
], columns=["estimator", "estimate", "se", "colour"]).set_index("estimator")

fig, ax = plt.subplots(figsize=(7, 3))
for i, (name, r) in enumerate(nhefs_rows.iloc[::-1].iterrows()):
    ax.plot([r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se], [i, i], color=r.colour, lw=2)
    ax.scatter(r.estimate, i, color=r.colour, s=42, zorder=3)
    ax.text(r.estimate, i + 0.26, f"{r.estimate:.2f}", ha="center", fontsize=8.5, color=r.colour)
ax.set_yticks(range(len(nhefs_rows)), nhefs_rows.index[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.5, len(nhefs_rows) - 0.3)
ax.set_xlabel("effect of quitting on weight change, kg")
fig.tight_layout()
plt.show()
print(nhefs_rows[["estimate", "se"]].round(4).to_string())

# %% [markdown]
# ## Asking the agent, and where agents go wrong: choosing the estimator after seeing the estimates

# %%
null = world(n=800, seed=2016, effect=0.0, steep=1.5)[["y", "a", "x"]]
null = null.assign(x2=null.x ** 2, x3=null.x ** 3)
specs = {"x": ["x"], "x, x²": ["x", "x2"], "x, x², x³": ["x", "x2", "x3"]}
found = []

def record(family, spec, detail, r):
    found.append({"family": family, "spec": spec, "detail": detail, "estimate": r.estimate, "se": r.se})

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    for spec, cv in specs.items():
        base = dict(y="y", treat="a", covariates=cv)
        for estimand in ["ATE", "ATT"]:
            record("regression", spec, estimand,
                   sp.g_computation(null, estimand=estimand, by_arm=True, se_method="analytic", **base))
            for trim in [0, 0.05, 0.1]:
                record("weighting", spec, f"{estimand}, clip {trim}",
                       sp.ipw(null, estimand=estimand, trim=trim, se_method="sandwich", **base))
                record("AIPW", spec, f"{estimand}, clip {trim}",
                       sp.aipw(null, estimand=estimand, trim=trim, cross_fit=False, **base))
            record("AIPW", spec, f"{estimand}, cross-fitted",
                   sp.aipw(null, estimand=estimand, **base))
            for k in [1, 3, 5]:
                record("matching", spec, f"{estimand}, {k} neighbours",
                       sp.match(null, method="nnmatch", estimand=estimand, n_matches=k, **base))
        record("TMLE", spec, "ATE, super learner", sp.tmle(null, **base))

found = pd.DataFrame(found)
found["z"] = found.estimate / found.se
print(f"{len(found)} estimates of an effect that is zero: from {found.estimate.min():.2f} to "
      f"{found.estimate.max():.2f}; {(found.z.abs() > 1.96).sum()} have p < 0.05")
print(found.groupby("family").agg(n=("estimate", "size"), lowest=("estimate", "min"),
                                  highest=("estimate", "max"),
                                  significant=("z", lambda z: (z.abs() > 1.96).sum())).round(2).to_string())

# %%
# Figure: Every estimate from the search, sorted, with 95 per cent intervals, on one simulated dataset in which the true effect is zero.
family_colour = {"regression": ORANGE, "weighting": GREEN, "matching": PURPLE, "AIPW": BLUE, "TMLE": INK}
ordered = found.sort_values("estimate").reset_index(drop=True)
named = ordered[(ordered.family == "AIPW") & (ordered.spec == "x, x², x³")
                & (ordered.detail == "ATE, clip 0")].iloc[0]

fig, ax = plt.subplots(figsize=(7.4, 3.3))
for i, r in ordered.iterrows():
    c = family_colour[r.family]
    ax.plot([i, i], [r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se], color=c, lw=1.3, alpha=0.75)
    ax.scatter(i, r.estimate, color=c, s=10, zorder=3)
ax.scatter(named.name, named.estimate, s=110, facecolor="none", edgecolor=INK, linewidth=1.4, zorder=4)
ax.axhline(0, color=INK, lw=1)
ax.set_ylim(-0.45, 1.3)
for j, (fam, c) in enumerate(family_colour.items()):
    ax.text(0.02 + 0.16 * j, 0.93, fam, color=c, fontsize=8.5, transform=ax.transAxes)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_xlabel(f"{len(ordered)} estimates, sorted")
ax.set_ylabel("estimate (truth is 0)")
fig.tight_layout()
plt.show()
print(f"named in advance: {named.estimate:.3f} (SE {named.se:.3f})")


# %% [markdown]
# ## Against the experimental benchmark: four estimators against the NSW experiment

# %%
def four_estimators(treated_rows, comparison_rows):
    d = pd.concat([treated_rows.assign(treat=1), comparison_rows.assign(treat=0)]).reset_index(drop=True)
    base = dict(y="re78", treat="treat", covariates=x_nsw, estimand="ATT")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        reg = sp.g_computation(d, by_arm=True, se_method="analytic", **base)
        wgt = sp.ipw(d, se_method="sandwich", **base)
        dr = sp.aipw(d, cross_fit=False, trim=0, **base)
        e_hat = dr.model_info["_pscore"]
        Z = np.column_stack([np.ones(len(d)), d[x_nsw].to_numpy(float)])
        t, earn = d.treat.to_numpy(), d.re78.to_numpy()
        fit = [Z @ np.linalg.lstsq(Z[t == k], earn[t == k], rcond=None)[0] for k in (0, 1)]
        tm = sp.tmle(d, Q=np.column_stack(fit), g1W=e_hat, **base)
    odds = e_hat / (1 - e_hat)
    att_hand = ((t * (earn - fit[0])).sum() - ((1 - t) * odds * (earn - fit[0])).sum()) / t.sum()
    w = odds[t == 0]
    info = {"AIPW by hand": att_hand, "effective comparison group": w.sum() ** 2 / (w ** 2).sum(),
            "weight on the top ten": np.sort(w)[-10:].sum() / w.sum(),
            "comparison rows with p < 0.001": (e_hat[t == 0] < 0.001).mean()}
    rows = [("regression", reg), ("weighting", wgt), ("AIPW", dr), ("TMLE", tm)]
    return pd.DataFrame([(k, r.estimate, r.se) for k, r in rows], columns=["estimator", "estimate", "se"]), info

nsw_rows, nsw_info = [], {}
for comparison_name, comparison in [("PSID", psid), ("CPS", cps)]:
    for who, treated_rows in [("trained", trained), ("randomized controls", controls)]:
        table, info = four_estimators(treated_rows, comparison)
        nsw_rows.append(table.assign(comparison=comparison_name, treated=who))
        nsw_info[(comparison_name, who)] = info
nsw_table = pd.concat(nsw_rows, ignore_index=True)
print(nsw_table.pivot(index=["comparison", "estimator"], columns="treated", values=["estimate", "se"])
      .round(0).to_string())
print()
print(pd.DataFrame(nsw_info).T.loc[[("PSID", "trained"), ("CPS", "trained")]].round(3).to_string())

# %%
# Figure: Four estimators of the effect of NSW training on the trained, with survey respondents as the comparison group and 95 per cent intervals.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.9), sharey=True)
est_colour = {"regression": ORANGE, "weighting": GREEN, "AIPW": BLUE, "TMLE": PURPLE}
for ax, who, target in [(axes[0], "trained", benchmark), (axes[1], "randomized controls", 0.0)]:
    part = nsw_table[nsw_table.treated == who].reset_index(drop=True)
    if who == "trained":
        ax.axvspan(benchmark - 1.96 * benchmark_se, benchmark + 1.96 * benchmark_se, color=BLUE, alpha=0.10, lw=0)
    ax.axvline(target, color=INK, lw=1)
    for i, r in part.iterrows():
        yy = len(part) - 1 - i + (0.5 if r.comparison == "PSID" else 0)
        ax.plot([r.estimate - 1.96 * r.se, r.estimate + 1.96 * r.se], [yy, yy], color=est_colour[r.estimator], lw=1.8)
        ax.scatter(r.estimate, yy, color=est_colour[r.estimator], s=36, zorder=3)
    ax.set_yticks([len(part) - 1 - i + (0.5 if c == "PSID" else 0) for i, c in enumerate(part.comparison)],
                  part.comparison + ": " + part.estimator)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.spines["left"].set_visible(False)
    ax.set_xlim(-3000, 4200)
    ax.set_xlabel("dollars of 1978 earnings")
    ax.set_title("the trained men" if who == "trained" else "placebo: the randomized controls",
                 fontsize=9.5, color=INK, loc="left")
axes[0].text(benchmark + 100, 8.05, "experiment", color=INK, fontsize=8.5)
axes[1].text(100, 8.05, "zero", color=INK, fontsize=8.5)
axes[0].set_ylim(-0.6, 8.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# risky = sp.ipw(pd.concat([trained, psid]), y="re78", treat="treat", covariates=x_nsw, estimand="ATT")
# print(f"{risky.estimate:.1f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use nsw16, clear
# teffects ipwra (re78 age educ black hisp married nodegree re74 re75) ///
#     (treat age educ black hisp married nodegree re74 re75), atet
# ```

# %% [markdown]
# *R:*
#
# ```r
# nsw <- as.data.frame(read_dta("nsw16.dta"))
# score_fit <- glm(treat ~ age + educ + black + hisp + married + nodegree + re74 + re75,
#                  data = nsw, family = binomial)
# sum(fitted(score_fit) < 1e-8)
# ```

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: eight people, four pairs of models
#
# Eight people are of two kinds. Within a kind, treatment was assigned by a
# coin: with probability 0.5 for kind X and 0.25 for kind Z.
#
# | person | kind | treated | outcome |
# |-------:|------|--------:|--------:|
# | 1      | X    |       1 |       6 |
# | 2      | X    |       1 |       8 |
# | 3      | X    |       0 |       3 |
# | 4      | X    |       0 |       5 |
# | 5      | Z    |       1 |      10 |
# | 6      | Z    |       0 |       4 |
# | 7      | Z    |       0 |       6 |
# | 8      | Z    |       0 |       8 |
#
# The right outcome model predicts the mean of each cell: 7 and 4 for kind
# X with and without treatment, 10 and 6 for kind Z. A wrong outcome model
# ignores the kind and predicts 8 with treatment and 5 without for
# everyone. The right treatment model gives 0.5 and 0.25. A wrong one gives
# 0.5 to everyone.
#
# \(a\) What is the effect in each kind, and the average effect over the
# eight? (b) Compute the AIPW estimate with the right outcome model and the
# wrong treatment model. You should not need to compute a single weight:
# why? (c) Compute it with the wrong outcome model and the right treatment
# model. (d) Compute it with both wrong.

# %% [markdown]
# ### What does double robustness promise?
#
# For each analysis, say whether the AIPW estimate is consistent for the
# average effect, and why.
#
# \(a\) A randomized experiment with a known probability of treatment of
# 0.3. The outcome model is a straight line in a covariate whose true
# relation to the outcome is strongly curved.
#
# \(b\) An observational study. Both models are flexible and fit well. A
# cause of treatment and outcome was not measured.
#
# \(c\) An observational study. The treatment model leaves out a
# confounder, and the outcome model includes it with the right shape.
#
# \(d\) An observational study. Both models are logistic or linear in the
# same eight covariates, and both miss the same curvature in one of them.
#
# \(e\) An observational study. Regression alone gives 2.1, weighting alone
# gives 2.0 and AIPW gives 2.1. The analyst concludes that both models are
# right.

# %% [markdown]
# ### Compute: is the bias a product?
#
# The chapter says that if each model is off by a tenth, regression and
# weighting are off by about a tenth and AIPW by about a hundredth. Use
# `limits` to compute the large-sample bias of the three estimators when
# both models are the same share of the way to wrong, for shares of 0.05,
# 0.1, 0.2, 0.4 and 0.8. (a) When the share doubles, what happens to each
# bias? (b) Divide the AIPW bias by the square of the share. Is it
# constant? (c) At what point does AIPW stop being much better than
# regression?

# %%
both_off = pd.DataFrame([{"share": share, **limits(share, share)} for share in [0.05, 0.1, 0.2, 0.4, 0.8]])
both_off = both_off.set_index("share")
both_off["AIPW / share squared"] = both_off.AIPW / both_off.index ** 2
both_off["AIPW / regression"] = both_off.AIPW / both_off.regression
both_off.round(4)


# %% [markdown]
# ### Compute: take one model away
#
# In the simulated world we could make a model wrong on purpose. With NHEFS
# we do not know the right model, but we can make one as wrong as possible
# by removing its covariates. From the by-hand arrays `y`, `a`, `m1`, `m0`
# and `e`, compute the AIPW estimate four times: with both models as
# fitted; with the outcome model replaced by the mean of each arm; with the
# treatment model replaced by the overall share of quitters; and with both
# replaced. Before running it, predict two of the four numbers exactly from
# results already printed in this chapter and in [Section](https://brycewang-stanford.github.io/statspai-book/chapters/14-outcome-regression.html#sec-outcome-regression).

# %%
def aipw_from(q1, q0, p):
    return (q1 - q0 + a * (y - q1) / p - (1 - a) * (y - q0) / (1 - p)).mean()

flat1, flat0 = np.full(n, y[a == 1].mean()), np.full(n, y[a == 0].mean())     # no outcome model
flat_e = np.full(n, a.mean())                                                 # no treatment model
pd.DataFrame({"treatment model: logit on the covariates": [aipw_from(m1, m0, e), aipw_from(flat1, flat0, e)],
              "treatment model: none": [aipw_from(m1, m0, flat_e), aipw_from(flat1, flat0, flat_e)]},
             index=["outcome model: regression on the covariates", "outcome model: none"]).round(4)

# %% [markdown]
# ### Simulation: TMLE from a bad start and a good one
#
# In the binary world of the chapter, `tmle_by_hand` was started from an
# outcome model with no covariate, with probabilities clipped at 0.025 and
# 0.975, on one sample. Repeat it on 300 samples of 2,000, drawing the
# seeds from your own generator. Record the plug-in estimate, AIPW and TMLE
# for four configurations: no covariate in the outcome model with the
# probabilities clipped at 0.1, at 0.025 and at 0.01; and the correct
# outcome model, with `x`, clipped at 0.025. The true risk difference is
# 0.0625. (a) Is the estimator doubly robust in practice when the outcome
# model is this bad? (b) What does clipping do? (c) What does the
# correction cost when the outcome model is right?

# %%
starts = {"no covariate, clipped at 0.1": ((), 0.1), "no covariate, clipped at 0.025": ((), 0.025),
          "no covariate, clipped at 0.01": ((), 0.01), "with x, clipped at 0.025": (("x",), 0.025)}
rng_start = np.random.default_rng(1605)
tmle_runs = []
for sample_seed in rng_start.integers(0, 2 ** 31, 300):
    d_bin = binary_world(n=2000, seed=int(sample_seed))
    for name, (outcome_covariates, bound) in starts.items():
        r = tmle_by_hand(d_bin, outcome_covariates, bound=bound)
        tmle_runs.append({"configuration": name, "plug-in": r["plug-in before"],
                          "AIPW": r["plug-in before"] + r["correction before"], "TMLE": r["TMLE"]})
tmle_runs = pd.DataFrame(tmle_runs).groupby("configuration", sort=False)
pd.concat({"mean": tmle_runs.mean(), "sd": tmle_runs.std()}, axis=1).round(4)


# %% [markdown]
# ### Simulation: the interval when overlap is poor
#
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html#fig-dr-overlap) showed the standard deviation of AIPW rising as overlap
# gets worse, with both models correct. The standard error an analyst
# reports comes from the scores of the one sample in hand. Does it keep up?
# For `steep` equal to 1, 2 and 3, draw 500 samples of 1,000 from `world`,
# fit both models correctly, and compute the AIPW estimate and its standard
# error from the scores. Compare the standard deviation of the 500
# estimates with the average and the median reported standard error, and
# compute how often the 95 per cent interval contains the true effect of
# 1.

# %%
def aipw_with_se(d):
    aa, yy = d.a.to_numpy(), d.y.to_numpy()
    Z = np.column_stack([np.ones(len(d)), d.x, d.s])                 # both models have the right shape
    q1 = Z @ np.linalg.lstsq(Z[aa == 1], yy[aa == 1], rcond=None)[0]
    q0 = Z @ np.linalg.lstsq(Z[aa == 0], yy[aa == 0], rcond=None)[0]
    p = expit(Z @ logit_fit(Z, aa))
    scores = q1 - q0 + aa * (yy - q1) / p - (1 - aa) * (yy - q0) / (1 - p)
    return scores.mean(), scores.std(ddof=1) / np.sqrt(len(d))

rng_cover = np.random.default_rng(1606)
cover = []
for steep in [1, 2, 3]:
    r = pd.DataFrame([aipw_with_se(world(seed=int(sample_seed), steep=steep))
                      for sample_seed in rng_cover.integers(0, 2 ** 31, 500)], columns=["estimate", "se"])
    cover.append({"steep": steep, "mean estimate": r.estimate.mean(), "sd of the estimates": r.estimate.std(),
                  "average reported SE": r.se.mean(), "median reported SE": r.se.median(),
                  "coverage of the 95% interval": ((r.estimate - 1).abs() <= 1.96 * r.se).mean()})
pd.DataFrame(cover).set_index("steep").round(3)

# %% [markdown]
# ### Compute: when regression and weighting agree
#
# The chapter recommends reporting regression alone and weighting alone
# beside the doubly robust estimate, because "when they disagree, at least
# one model is wrong". The search of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/16-doubly-robust.html#fig-dr-search) holds the material for
# testing how much that diagnostic sees. From `found`, tabulate the ATE
# estimates of regression, weighting and AIPW without clipping, for each of
# the three specifications. The true effect is zero. (a) In which
# specification do regression and weighting agree most closely? (b) Is
# that the specification with the best estimates? (c) What does the
# comparison tell an analyst who does not know the truth?

# %%
unclipped = found[found.detail.isin(["ATE", "ATE, clip 0"])]
agree = unclipped.pivot(index="spec", columns="family", values="estimate")[["regression", "weighting", "AIPW"]]
agree["regression minus weighting"] = agree.regression - agree.weighting
agree["SE of AIPW"] = unclipped[unclipped.family == "AIPW"].set_index("spec").se
agree.round(3)

# %% [markdown]
# ### Agent: review a report
#
# You ask a coding agent for "a doubly robust estimate of the effect of
# quitting smoking on weight change in NHEFS". It returns this.
#
# > I ran five estimators on the nine baseline covariates with squares:
# > regression (3.44), inverse probability weighting (3.44), AIPW, and TMLE
# > with parametric models (3.37) and with a super learner (3.39). I report
# > AIPW with `sp.aipw` at its default settings: quitting raises weight
# > gain by 3.55 kg (SE 0.52, 95% CI 2.54 to 4.56). AIPW is doubly robust,
# > so this estimate is valid even if the models are misspecified and is
# > protected against residual confounding. For the same reason I did not
# > run overlap or balance diagnostics. All estimators agree closely, which
# > confirms the result.
#
# Find five problems. Then write the instruction you would have given at
# the start to prevent them.

# %%
print(f"sp.aipw at its defaults: {crossfit.estimate:.2f} (SE {crossfit.se:.2f}); cross-fitted: "
      f"{crossfit.model_info['cross_fit']}, seed {crossfit.model_info['seed']}")
print(f"the same call with 20 other seeds: {seeds.min():.3f} to {seeds.max():.3f}; "
      f"{(seeds < crossfit.estimate).sum()} of 20 are below the reported estimate")
print(f"without cross-fitting: {classical.estimate:.2f} (SE {stacked.se:.2f})")
print(f"probabilities clipped: {crossfit.model_info['n_propensity_clipped']}; "
      f"fitted probabilities of quitting from {e.min():.2f} to {e.max():.2f}")
