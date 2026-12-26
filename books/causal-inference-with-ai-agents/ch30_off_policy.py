# %% [markdown]
# # Chapter 30. Off-Policy Evaluation
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Off-Policy Evaluation](https://brycewang-stanford.github.io/statspai-book/chapters/30-off-policy.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/30-off-policy.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np
# import pandas as pd
# import statspai as sp
#
# log = pd.DataFrame({"new":    [1, 1, 1, 1, 0, 0, 0, 0, 0, 0],
#                     "coupon": [1, 0, 0, 0, 1, 1, 1, 0, 0, 0],
#                     "prob":   [.25, .75, .75, .75, .5, .5, .5, .5, .5, .5],
#                     "reward": [10, 4, 4, 4, 6, 6, 6, 7, 7, 7]})
# rule = log.new                                       # a coupon if new
# agrees = log.coupon == rule
# old = np.eye(2)[log.coupon] * log[["prob"]].values   # logged probabilities
# fit = sp.ope.ips(log.coupon.values, log.reward.values, old, np.eye(2)[rule])
# print(f"plain mean of the agreeing rows {log.reward[agrees].mean():.2f}")
# print(f"IPS {fit.value:.2f}, mean weight {(agrees / log.prob).mean():.2f}")
# ```

# %%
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
# ## The question: how would a new targeting rule have performed?

# %% [markdown]
# ### A shop and its log

# %%
ACTIONS = ["nothing", "coupon", "delivery"]

def mean_reward(new, score):
    """Expected profit under each action, one column per action. Known only because we simulate."""
    nothing = 4 + 6 * score
    coupon = nothing + 4 - 8 * score + 2 * new
    delivery = nothing + np.where(new == 1, -2.0, 4 * np.exp(-((score - 0.65) / 0.18) ** 2) - 0.6)
    return np.column_stack([nothing, coupon, delivery])

def old_system(new, score):
    """The logging policy: the probability of each action, one column per action."""
    p_delivery = np.where(new == 1, 0.0, 0.10)
    p_coupon = np.where(new == 1, 0.15, 0.10) + 0.7 * score
    return np.column_stack([1 - p_coupon - p_delivery, p_coupon, p_delivery])

def rule_a(new, score):
    """The proposed rule: an action (0, 1 or 2) for every customer."""
    returning = np.where(score < 0.45, 1, np.where(score < 0.85, 2, 0))
    return np.where(new == 1, np.where(score < 0.7, 1, 0), returning)

def as_policy(action):
    """A deterministic rule written as probabilities: 1 for its action, 0 for the others."""
    return np.eye(3)[action]

def visits(n, rng, policy=old_system):
    """n customers, each offered an action drawn from the policy's probabilities."""
    new, score = rng.binomial(1, 0.4, n), rng.uniform(0, 1, n)
    distance, hour = rng.exponential(8, n).round(1), rng.integers(8, 23, n)
    probs = policy(new, score)
    action = (rng.uniform(size=n)[:, None] > probs.cumsum(axis=1)[:, :2]).sum(axis=1)
    reward = mean_reward(new, score)[np.arange(n), action] + rng.normal(0, 4, n)
    return pd.DataFrame({"new": new, "score": score, "distance": distance, "hour": hour,
                         "action": action, "prob": probs[np.arange(n), action],
                         "reward": reward.round(2)})

logs = visits(20_000, np.random.default_rng(30))
logs.head(6).round(3)

# %%
# Figure: Expected profit from a visit under each of the three actions, by engagement score, for returning and for new customers.
grid = np.linspace(0, 1, 201)
colours = {0: ORANGE, 1: BLUE, 2: GREEN}
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.6), sharey=True)
for ax, new, title in zip(axes, (0, 1), ("returning customers", "new customers")):
    curves = mean_reward(np.full(grid.size, new), grid)
    for k in range(3):
        ax.plot(grid, curves[:, k], color=colours[k], lw=2.2)
    chosen = rule_a(np.full(grid.size, new), grid)
    for k in range(3):
        ax.fill_between(grid, 0.1, 0.9, where=chosen == k, color=colours[k], alpha=0.75, lw=0)
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.set_xlabel("engagement score")
    ax.set_ylim(0, 13)
axes[0].set_ylabel("expected profit, dollars")
axes[0].text(0.02, 4.9, "nothing", color=ORANGE, fontsize=9, rotation=27)
axes[0].text(0.03, 8.4, "coupon", color=BLUE, fontsize=9)
axes[0].text(0.55, 11.6, "free delivery", color=GREEN, fontsize=9)
axes[1].text(0.6, 4.4, "free delivery", color=GREEN, fontsize=9, rotation=27)
axes[1].text(0.3, 1.4, "rule A's action", color=INK, fontsize=8.5)
fig.tight_layout()
plt.show()

# %%
population = visits(2_000_000, np.random.default_rng(0))

def true_value(policy):
    """Average expected reward if the policy decided for everyone. Needs the simulation's truth."""
    probs = policy(population.new.to_numpy(), population.score.to_numpy())
    return float((probs * mean_reward(population.new.to_numpy(), population.score.to_numpy())).sum(axis=1).mean())

policy_a = lambda new, score: as_policy(rule_a(new, score))
V_OLD, V_A = true_value(old_system), true_value(policy_a)
print(f"true value of the old system: {V_OLD:.2f}    of rule A: {V_A:.2f}    "
      f"mean reward in the log: {logs.reward.mean():.2f}")

# %% [markdown]
# ### The comparison that looks natural

# %%
new, score = logs.new.to_numpy(), logs.score.to_numpy()
a, r = logs.action.to_numpy(), logs.reward.to_numpy()
agrees = a == rule_a(new, score)
print(f"rows where the logged action is rule A's: {agrees.sum():,} of {len(logs):,} ({agrees.mean():.1%})")
print(f"their mean reward: {r[agrees].mean():.2f} (SE {r[agrees].std(ddof=1) / np.sqrt(agrees.sum()):.2f})     "
      f"true value of rule A: {V_A:.2f}")


# %% [markdown]
# ## The target trial: an A/B test of the new policy against the old

# %% [markdown]
# ## What replaces randomization: logged assignment probabilities and overlap

# %%
# Figure: The probability with which the old system took the action each rule prescribes, by engagement score.
def rule_b(new, score):
    return np.where(score < 0.45, 1, np.where(score < 0.85, 2, 0))

policy_b = lambda new, score: as_policy(rule_b(new, score))
V_B = true_value(policy_b)

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), sharey=True)
for ax, rule, title in zip(axes, (rule_a, rule_b), ("rule A", "rule B")):
    for is_new, colour in ((0, INK), (1, PURPLE)):
        group = np.full(grid.size, is_new)
        p = old_system(group, grid)[np.arange(grid.size), rule(group, grid)]
        ax.plot(grid, np.where(p > 0, p, np.nan), color=colour, lw=2)
        ax.plot(grid, np.where(p == 0, 0.0, np.nan), color=ORANGE, lw=5, solid_capstyle="butt")
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.set_xlabel("engagement score")
    ax.set_ylim(-0.02, 0.7)
axes[0].set_ylabel("logging probability of the rule's action")
axes[0].text(0.02, 0.34, "returning", color=INK, fontsize=9)
axes[0].text(0.3, 0.52, "new", color=PURPLE, fontsize=9)
axes[1].text(0.65, 0.045, "never offered", color=ORANGE, fontsize=9, ha="center")
fig.tight_layout()
plt.show()


# %%
def support_table(d, policy, logging=old_system, floor=0.05):
    """Overlap diagnostics for a target policy on a log with logged probabilities."""
    new, score, a = d.new.to_numpy(), d.score.to_numpy(), d.action.to_numpy()
    target, p0 = policy(new, score), logging(new, score)
    w = target[np.arange(len(d)), a] / d.prob.to_numpy()
    return {"target decisions the log never made": (target * (p0 == 0)).sum(axis=1).mean(),
            f"target decisions with logging probability under {floor}": (target * (p0 < floor)).sum(axis=1).mean(),
            "mean weight": w.mean(), "largest weight": w.max(),
            "effective sample size": w.sum() ** 2 / (w ** 2).sum()}

pd.DataFrame({"rule A": support_table(logs, policy_a), "rule B": support_table(logs, policy_b)}).round(3)

# %% [markdown]
# ## Doing it by hand: inverse propensity scoring on logged data

# %% [markdown]
# ### Ten logged decisions

# %%
ten = pd.DataFrame({
    "new":    [1, 1, 1, 1, 0, 0, 0, 0, 0, 0],
    "coupon": [1, 0, 0, 0, 1, 1, 1, 0, 0, 0],
    "prob":   [0.25, 0.75, 0.75, 0.75, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5],
    "reward": [10, 4, 4, 4, 6, 6, 6, 7, 7, 7],
}, index=pd.RangeIndex(1, 11, name="customer"))
ten["rule"] = ten.new                                  # the new rule: coupon if new
ten["agrees"] = (ten.coupon == ten.rule).astype(int)
ten["weight"] = ten.agrees / ten.prob
ten["weight x reward"] = ten.weight * ten.reward
ten.T

# %%
print(f"mean reward of the agreeing rows:  {ten.reward[ten.agrees == 1].mean():.2f}")
print(f"sum of weight x reward, over ten:  {ten['weight x reward'].sum() / 10:.2f}")
print(f"sum of the weights:                {ten.weight.sum():.0f}")

# %% [markdown]
# ### The estimator

# %%
n = len(logs)
pi_a = as_policy(rule_a(new, score))                    # (n, 3): rule A as probabilities
w = pi_a[np.arange(n), a] / logs.prob.to_numpy()        # 1 / prob where the row agrees, else 0
ips_terms = w * r
print(f"IPS: {ips_terms.mean():.3f}  (SE {ips_terms.std(ddof=1) / np.sqrt(n):.3f})     truth {V_A:.3f}")
print(f"weights: mean {w.mean():.3f}, largest {w.max():.1f}, {np.mean(w > 0):.1%} of rows positive")

# %%
# Figure: Engagement scores of all customers in the log, of the rows whose logged action agrees with rule A, and of the agreeing rows counted by their weights.
bins = np.linspace(0, 1, 11)
share = lambda x, weights=None: np.histogram(x, bins=bins, weights=weights)[0] / (len(x) if weights is None else weights.sum())
fig, ax = plt.subplots(figsize=(7, 3))
ax.stairs(share(score), bins, color=INK, lw=1.4, ls=":")
ax.stairs(share(score[agrees]), bins, color=ORANGE, lw=2)
ax.stairs(share(score[agrees], w[agrees]), bins, color=BLUE, lw=2)
ax.text(0.33, 0.158, "agreeing rows", color=ORANGE, fontsize=9, ha="center")
ax.text(0.99, 0.12, "agreeing rows, weighted", color=BLUE, fontsize=9, ha="right")
ax.text(0.99, 0.088, "all customers", color=INK, fontsize=9, ha="right")
ax.set_ylim(0, 0.18)
ax.set_xlabel("engagement score")
ax.set_ylabel("share of rows")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Self-normalized weights and the effective sample size

# %%
snips = (w * r).sum() / w.sum()
snips_se = (w * (r - snips)).std(ddof=1) / w.mean() / np.sqrt(n)
ess = w.sum() ** 2 / (w ** 2).sum()
print(f"SNIPS: {snips:.3f}  (SE {snips_se:.3f})")
print(f"effective sample size: {ess:,.0f} of {n:,} rows ({ess / n:.1%})")


# %% [markdown]
# ### The direct method

# %%
def features_linear(X):
    return np.column_stack([np.ones(len(X)), X])

def features_flexible(X):
    is_new, s = X[:, 0], X[:, 1]
    basis = np.column_stack([np.ones(len(X)), s, s ** 2, s ** 3]
                            + [np.clip(s - knot, 0, None) ** 3 for knot in (0.2, 0.4, 0.6, 0.8)])
    return np.column_stack([basis, basis[:, :2] * is_new[:, None]])

def fit_reward_model(X, action, reward, features):
    """Least squares within each action. Returns reward_model(X, a), the form sp.ope expects."""
    coef = np.array([np.linalg.lstsq(features(X[action == k]), reward[action == k], rcond=None)[0]
                     for k in range(3)])
    def reward_model(X_new, action_new):
        F = features(X_new)
        return F @ coef[action_new] if np.ndim(action_new) == 0 else (F * coef[np.asarray(action_new)]).sum(axis=1)
    return reward_model

def predictions(reward_model, X):
    """Predicted reward of every action for every row: an (n, 3) array."""
    return np.column_stack([reward_model(X, k) for k in range(3)])

FEATURES = {"linear": features_linear, "flexible": features_flexible}
X = logs[["new", "score"]].to_numpy(float)
models = {name: fit_reward_model(X, a, r, f) for name, f in FEATURES.items()}
q = {name: predictions(m, X) for name, m in models.items()}
for name in models:
    print(f"direct method, {name} reward model: {(pi_a * q[name]).sum(axis=1).mean():.3f}     truth {V_A:.3f}")


# %% [markdown]
# ### Doubly robust: the model, corrected by weighted residuals

# %%
def by_hand(target, action, reward, prob, q=None, clip=None):
    """Per-row terms of IPS, SNIPS and, given predictions q (n, 3), DM and DR. Each estimate is a mean."""
    rows = np.arange(len(action))
    w = target[rows, action] / prob
    if clip is not None:
        w = np.minimum(w, clip)
    snips = (w * reward).sum() / w.sum()
    terms = {"IPS": w * reward, "SNIPS": snips + w * (reward - snips) / w.mean()}
    if q is not None:
        terms["DM"] = (target * q).sum(axis=1)
        terms["DR"] = terms["DM"] + w * (reward - q[rows, action])
    return terms

def summarize(terms):
    return pd.DataFrame({k: {"value": t.mean(), "se": t.std(ddof=1) / np.sqrt(len(t))}
                         for k, t in terms.items()}).T

hand = pd.concat({name: summarize(by_hand(pi_a, a, r, logs.prob.to_numpy(), q[name]))
                  for name in models}).drop([("flexible", "IPS"), ("flexible", "SNIPS")])
hand.round(3)

# %% [markdown]
# ### Four estimators, three hundred logs

# %%
ALPHAS = np.round(np.linspace(0, 1, 11), 1)
kept = ["IPS", "SNIPS", "DM", "DR"]

def one_log(seed, policy=old_system, n=20_000, fit=("linear", "flexible")):
    """A fresh log as arrays: both policies as probabilities, actions, rewards, logged probabilities, predictions."""
    d = visits(n, np.random.default_rng(seed), policy)
    is_new, s, act, rew = d.new.to_numpy(), d.score.to_numpy(), d.action.to_numpy(), d.reward.to_numpy()
    Xd = np.column_stack([is_new, s]).astype(float)
    preds = {name: predictions(fit_reward_model(Xd, act, rew, FEATURES[name]), Xd) for name in fit}
    return policy(is_new, s), as_policy(rule_a(is_new, s)), act, rew, d.prob.to_numpy(), preds

records = []
for b in range(300):
    p0, pa, act, rew, prob, preds = one_log(1000 + b)
    for alpha in ALPHAS:
        for name in ("linear", "flexible") if alpha == 1 else ("linear",):
            terms = by_hand((1 - alpha) * p0 + alpha * pa, act, rew, prob, preds[name])
            w_alpha = (1 - alpha) + alpha * pa[np.arange(len(act)), act] / prob
            for k in kept:
                records.append((b, alpha, name, k, terms[k].mean(), terms[k].std(ddof=1) / np.sqrt(len(act)),
                                w_alpha.sum() ** 2 / (w_alpha ** 2).sum()))
sims = pd.DataFrame(records, columns=["log", "alpha", "model", "estimator", "value", "se", "ess"])

at_a = sims[sims.alpha == 1].copy()
at_a["label"] = np.where(at_a.estimator.isin(["IPS", "SNIPS"]), at_a.estimator, at_a.estimator + ", " + at_a.model)
at_a = at_a[~(at_a.estimator.isin(["IPS", "SNIPS"]) & (at_a.model == "flexible"))]
at_a["covered"] = (at_a.value - V_A).abs() < 1.96 * at_a.se
order = ["DM, linear", "DM, flexible", "IPS", "SNIPS", "DR, linear", "DR, flexible"]
table = at_a.groupby("label").agg(bias=("value", lambda v: v.mean() - V_A), sd=("value", "std"),
                                  mean_reported_se=("se", "mean"), coverage=("covered", "mean")).loc[order]
table.round(3)

# %%
# Figure: Estimates of the value of rule A from 300 simulated logs of 20,000 rows, for six estimators.
fig, axes = plt.subplots(len(order), 1, figsize=(7, 4.2), sharex=True)
edges = np.linspace(8.5, 9.5, 61)
for ax, label in zip(axes, order):
    colour = ORANGE if label.startswith("DM") else BLUE
    ax.hist(at_a.value[at_a.label == label], bins=edges, color=colour, alpha=0.8, edgecolor="white", linewidth=0.4)
    ax.axvline(V_A, color=INK, lw=1.2)
    ax.text(8.5, ax.get_ylim()[1] * 0.55, label, color=colour, fontsize=9)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
axes[0].text(V_A + 0.01, axes[0].get_ylim()[1] * 0.75, "truth", color=INK, fontsize=8.5)
axes[-1].set_xlabel("estimated value of rule A, dollars per visit")
fig.tight_layout(h_pad=0.2)
plt.show()


# %%
def model_error_logs(n_logs=200, n_rows=20_000):
    """IPS, and DM and DR with the true reward model, on fresh logs; errors against the truth."""
    rs_rng = np.random.default_rng(30001)
    out, resid = [], []
    for _ in range(n_logs):
        d = visits(n_rows, rs_rng)
        is_new, s, act, rew = d.new.to_numpy(), d.score.to_numpy(), d.action.to_numpy(), d.reward.to_numpy()
        rows, mu, pa = np.arange(n_rows), mean_reward(is_new, s), as_policy(rule_a(is_new, s))
        wt = pa[rows, act] / d.prob.to_numpy()
        ips, dm0 = (wt * rew).mean(), (pa * mu).sum(axis=1).mean()
        dr0 = dm0 + (wt * (rew - mu[rows, act])).mean()
        lam = 0.3                                       # check the identity on one setting
        dr_lam = ((1 - lam) * (pa * mu).sum(axis=1) + wt * (rew - (1 - lam) * mu[rows, act])).mean()
        assert abs(dr_lam - (lam * ips + (1 - lam) * dr0)) < 1e-9
        out.append((ips - V_A, dm0 - V_A, dr0 - V_A))
        agree = wt > 0
        resid.append(np.column_stack([rew[agree] - mu[rows, act][agree], mu[rows, act][agree]]))
    return np.array(out), np.vstack(resid)

rs_err, rs_resid = model_error_logs()
rs_lambdas = np.round(np.linspace(0, 1, 21), 2)

# %% [markdown]
# ### The price of distance

# %%
mx = sims[sims.model == "linear"]
mx_truth = {alpha: (1 - alpha) * V_OLD + alpha * V_A for alpha in ALPHAS}

# %% [markdown]
# ## In StatsPAI, Stata and R: sp.ope; weighted means in Stata and R

# %% [markdown]
# ### The four estimators

# %%
pi_0 = old_system(new, score)                    # (n, 3): the logging policy
shared = dict(actions=a, rewards=r, pi_b=pi_0, pi_e=pi_a)
fits = {
    "IPS": sp.ope.evaluate("IPS", **shared),
    "SNIPS": sp.ope.evaluate("SNIPS", **shared),
    "DM": sp.ope.evaluate("DM", X=X, pi_e=pi_a, reward_model=models["linear"]),
    "DR": sp.ope.evaluate("DR", X=X, reward_model=models["linear"], **shared),
}
print(fits["DR"].summary())
print("IPS diagnostics:", {k: round(v, 1) for k, v in fits["IPS"].diagnostics.items()})
pd.DataFrame({"sp.ope": {k: f.value for k, f in fits.items()}, "se": {k: f.se for k, f in fits.items()},
              "by hand": hand.loc["linear"].value, "se by hand": hand.loc["linear"].se}).round(4)

# %% [markdown]
# *Stata:*
#
# ```stata
# use logs30, clear
# generate byte rule_a = cond(new, cond(score < 0.7, 1, 0), ///
#     cond(score < 0.45, 1, cond(score < 0.85, 2, 0)))
# generate double w = (action == rule_a) / prob
# generate double w_reward = w * reward
# mean w_reward
# mean reward [pweight = w]
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
#
# logs <- as.data.frame(read_dta("logs30.dta"))
# rule_a <- with(logs, ifelse(new == 1, ifelse(score < 0.7, 1, 0),
#                             ifelse(score < 0.45, 1, ifelse(score < 0.85, 2, 0))))
# w <- (logs$action == rule_a) / logs$prob
# n <- nrow(logs)
#
# ips <- mean(w * logs$reward)
# snips <- weighted.mean(logs$reward, w)
# rbind(IPS = c(value = ips, se = sd(w * logs$reward) / sqrt(n)),
#       SNIPS = c(snips, sqrt(sum(w^2 * (logs$reward - snips)^2)) / sum(w)))
# ```

# %%
logged_only = np.zeros_like(pi_0)
logged_only[np.arange(n), a] = logs.prob             # one probability per row, as most logs have it
print(f"IPS from the logged column alone:      {sp.ope.ips(a, r, logged_only, pi_a).value:.4f}")
other = sp.ips(X, a, r, pi_a, logs.prob.to_numpy())
print(f"sp.ips(X, A, R, pi_target, pi_behavior): {other.value:.4f}  (SE {other.se:.4f})")
print(f"its weight diagnostics: mean {other.diagnostics['weight_mean']:.3f}, "
      f"largest {other.diagnostics['weight_max']:.1f}")

# %% [markdown]
# ### A rule outside the support

# %%
pi_b_rule = as_policy(rule_b(new, score))

def four_estimates(target, reward_model, actions=a, rewards=r, logging=pi_0, contexts=X, **kw):
    both = dict(actions=actions, rewards=rewards, pi_b=logging, pi_e=target)
    out = {"DM": sp.ope.evaluate("DM", X=contexts, pi_e=target, reward_model=reward_model),
           "IPS": sp.ope.evaluate("IPS", **both, **kw), "SNIPS": sp.ope.evaluate("SNIPS", **both, **kw),
           "DR": sp.ope.evaluate("DR", X=contexts, reward_model=reward_model, **both, **kw)}
    return pd.DataFrame({k: {"value": f.value, "se": f.se} for k, f in out.items()}).T

est_a, est_b = four_estimates(pi_a, models["flexible"]), four_estimates(pi_b_rule, models["flexible"])
outside = pd.concat({"rule A": est_a, "rule B": est_b}, axis=1)
outside.loc["truth"] = [V_A, np.nan, V_B, np.nan]
outside.round(3)

# %%
# Figure: Estimates and reported 95 per cent intervals for rule A, which stays inside the support of the log, and rule B, which does not.
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.8), sharey=True, sharex=True)
names = ["DR", "SNIPS", "IPS", "DM"]
for ax, est, truth, title in zip(axes, (est_a, est_b), (V_A, V_B), ("rule A", "rule B")):
    ax.axvline(truth, color=INK, lw=1.2)
    for y, k in enumerate(names):
        ax.errorbar(est.value[k], y, xerr=1.96 * est.se[k], fmt="o", color=ORANGE if k == "DM" else BLUE,
                    capsize=3, ms=5, lw=1.4)
    ax.set_title(title, fontsize=10, color=INK, loc="left")
    ax.text(truth - 0.04, 3.55, "truth", color=INK, fontsize=8.5, ha="right")
    ax.set_yticks(range(4))
    ax.set_yticklabels(names)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.set_ylim(-0.5, 3.9)
    ax.set_xlabel("estimated value, dollars per visit")
fig.tight_layout()
plt.show()

# %%
hole = (new == 1) & (score >= 0.45) & (score < 0.85)
p_hole = hole.mean()
supported = sp.ope.ips(a, r, pi_0, pi_b_rule)
print(f"share of customers in the hole: {p_hole:.3f}")
print(f"value of rule B's supported decisions, the rest counted as zero: {supported.value:.2f} (SE {supported.se:.2f})")
print(f"mean reward the hole would need for rule B to match rule A's {fits['DR'].value:.2f}: "
      f"{(fits['DR'].value - supported.value) / p_hole:.1f} dollars")
pop_hole = (population.new == 1) & (population.score >= 0.45) & (population.score < 0.85)
print(f"what free delivery earns there in truth: "
      f"{mean_reward(population.new[pop_hole].to_numpy(), population.score[pop_hole].to_numpy())[:, 2].mean():.1f} dollars")


# %% [markdown]
# ### Large weights and clipping

# %%
def main_rule(new, score):
    return np.where(score > 0.5, 1, 0)

def explore(eps):
    """The later system: the main rule, and with probability eps a uniformly random action."""
    return lambda new, score: (1 - eps) * as_policy(main_rule(new, score)) + eps / 3

quiet = visits(20_000, np.random.default_rng(31), explore(0.02))
new_q, score_q = quiet.new.to_numpy(), quiet.score.to_numpy()
a_q, r_q = quiet.action.to_numpy(), quiet.reward.to_numpy()
X_q, pi_0q, pi_aq = quiet[["new", "score"]].to_numpy(float), explore(0.02)(new_q, score_q), as_policy(rule_a(new_q, score_q))
pd.Series(support_table(quiet, policy_a, logging=explore(0.02))).round(3).to_frame("rule A on the later log")

# %%
model_q = fit_reward_model(X_q, a_q, r_q, features_linear)
one = pd.concat({cap: four_estimates(pi_aq, model_q, a_q, r_q, pi_0q, X_q, clip=cap).drop("DM")
                 for cap in (1.0, 10.0, 50.0, None)}).unstack()
one.index = ["1", "10", "50", "no cap"]
one.rename_axis(index="weights capped at").round(2)

# %%
# Figure: The value of rule A estimated from 100 simulated logs of the later system, by the cap on the weights: the mean of the 100 estimates, with a band of one stand...
thresholds = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 75, 100, 150])
clip_rows = []
for b in range(100):
    p0, pa, act, rew, prob, preds = one_log(3000 + b, explore(0.02), fit=("linear",))
    for cap in thresholds:
        terms = by_hand(pa, act, rew, prob, preds["linear"], clip=cap)
        clip_rows += [(cap, k, terms[k].mean(), abs(terms[k].mean() - V_A) < 1.96 * terms[k].std(ddof=1) / np.sqrt(len(act)))
                      for k in ("IPS", "SNIPS", "DR")]
clip_sims = pd.DataFrame(clip_rows, columns=["cap", "estimator", "value", "covered"])
clip_table = clip_sims.groupby(["estimator", "cap"]).agg(mean=("value", "mean"), sd=("value", "std"),
                                                         coverage=("covered", "mean"))
clip_table.insert(2, "rmse", np.sqrt((clip_table["mean"] - V_A) ** 2 + clip_table["sd"] ** 2))

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), gridspec_kw={"width_ratios": [1, 1.5]})
for ax, shown in zip(axes, (["IPS"], ["SNIPS", "DR"])):
    for k in shown:
        est, colour = clip_table.loc[k], PURPLE if k == "SNIPS" else BLUE
        ax.fill_between(thresholds, est["mean"] - est["sd"], est["mean"] + est["sd"], color=colour, alpha=0.18, lw=0)
        ax.plot(thresholds, est["mean"], "o-", color=colour, lw=1.8, ms=3.5)
    ax.axhline(V_A, color=INK, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_xticks([1, 3, 10, 30, 150])
    ax.set_xticklabels([1, 3, 10, 30, 150])
    ax.set_xlabel("cap on the weights")
axes[0].set_ylabel("estimated value of rule A")
axes[0].text(1.1, 2.6, "IPS", color=BLUE, fontsize=9)
axes[1].set_ylim(8, 10)
axes[1].text(1.1, clip_table.loc[("SNIPS", 1), "mean"] + 0.1, "SNIPS", color=PURPLE, fontsize=9)
axes[1].text(1.1, clip_table.loc[("DR", 1), "mean"] - 0.17, "doubly robust", color=BLUE, fontsize=9)
fig.tight_layout()
plt.show()
clip_table.loc[(["SNIPS", "DR"], [1, 5, 10, 20, 50, 150]), :].round(2)

# %% [markdown]
# ### From evaluating a rule to choosing one

# %%
resid = (r - q["flexible"][np.arange(n), a]) / logs.prob.to_numpy()
gamma = q["flexible"] + as_policy(a) * resid[:, None]              # (n, 3) doubly robust scores
print(f"mean score of rule A's actions: {gamma[np.arange(n), rule_a(new, score)].mean():.4f}   "
      f"sp.ope DR, flexible model: {est_a.value['DR']:.4f}")

gain = gamma[:, 1] - gamma[:, 0]                                   # coupon against nothing
pop_new, pop_score = population.new.to_numpy(), population.score.to_numpy()
pop_gain = mean_reward(pop_new, pop_score)[:, 1] - mean_reward(pop_new, pop_score)[:, 0]
pd.DataFrame({c: {"sp.policy_value": sp.policy_value(gain, (score < c).astype(int)),
                  "true gain over no offers": (pop_gain * (pop_score < c)).mean()}
              for c in (0.3, 0.45, 0.6, 0.75, 1.0)}).rename_axis(columns="coupon if score below").round(3)

# %%
pick_rng = np.random.default_rng(7)
candidates = pick_rng.binomial(1, 0.5, size=(200, n))               # 200 rules: coupon for an arbitrary half
select = pick_rng.permutation(n) < n // 2                           # the half of the log used for choosing
true_gain = 0.5 * pop_gain.mean()

on_select = np.array([sp.policy_value(gain[select], c[select]) for c in candidates])
best = int(on_select.argmax())
on_other = sp.policy_value(gain[~select], candidates[best][~select])
print(f"true gain of every candidate: {true_gain:.3f}")
print(f"best of 200 on the half that chose it: {on_select[best]:.3f}     the same rule on the other half: {on_other:.3f}")

repeat = []
for seed in range(200):
    g = np.random.default_rng(100 + seed)
    cand, sel = g.binomial(1, 0.5, size=(200, n)), g.permutation(n) < n // 2
    est = cand[:, sel] @ gain[sel] / sel.sum()
    repeat.append((est.max(), cand[est.argmax()][~sel] @ gain[~sel] / (~sel).sum()))
repeat = np.array(repeat)
print(f"over 200 repeats: winner on the choosing half {repeat[:, 0].mean():.3f}, "
      f"on the other half {repeat[:, 1].mean():.3f}")

# %%
# Figure: Estimated gains of 200 candidate rules that all have the same true gain, scored on half of the log.
fig, ax = plt.subplots(figsize=(7, 2.8))
ax.hist(on_select, bins=30, color=MUTED, alpha=0.45, edgecolor="white", linewidth=0.5)
top = ax.get_ylim()[1]
ax.axvline(true_gain, color=INK, lw=1.2)
ax.text(true_gain - 0.005, top * 0.95, "true gain of\nevery rule", color=INK, fontsize=8.5, ha="right", va="top")
ax.plot(on_select[best], top * 0.12, "v", color=ORANGE, ms=9)
ax.text(on_select[best], top * 0.2, "the winner, on the\nhalf that chose it", color=ORANGE, fontsize=8.5, ha="center")
ax.plot(on_other, top * 0.42, "v", color=BLUE, ms=9)
ax.text(on_other, top * 0.5, "the winner, on\nthe other half", color=BLUE, fontsize=8.5, ha="center")
ax.set_xlabel("estimated gain over no offers, dollars per visit")
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_ylim(0, top * 1.05)
fig.tight_layout()
plt.show()

# %%
tree_vars = ["score", "distance", "hour"]
returning = new == 0
grow, hold = returning & select, returning & ~select
model_grow = fit_reward_model(X[grow], a[grow], r[grow], features_flexible)       # fitted on the choosing half only
q_grow = np.column_stack([model_grow(X[grow], k) for k in range(3)])
gamma_grow = q_grow + as_policy(a[grow]) * ((r[grow] - q_grow[np.arange(grow.sum()), a[grow]]) / logs.prob[grow].to_numpy())[:, None]

tree = sp.policy_tree(logs[grow], y="reward", treat="action", covariates=tree_vars, max_depth=2,
                      scores=gamma_grow, search="greedy", split_step=10, random_state=30)
print(tree["rules"])

tree_rule = lambda d: tree["tree"].predict(d[tree_vars].to_numpy(float)).astype(int)
held = sp.ope.doubly_robust(X[hold], a[hold], r[hold], pi_0[hold], as_policy(tree_rule(logs[hold])), model_grow)
pop_ret = population[population.new == 0]
ret_rewards = mean_reward(pop_ret.new.to_numpy(), pop_ret.score.to_numpy())
print(f"value among returning customers: in sample {tree['value_policy_in_sample']:.2f}, "
      f"cross-fitted {tree['value_policy']:.2f} (SE {tree['value_policy_se']:.2f}), "
      f"held-out half {held.value:.2f} (SE {held.se:.2f})")
print(f"true value of the learned rule {ret_rewards[np.arange(len(pop_ret)), tree_rule(pop_ret)].mean():.2f}, "
      f"of rule A {ret_rewards[np.arange(len(pop_ret)), rule_a(pop_ret.new.to_numpy(), pop_ret.score.to_numpy())].mean():.2f}, "
      f"of the best possible rule {ret_rewards.max(axis=1).mean():.2f}")

# %% [markdown]
# ## Asking the agent, and where agents go wrong: evaluating a policy outside the support of the logs

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    unexamined = sp.ips(X_q, a_q, r_q, pi_aq)            # no logging probabilities passed
print(unexamined.summary())
print(f"warnings raised: {len(caught)}     mean reward in this log: {r_q.mean():.2f}     truth for rule A: {V_A:.2f}")

# %%
print("in the unexamined result:", {k: round(float(v), 2) for k, v in unexamined.diagnostics.items()
                                    if k in ("ess", "weight_max", "weight_mean")})
honest = four_estimates(pi_aq, fit_reward_model(X_q, a_q, r_q, features_linear), a_q, r_q, pi_0q, X_q)
honest["low"], honest["high"] = honest.value - 1.96 * honest.se, honest.value + 1.96 * honest.se
support_q = support_table(quiet, policy_a, logging=explore(0.02))
print(f"agreeing rows: {(a_q == rule_a(new_q, score_q)).mean():.1%}     largest weight: {support_q['largest weight']:.0f}     "
      f"effective sample size: {support_q['effective sample size']:.0f} of {len(quiet):,}")
gain_q = by_hand(pi_aq, a_q, r_q, quiet.prob.to_numpy())["SNIPS"] - r_q
print(f"SNIPS gain over the logging system: {gain_q.mean():.2f}, 95% interval "
      f"{gain_q.mean() - 1.96 * gain_q.std(ddof=1) / np.sqrt(len(gain_q)):.2f} to "
      f"{gain_q.mean() + 1.96 * gain_q.std(ddof=1) / np.sqrt(len(gain_q)):.2f}     truth {V_A - true_value(explore(0.02)):.2f}")
honest.loc[["IPS", "SNIPS", "DR"]].round(2)

# %%
EPS = [0.0, 0.01, 0.02, 0.05, 0.1, 0.3, 1.0]
ex_rows = []
for eps in EPS:
    for b in range(100):
        p0, pa, act, rew, prob, preds = one_log(5000 + b, explore(eps), fit=("linear",))
        full = by_hand(pa, act, rew, prob, preds["linear"])
        wd = pa[np.arange(len(act)), act] / prob
        row = {"eps": eps, "ess": wd.sum() ** 2 / (wd ** 2).sum(),
               "capped": by_hand(pa, act, rew, prob, clip=50)["IPS"].mean()}
        for k in ("IPS", "SNIPS", "DR"):
            row[k] = full[k].mean()
            row[k + "_hit"] = abs(full[k].mean() - V_A) < 1.96 * full[k].std(ddof=1) / np.sqrt(len(act))
        ex_rows.append(row)
ex = pd.DataFrame(ex_rows)

# %% [markdown]
# ## Against the experimental benchmark: logs from a randomized policy, where the A/B answer is known

# %%
ab = pd.concat([visits(10_000, np.random.default_rng(40), policy_a).assign(arm=1),
                visits(10_000, np.random.default_rng(41), old_system).assign(arm=0)], ignore_index=True)
ab_test = sp.ttest(ab, "reward", by="arm", unequal=True, reverse=True)
print(f"A/B test: rule A minus old system = {ab_test.estimate:.3f} (SE {ab_test.se:.3f}),  "
      f"95% interval {ab_test.ci[0]:.2f} to {ab_test.ci[1]:.2f}        truth {V_A - V_OLD:.3f}")

# %%
terms_a = by_hand(pi_a, a, r, logs.prob.to_numpy(), q["flexible"])
terms_lin = by_hand(pi_a, a, r, logs.prob.to_numpy(), q["linear"])
contrasts = {"IPS": terms_a["IPS"] - r, "SNIPS": terms_a["SNIPS"] - r, "DR": terms_a["DR"] - r,
             "DM, linear model": terms_lin["DM"] - r}
bench = summarize(contrasts)
bench.loc["A/B test, 10,000 per arm"] = [ab_test.estimate, ab_test.se]
bench["low"], bench["high"] = bench.value - 1.96 * bench.se, bench.value + 1.96 * bench.se
bench.round(3)

# %%
# Figure: The gain of rule A over the old system: the A/B test on 20,000 new customers and four off-policy estimates from the 20,000 logged rows, with 95 per cent inte...
fig, ax = plt.subplots(figsize=(7, 2.8))
shown = ["DM, linear model", "IPS", "SNIPS", "DR", "A/B test, 10,000 per arm"]
ax.axvline(V_A - V_OLD, color=INK, lw=1.2)
for y, k in enumerate(shown):
    colour = INK if k.startswith("A/B") else ORANGE if k.startswith("DM") else BLUE
    ax.errorbar(bench.value[k], y, xerr=1.96 * bench.se[k], fmt="o", color=colour, capsize=3, ms=5, lw=1.4)
ax.text(V_A - V_OLD + 0.01, len(shown) - 0.45, "true gain", color=INK, fontsize=8.5)
ax.set_yticks(range(len(shown)))
ax.set_yticklabels(shown)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.set_ylim(-0.5, len(shown) - 0.2)
ax.set_xlabel("rule A minus the old system, dollars per visit")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### How many logged rows is one A/B row worth?

# %%
var_ab = ab.reward[ab.arm == 1].var()
worth = {}
for name, logging, seed in [("old system", old_system, 50), ("later system, 2% random", explore(0.02), 51),
                            ("uniformly random", explore(1.0), 52)]:
    p0, pa, act, rew, prob, preds = one_log(seed, logging, n=200_000, fit=("flexible",))
    terms = by_hand(pa, act, rew, prob, preds["flexible"])
    worth[name] = {k: terms[k].var() / var_ab for k in ("IPS", "SNIPS", "DR")}
    worth[name]["share of rows that agree with rule A"] = pa[np.arange(len(act)), act].mean()
pd.DataFrame(worth).T.round(2)

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: another rule on the ten rows
#
# Go back to the ten logged decisions of the table in the section on doing it
# by hand. The rule to evaluate is now "a coupon for everyone".
#
# \(a\) Compute the true value of the rule, the weights, the IPS estimate and
# the SNIPS estimate. (b) Suppose the log had come out differently: customer 1
# did not get the coupon, and spent 4 like the other new customers, with a
# logged probability of 0.75. Recompute the sum of the weights, IPS and SNIPS.
# What does each estimator now assume about the four new customers? (c) Has
# overlap failed in (b)? How often does a log of these ten customers come out
# with no new customer holding a coupon?

# %% [markdown]
# ### Which condition fails?
#
# The chapter gave three conditions: the logging probabilities are known,
# overlap holds, and the world stays the same. For each case say which
# condition fails, if any, and what that does to an IPS estimate of the target
# policy's value.
#
# (a) The system logged its probabilities. Account managers could replace its
# offer with a coupon for customers they knew personally. The log records the
# offer the customer received and the probability the system had computed.
#
# (b) The old system offered a coupon with probability 0.02 in every context.
# The target policy is a coupon for everyone.
#
# (c) The old system sent a coupon exactly when the score was above 0.5. The
# target policy sends one exactly when the score is above 0.4.
#
# (d) The target policy never offers free delivery to new customers. The old
# system never did either.
#
# (e) The log covers the four weeks before Christmas. The rule will run from
# February.
#
# (f) The old system was a bandit: each day it raised the probability of the
# actions that had earned most so far, and it logged the probability it used
# for every decision.

# %% [markdown]
# ### Compute: three policies that ignore the context
#
# The chapter says that a fixed treatment is the special case of a policy that
# ignores $x$. Evaluate the three fixed policies "nothing for everyone",
# "a coupon for everyone" and "free delivery for everyone" on `logs`. For each
# report the share of its decisions the log never made and the mean weight
# from `support_table`, the IPS, SNIPS and doubly robust estimates from
# `by_hand` with the flexible reward model, and the true value. (a) Estimate
# the value of "a coupon for everyone" minus "nothing for everyone" with a
# standard error. Under what name did this quantity appear in Part IV?
# (b) One row is wrong. Say how each of the three estimators fails in it.
# (c) Which narrower question can the log answer about that policy? Answer
# it.

# %%
logged_prob = logs.prob.to_numpy()
always = lambda k: (lambda new, score: as_policy(np.full(len(new), k)))

fixed_terms, fixed_rows = {}, {}
for k, name in enumerate(ACTIONS):
    fixed_terms[k] = by_hand(always(k)(new, score), a, r, logged_prob, q["flexible"])
    support = support_table(logs, always(k))
    fixed_rows[f"{name} for everyone"] = {
        "never logged": support["target decisions the log never made"], "mean weight": support["mean weight"],
        **{est: fixed_terms[k][est].mean() for est in ("IPS", "SNIPS", "DR")}, "truth": true_value(always(k))}
print(pd.DataFrame(fixed_rows).T.round(2).to_string())

coupon_effect = fixed_terms[1]["DR"] - fixed_terms[0]["DR"]
print(f"\ncoupon minus nothing, doubly robust: {coupon_effect.mean():.2f} "
      f"(SE {coupon_effect.std(ddof=1) / np.sqrt(n):.2f}); truth {true_value(always(1)) - true_value(always(0)):.2f}")

back = new == 0                                         # returning customers only
delivery_back = summarize(by_hand(as_policy(np.full(back.sum(), 2)), a[back], r[back], logged_prob[back],
                                  q["flexible"][back])).loc[["IPS", "SNIPS", "DR"]]
pop_back = population[population.new == 0]
print(f"\nfree delivery for every returning customer; truth "
      f"{mean_reward(pop_back.new.to_numpy(), pop_back.score.to_numpy())[:, 2].mean():.2f}")
print(delivery_back.round(2).to_string())

# %% [markdown]
# ### Compute: find the hole from the log alone
#
# The first two rows of the support table need the old system as a function.
# Often an analyst has only the log. [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/30-off-policy.html#fig-ope-repair) suggests a check that
# needs nothing else: counted by their weights, the agreeing rows should look
# like all customers on every context variable. Compute the weighted means of
# `new`, `score`, `distance` and `hour` among the rows that agree with rule A
# and among those that agree with rule B, beside the plain means over all
# rows, and the mean weight. (a) What does the comparison show for each rule?
# (b) For rule B, tabulate the share of the total weight in the four cells
# made by `new` and by whether the score lies between 0.45 and 0.85, beside
# the share of customers in each cell. (c) Suppose the variable that defines
# the hole had not been logged. Which part of this check would still work?

# %%
context = ["new", "score", "distance", "hour"]

def weighted_context(rule):
    w_rule = (a == rule(new, score)) / logs.prob.to_numpy()
    return {**{c: np.average(logs[c], weights=w_rule) for c in context}, "mean weight": w_rule.mean()}

print(pd.DataFrame({"all customers": {**logs[context].mean(), "mean weight": 1.0},
                    "rule A, weighted": weighted_context(rule_a),
                    "rule B, weighted": weighted_context(rule_b)}).T.round(3).to_string())

w_b = (a == rule_b(new, score)) / logs.prob.to_numpy()
cell = pd.DataFrame({"customer": np.where(new == 1, "new", "returning"),
                     "score": np.where((score >= 0.45) & (score < 0.85), "0.45 to 0.85", "outside"), "w": w_b})
print()
print(pd.DataFrame({"share of customers": cell.groupby(["customer", "score"]).size() / n,
                    "share of weight": cell.groupby(["customer", "score"]).w.sum() / w_b.sum()}).round(3).to_string())

# %% [markdown]
# ### Compute: an interval for the direct method
#
# The chapter says twice that a direct-method interval needs a bootstrap that
# refits the reward model, and does not run one. Run it for rule A: resample
# the 20,000 rows of `logs` with replacement 200 times, refit the reward model
# on each resample, and recompute the direct method, once with the linear
# features and once with the flexible ones. Compare the bootstrap standard
# error with the reported one in `hand` and with the standard deviation over
# 300 logs in `table`. Does the bootstrap interval contain the true value for
# each model? What has the bootstrap repaired, and what has it left alone?

# %%
rng_dm = np.random.default_rng(3041)

def direct_method(rows, features):
    """Refit the reward model on the given rows and average its predictions for rule A's actions."""
    model = fit_reward_model(X[rows], a[rows], r[rows], features)
    return (pi_a[rows] * predictions(model, X[rows])).sum(axis=1).mean()

dm_boot = {}
for name, features in FEATURES.items():
    draws = [direct_method(rng_dm.integers(0, n, n), features) for _ in range(200)]
    value, se_boot = hand.loc[(name, "DM"), "value"], np.std(draws, ddof=1)
    dm_boot[name] = {"estimate": value, "reported se": hand.loc[(name, "DM"), "se"], "bootstrap se": se_boot,
                     "sd over 300 logs": table.loc[f"DM, {name}", "sd"],
                     "low": value - 1.96 * se_boot, "high": value + 1.96 * se_boot}
print(f"true value of rule A: {V_A:.3f}")
pd.DataFrame(dm_boot).T.round(3)

# %% [markdown]
# ### Simulation: probabilities that were logged and not used
#
# A shop has 50,000 visits. One customer in five is a regular known to the
# staff, which the system does not record. The reward is $5 + 3 \times
# \text{regular} + 1 \times \text{coupon}$ plus noise with standard deviation
# 2, so a coupon is worth 1 dollar to everyone and "a coupon for everyone"
# beats "nothing for everyone" by exactly 1. The system sends a coupon with
# probability 0.3 and logs 0.3. Simulate three logs. In the first the system's
# offer stands. In the second the staff hand every regular a coupon whatever
# the system drew. In the third the staff do the same and the shop holds the
# total number of coupons at 30 per cent of visits by sending them to only
# 12.5 per cent of the other customers. In all three the log says 0.3.
#
# For both fixed policies compute the mean weight, IPS and SNIPS in each log.
# (a) Which logs give the right answer? (b) Which check exposes the second
# log, and why does it miss the third? (c) What would expose the third?

# %%
rng_reg = np.random.default_rng(3042)
visits_reg = 50_000
regular = rng_reg.binomial(1, 0.2, visits_reg)

def staff_log(p_regular, p_other):
    """One log. The coupon really has these probabilities; the logged probability is 0.3 for everyone."""
    coupon = rng_reg.binomial(1, np.where(regular == 1, p_regular, p_other))
    reward = 5 + 3 * regular + coupon + rng_reg.normal(0, 2, visits_reg)
    out = {}
    for k, policy in ((1, "coupon for everyone"), (0, "nothing for everyone")):
        w_log = (coupon == k) / (0.3 if k == 1 else 0.7)
        out[policy] = {"mean weight": w_log.mean(), "IPS": (w_log * reward).mean(),
                       "SNIPS": (w_log * reward).sum() / w_log.sum(), "truth": 5.6 + k}
    return pd.DataFrame(out).T

pd.concat({"the system's offer stands": staff_log(0.3, 0.3),
           "regulars always get a coupon": staff_log(1.0, 0.3),
           "the same, coupons held at 30%": staff_log(1.0, 0.125)}).round(2)

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the first log, `logs`, with the description of its
# columns and a list of twelve candidate rules, and ask which rule the shop
# should adopt. It returns this.
#
# > I scored the twelve candidate rules with `sp.snips(X, A, R, pi_target)`.
# > Rule B is the best: 9.05 dollars a visit (SE 0.08), against 6.97 for the
# > current system. The effective sample size is 2,869 rows and the largest
# > weight is 10.4, so the weights are well behaved. The direct method
# > confirms the result with a tighter interval: 9.22 (SE 0.009). I recommend
# > adopting rule B.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.

# %%
with warnings.catch_warnings(record=True) as raised:
    warnings.simplefilter("always")
    reported = sp.snips(X, a, r, pi_b_rule)                       # no logging probabilities passed
    unreported = sp.ips(X, a, r, pi_b_rule)
print(f"sp.snips: {reported.value:.2f} (SE {reported.se:.2f}); warnings raised: {len(raised)}")
print("its diagnostics:", {k: round(float(v), 2) for k, v in reported.diagnostics.items()
                           if k in ("ess", "weight_max", "weight_mean")})
print(f"sp.ips, the same call: {unreported.value:.2f}")
print(f"with the logged probabilities: SNIPS {est_b.value['SNIPS']:.2f}, IPS {est_b.value['IPS']:.2f}, "
      f"direct method {est_b.value['DM']:.2f} (SE {est_b.se['DM']:.3f})")
print(f"mean reward in the log: {r.mean():.2f}     truth: rule B {V_B:.2f}, rule A {V_A:.2f}")
