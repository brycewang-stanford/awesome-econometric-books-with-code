# %% [markdown]
# # Chapter 12. Confounding, Selection Bias and Measurement Bias
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Confounding, Selection Bias and Measurement Bias](https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/12-bias.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# graph = sp.dag("""ability -> course; ability -> earnings; age -> earnings;
#     voucher -> course; course -> earnings; course -> hours;
#     hours -> earnings; grit -> hours; grit -> earnings;
#     trust -> course; trust -> registered; health -> registered;
#     health -> earnings; earnings -> car""",
#     latent=["grit", "trust", "health"])          # not in the file
# print("adjust for:", graph.adjustment_sets("course", "earnings"))
# for column, why in graph.bad_controls("course", "earnings").items():
#     print(f"leave out {column}:", "; ".join(w.split(" — ")[0] for w in why))
# ```

# %%
import textwrap
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy.stats import norm
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})


def ols(y, *columns):
    """Least-squares coefficients of y on a constant and the columns."""
    X = np.column_stack([np.ones(len(y)), *columns])
    return np.linalg.lstsq(X, y, rcond=None)[0]


def draw_dag(ax, nodes, edges, hidden=(), boxed=(), title=None):
    """A small causal graph. nodes: name -> (x, y). edges: (tail, head) or
    (tail, head, colour) or (tail, head, colour, curvature). Dashed nodes
    are unobserved. Square orange nodes are conditioned on."""
    patches = {}
    for name, (x, y) in nodes.items():
        dashed, square = name in hidden, name in boxed
        text = ax.text(
            x, y, name, ha="center", va="center", fontsize=9.5, zorder=2,
            color=MUTED if dashed else INK,
            bbox=dict(boxstyle="square,pad=0.4" if square else "round,pad=0.4",
                      facecolor="#fde6d8" if square else "white",
                      edgecolor=ORANGE if square else (MUTED if dashed else INK),
                      linestyle="--" if dashed else "-",
                      linewidth=1.6 if square else 1))
        patches[name] = text.get_bbox_patch()
    for tail, head, *style in edges:
        colour = style[0] if style else INK
        bend = style[1] if len(style) > 1 else 0
        ax.annotate("", xy=nodes[head], xytext=nodes[tail], zorder=3,
                    arrowprops=dict(arrowstyle="-|>", color=colour,
                                    lw=1.1 if colour == INK else 1.8,
                                    mutation_scale=12, shrinkA=2, shrinkB=2,
                                    patchA=patches[tail], patchB=patches[head],
                                    connectionstyle=f"arc3,rad={bend}"))
    if title:
        ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.axis("off")


# %% [markdown]
# ## Three ways to differ from an experiment

# %%
rng = np.random.default_rng(12)
n = 200_000
drive = rng.normal(size=n)
luck = rng.normal(0, 2, n)


def earnings(course):
    return 20 + 2.0 * course + 3.0 * drive + luck


def gap(y, d, keep=None):
    """Difference in mean y between d = 1 and d = 0, among the rows kept."""
    keep = np.ones(len(y), dtype=bool) if keep is None else keep
    return y[keep & (d == 1)].mean() - y[keep & (d == 0)].mean()


coin = rng.binomial(1, 0.5, n)                               # randomized
chose = (0.8 * drive + rng.normal(size=n) > 0).astype(int)   # self-selected
on_payroll = 0.5 * coin + drive + rng.normal(size=n) > 0     # who is in the file
reported = np.where(rng.random(n) < 0.15, 1 - coin, coin)    # 15% misreport

three = pd.Series({
    "the experiment": gap(earnings(coin), coin),
    "workers choose the course": gap(earnings(chose), chose),
    "randomized, but only workers on a payroll are in the file":
        gap(earnings(coin), coin, on_payroll),
    "randomized, but the course is self-reported with error":
        gap(earnings(coin), reported),
}, name="difference in means")
three.round(2).to_frame()

# %%
# Figure: The three structures of bias.
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.7))
draw_dag(axes[0], {"course": (0, 0), "earnings": (2, 0), "drive": (1, 1)},
         [("course", "earnings"), ("drive", "course", ORANGE),
          ("drive", "earnings", ORANGE)],
         hidden=["drive"], title="Confounding")
draw_dag(axes[1], {"course": (0, 0), "earnings": (2, 0), "drive": (2, 1),
                   "on payroll": (0.6, 1)},
         [("course", "earnings"), ("course", "on payroll", ORANGE),
          ("drive", "on payroll", ORANGE), ("drive", "earnings", ORANGE)],
         hidden=["drive"], boxed=["on payroll"], title="Selection")
draw_dag(axes[2], {"course": (0, 0), "earnings": (2, 0),
                   "reported\ncourse": (0.3, 1), "error": (1.7, 1)},
         [("course", "earnings"), ("course", "reported\ncourse"),
          ("error", "reported\ncourse")],
         hidden=["error"], title="Measurement")
for ax in axes:
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylim(-0.4, 1.4)
fig.tight_layout()
plt.show()


# %% [markdown]
# ## Confounding: open backdoor paths

# %% [markdown]
# ### Two hundred workers

# %% [markdown]
# ### Bias is the product of two arrows

# %%
def confounded_gap(a, b, rng, n=100_000):
    """Difference in means when drive -> course has strength a and
    drive -> earnings has strength b. The true effect is 2."""
    u = rng.normal(size=n)
    d = (a * u + rng.normal(size=n) > 0).astype(int)
    y = 20 + 2.0 * d + b * u + rng.normal(0, 2, n)
    return gap(y, d)


rng_c = np.random.default_rng(1201)
strengths = np.array([0, 0.25, 0.5, 1, 2, 4])
bias = pd.DataFrame(
    {b: [confounded_gap(a, b, rng_c) - 2.0 for a in strengths] for b in (0, 1, 3)},
    index=pd.Index(strengths, name="drive -> course"))
bias.columns.name = "drive -> earnings"
bias.round(2)

# %%
# Figure: Bias in the difference in means as the two arrows out of the confounder get stronger.
grid = np.linspace(0, 4, 200)
fig, ax = plt.subplots(figsize=(7, 3.2))
for b, colour in ((0, MUTED), (1, ORANGE), (3, BLUE)):
    ax.plot(grid, b * 2 * norm.pdf(0) / 0.5 * grid / np.sqrt(1 + grid ** 2),
            color=colour, lw=1.8)
    ax.scatter(strengths, bias[b], color=colour, s=28, zorder=3)
    ax.text(4.08, bias[b].iloc[-1], f"drive → earnings = {b}", color=colour,
            va="center", fontsize=9)
ax.set_xlim(-0.1, 5.6)
ax.set_xticks(range(5))
ax.set_xlabel("strength of drive → course")
ax.set_ylabel("bias, $000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Several paths, one adjustment set

# %%
print(sp.dag_examples())

example = sp.dag_example("bad_control_earnings")
print(sorted(example.edges), "| latent:", example.latent_nodes)

college = sp.dag("B -> PE; B -> D; PE -> D; PE -> I; I -> D; I -> Y; D -> Y",
                 latent=["B"])
for path in college.path_status("D", "Y"):
    print(f"{path['type']:9s} {path['arrows']:24s} open: {path['open']}")
print("adjustment sets:", college.adjustment_sets("D", "Y"))

# %%
# Figure: The college graph under two adjustments.
where = {"B": (0, 2), "PE": (1.2, 1), "I": (2.4, 1), "D": (0.6, 0), "Y": (3, 0)}
arrows = [("B", "PE"), ("B", "D"), ("PE", "D"), ("PE", "I"), ("I", "D"),
          ("I", "Y"), ("D", "Y")]

fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0))
for ax, adjusted in zip(axes, ("PE", "I")):
    still_open = {(p["path"][i], p["path"][i + 1])
                  for p in college.path_status("D", "Y", {adjusted})
                  if p["open"] and p["type"] == "backdoor"
                  for i in range(len(p["path"]) - 1)}
    draw_dag(ax, where,
             [(a, b, ORANGE) if (a, b) in still_open or (b, a) in still_open
              else (a, b) for a, b in arrows],
             hidden=["B"], boxed=[adjusted], title=f"Adjusting for {adjusted}")
    ax.set_xlim(-0.4, 3.4)
    ax.set_ylim(-0.4, 2.4)
fig.tight_layout()
plt.show()

# %%
rng_e = np.random.default_rng(1203)
m = 50_000
B = rng_e.normal(size=m)
PE = 0.8 * B + rng_e.normal(size=m)
I = 0.7 * PE + rng_e.normal(size=m)
D = (0.5 * B + 0.5 * PE + 0.5 * I + rng_e.normal(size=m) > 0).astype(int)
Y = 1.0 * D + 1.0 * I + rng_e.normal(size=m)
score14 = 0.6 * I + rng_e.normal(size=m)          # a test taken at age 14
grads = pd.DataFrame({"B": B, "PE": PE, "I": I, "D": D, "Y": Y,
                      "score14": score14})

fits = {f: sp.regress(f, grads, robust="hc2")
        for f in ("Y ~ D", "Y ~ D + PE", "Y ~ D + I", "Y ~ D + I + PE")}
pd.DataFrame({"coefficient on D": {f: r.params["D"] for f, r in fits.items()},
              "std. error": {f: r.std_errors["D"] for f, r in fits.items()}}).round(3)

# %% [markdown]
# ### A detector for an open path: the negative control outcome

# %%
checks = {}
for label, covariates in (("nothing", None), ("PE", ["PE"]), ("I", ["I"])):
    nc = sp.negative_control_outcome(grads, nco="score14", treat="D",
                                     covariates=covariates)
    checks[f"adjusting for {label}"] = {"effect of college on the age-14 score":
                                        nc.estimate, "lower": nc.ci[0],
                                        "upper": nc.ci[1]}
pd.DataFrame(checks).T.round(3)

# %% [markdown]
# ## Selection bias is collider bias

# %% [markdown]
# ### Two coins

# %%
collider_graph = sp.dag_example("collider")
print("edges:", sorted(collider_graph.edges))
print("X and Y independent:", collider_graph.d_separated("X", "Y"))
print("X and Y independent given M:", collider_graph.d_separated("X", "Y", {"M"}))

# %% [markdown]
# ### Selecting on a sum

# %%
rng_s = np.random.default_rng(1202)
applicants = pd.DataFrame({"test": rng_s.normal(size=5000),
                           "interview": rng_s.normal(size=5000)})
applicants["admitted"] = applicants.test + applicants.interview > 1
admitted = applicants[applicants.admitted]

print(f"admitted: {applicants.admitted.mean():.1%}")
print(f"correlation among all applicants: {applicants.test.corr(applicants.interview):+.3f}")
print(f"correlation among the admitted  : {admitted.test.corr(admitted.interview):+.3f}")
print(f"correlation among the rejected  : "
      f"{applicants[~applicants.admitted].test.corr(applicants[~applicants.admitted].interview):+.3f}")

# %%
# Figure: Test and interview scores of 5,000 applicants.
fig, ax = plt.subplots(figsize=(5.4, 4.0))
rejected = applicants[~applicants.admitted]
ax.scatter(rejected.test, rejected.interview, s=4, color="#c9ced6", alpha=0.6)
ax.scatter(admitted.test, admitted.interview, s=4, color=BLUE, alpha=0.6)
ax.plot([-2.4, 3.4], [3.4, -2.4], color=INK, lw=1, ls="--")
slope_admitted = ols(admitted.interview, admitted.test)
line = np.array([-1.6, 3.2])
ax.plot(line, slope_admitted[0] + slope_admitted[1] * line, color=ORANGE, lw=2)
ax.text(1.75, 2.75, "admitted", color=BLUE, fontsize=9)
ax.text(-3.2, -2.9, "rejected", color=MUTED, fontsize=9)
ax.text(-1.75, 2.95, "fit among\nthe admitted", color=ORANGE, fontsize=9,
        ha="right", va="top")
ax.set_xlim(-3.5, 3.5)
ax.set_ylim(-3.5, 3.5)
ax.set_xlabel("test score")
ax.set_ylabel("interview score")
ax.set_aspect("equal")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### From an odd correlation to a wrong effect

# %%
# Figure: Three ways selection can depend on the variables of a study.
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.6))
draw_dag(axes[0], {"D": (0, 0), "Y": (2, 0), "S": (1, 1)},
         [("D", "Y"), ("D", "S", ORANGE), ("Y", "S", ORANGE)], boxed=["S"],
         title="On treatment and outcome")
draw_dag(axes[1], {"D": (0, 0), "Y": (2, 0), "S": (0.6, 1), "U": (2, 1)},
         [("D", "Y"), ("D", "S", ORANGE), ("U", "S", ORANGE), ("U", "Y", ORANGE)],
         hidden=["U"], boxed=["S"], title="On treatment and a cause of Y")
draw_dag(axes[2], {"D": (0, 0), "Y": (1.4, 0), "S": (2.3, 1),
                   "other\ncauses": (0.5, 1)},
         [("D", "Y", ORANGE), ("other\ncauses", "Y", ORANGE), ("Y", "S")],
         hidden=["other\ncauses"], boxed=["S"], title="On the outcome only")
for ax in axes:
    ax.set_xlim(-0.5, 2.7)
    ax.set_ylim(-0.4, 1.4)
fig.tight_layout()
plt.show()

# %%
rng_r = np.random.default_rng(1205)
k = 400_000
d = rng_r.binomial(1, 0.5, k)
u = rng_r.normal(size=k)                     # a cause of the outcome
shock, pick = rng_r.normal(size=k), rng_r.normal(size=k)

rows = {}
for effect in (0.0, 1.0):
    y = effect * d + u + shock
    kept = {
        "treatment and outcome": d + y + pick > 0.5 + effect / 2,
        "treatment and a cause of the outcome": d + u + pick > 0.5,
        "the outcome only": y + pick > effect / 2,
        "a cause of the outcome only": u + pick > 0,
        "treatment only": d + pick > 0.5,
    }
    rows[f"estimate when the effect is {effect:g}"] = {
        "nobody dropped": gap(y, d), **{name: gap(y, d, keep)
                                        for name, keep in kept.items()}}
selection_table = pd.DataFrame(rows)
selection_table.index.name = "selection depends on"
selection_table.round(2)


# %% [markdown]
# ## Sample selection and the Heckman model

# %% [markdown]
# ### Wages exist only for people with jobs

# %%
def labour_market(rng, n, kids_in_wage=0.0):
    educ = np.clip(np.round(rng.normal(12, 2.5, n)), 6, 20)
    kids = rng.binomial(2, 0.3, n)                   # children under six
    course = rng.binomial(1, 0.5, n)
    u = rng.normal(size=n)                           # unobserved, in employment
    e = 0.5 * (0.6 * u + 0.8 * rng.normal(size=n))   # unobserved, in the wage
    index = -1.0 + 0.7 * course + 0.10 * educ - 0.8 * kids
    employed = (index + u > 0).astype(int)
    offer = 1.0 + 0.10 * course + 0.08 * educ + kids_in_wage * kids + e
    return pd.DataFrame({"course": course, "educ": educ, "kids": kids,
                         "employed": employed,
                         "lnwage": np.where(employed == 1, offer, np.nan)}), u, offer


women, u_true, offer = labour_market(np.random.default_rng(1212), 6000)
workers = women[women.employed == 1]
print(f"employed: {women.employed.mean():.1%} "
      f"(course {women[women.course == 1].employed.mean():.1%}, "
      f"no course {women[women.course == 0].employed.mean():.1%})")

everyone = ols(offer, women.course, women.educ)
observed = sp.regress("lnwage ~ course + educ", workers, robust="hc2")
pd.DataFrame({"all wage offers (not observable)": everyone[1:],
              "OLS on the employed": observed.params[["course", "educ"]].to_numpy()},
             index=["course", "educ"]).round(3)

# %%
pd.DataFrame({"share employed": women.groupby("course").employed.mean(),
              "mean of u, all women": pd.Series(u_true).groupby(women.course).mean(),
              "mean of u, employed": pd.Series(u_true)[women.employed == 1]
                                       .groupby(workers.course).mean()}).round(3)

# %% [markdown]
# ### What selection does to a mean

# %%
# Figure: Left: a woman with employment index −0.5 works when u exceeds 0.5; the mean of u among those who do is the inverse Mills ratio.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.1))
z = np.linspace(-3.5, 3.5, 400)
c = -0.5
axes[0].plot(z, norm.pdf(z), color=INK, lw=1.2)
axes[0].fill_between(z, norm.pdf(z), where=z > -c, color=BLUE, alpha=0.35)
mills_c = norm.pdf(c) / norm.cdf(c)
axes[0].axvline(mills_c, color=BLUE, lw=1.6)
axes[0].axvline(0, color=MUTED, lw=1, ls=":")
axes[0].text(mills_c + 0.1, 0.33, f"mean of u\namong workers\n= {mills_c:.2f}",
             color=BLUE, fontsize=8.5)
axes[0].text(-0.1, 0.13, "mean of u,\neveryone", color=MUTED, fontsize=8.5,
             ha="right", va="top")
axes[0].text(1.95, 0.085, f"{norm.cdf(c):.0%} work", color=INK, fontsize=8.5)
axes[0].set_xlabel("unobserved part of the employment index, u")
axes[0].set_yticks([])
axes[0].set_ylim(0, 0.45)
axes[0].spines["left"].set_visible(False)

index_grid = np.linspace(-2.5, 2.5, 200)
axes[1].plot(index_grid, norm.pdf(index_grid) / norm.cdf(index_grid),
             color=BLUE, lw=2)
for point in (-2, -1, 0, 1, 2):
    axes[1].text(point, -0.42, f"{norm.cdf(point):.0%}", ha="center",
                 fontsize=8, color=MUTED)
axes[1].text(-2.5, -0.12, "share who work at this index:", fontsize=8, color=MUTED)
axes[1].set_ylim(-0.6, 3)
axes[1].set_xlabel("employment index, c")
axes[1].set_ylabel("inverse Mills ratio, λ(c)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Doing it by hand: probit, inverse Mills ratio, second stage

# %%
Z = sm.add_constant(women[["course", "educ", "kids"]])
probit = sm.Probit(women.employed, Z).fit(disp=0)                  # step 1
women["mills"] = norm.pdf(probit.fittedvalues) / norm.cdf(probit.fittedvalues)

workers = women[women.employed == 1]
second = sm.OLS(workers.lnwage,                                    # step 2
                sm.add_constant(workers[["course", "educ", "mills"]])).fit()

print("mean inverse Mills ratio among the employed:",
      workers.groupby("course").mills.mean().round(3).to_dict())
pd.DataFrame({"coefficient": second.params, "naive std. error": second.bse}).round(4)

# %%
heck = sp.heckman(women, y="lnwage", x=["course", "educ"], select="employed",
                  z=["course", "educ", "kids"])
print(heck.detail.round(4).to_string(index=False))
print(f"\nrho = {heck.model_info['rho']:.3f}, sigma = {heck.model_info['sigma']:.3f}, "
      f"employed {heck.model_info['n_selected']:,} of {heck.model_info['n_total']:,}")

# %% [markdown]
# ### Without an exclusion restriction

# %%
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    bare = sp.heckman(women, y="lnwage", x=["course", "educ"], select="employed",
                      z=["course", "educ"])
print(bare.detail.round(3).to_string(index=False))
for warning in caught:
    print("\n" + textwrap.fill(str(warning.message), 78))

# %%
bare_index = sm.Probit(women.employed, Z[["const", "course", "educ"]]).fit(disp=0).fittedvalues
women["mills_bare"] = norm.pdf(bare_index) / norm.cdf(bare_index)

workers = women[women.employed == 1]
X = sm.add_constant(workers[["course", "educ"]])
print("R-squared of the Mills ratio on course and educ, among the employed")
for label, column in (("kids in the probit", "mills"), ("kids left out", "mills_bare")):
    print(f"  {label:18s}: {sm.OLS(workers[column], X).fit().rsquared:.4f}")


# %%
def probit_index(Z, s):
    """Probit by Fisher scoring; returns the fitted index."""
    g = np.zeros(Z.shape[1])
    for _ in range(25):
        idx = Z @ g
        p, f = norm.cdf(idx), norm.pdf(idx)
        w = f / (p * (1 - p))
        step = np.linalg.solve((Z * (w * f)[:, None]).T @ Z, Z.T @ (w * (s - p)))
        g = g + step
        if np.abs(step).max() < 1e-9:
            break
    return Z @ g


def two_step(frame, exclusion=True):
    cols = ["course", "educ"] + (["kids"] if exclusion else [])
    Z = np.column_stack([np.ones(len(frame)), frame[cols]])
    idx = probit_index(Z, frame.employed.to_numpy())
    w = frame[frame.employed == 1]
    lam = (norm.pdf(idx) / norm.cdf(idx))[frame.employed == 1]
    return ols(w.lnwage, w.course, w.educ, lam)[1]


rng_h = np.random.default_rng(1204)
draws = {"OLS on the employed": [], "Heckman, kids excluded (valid)": [],
         "Heckman, no exclusion": [], "Heckman, kids excluded (invalid)": []}
for _ in range(300):
    sample, _, _ = labour_market(rng_h, 3000)
    w = sample[sample.employed == 1]
    draws["OLS on the employed"].append(ols(w.lnwage, w.course, w.educ)[1])
    draws["Heckman, kids excluded (valid)"].append(two_step(sample))
    draws["Heckman, no exclusion"].append(two_step(sample, exclusion=False))
    wrong, _, _ = labour_market(rng_h, 3000, kids_in_wage=-0.10)
    draws["Heckman, kids excluded (invalid)"].append(two_step(wrong))
draws = pd.DataFrame(draws)
draws.agg(["mean", "std"]).T.round(3)

# %%
# Figure: The course coefficient in 300 simulated samples of 3,000 women.
fig, ax = plt.subplots(figsize=(7.4, 3.0))
jitter = np.random.default_rng(3).uniform(-0.28, 0.28, len(draws))
for row, name in enumerate(draws.columns[::-1]):
    colour = BLUE if "valid)" in name and "invalid" not in name else ORANGE
    ax.scatter(draws[name], row + jitter, s=5, color=colour, alpha=0.55)
    ax.plot([draws[name].mean()] * 2, [row - 0.38, row + 0.38], color=INK, lw=1.6)
ax.axvline(0.10, color=INK, lw=1, ls="--")
ax.text(0.11, 3.52, "truth: 0.10", fontsize=8.5, color=INK)
ax.set_yticks(range(4))
ax.set_yticklabels(draws.columns[::-1])
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_ylim(-0.6, 3.8)
ax.set_xlim(-1.0, 1.2)
ax.set_xlabel("estimated effect of the course on the log wage offer")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What the data say without the model

# %%
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    lee = sp.lee_bounds(women, y="lnwage", treat="course", selection="employed",
                        trimming="exact", n_bootstrap=50)
print(f"share of employed course-takers trimmed: {lee.model_info['trimming_fraction']:.3f}")
print(f"bounds on the effect for women who work either way: "
      f"{lee.model_info['lower_bound']:.3f} to {lee.model_info['upper_bound']:.3f}")

# %% [markdown]
# ## Bad controls: conditioning on an outcome of treatment

# %%
career = sp.dag("B -> PE; B -> D; PE -> D; PE -> I; I -> D; I -> Y; D -> Y;"
                "D -> O; O -> Y; A -> O; A -> Y; Y -> H", latent=["B", "A"])
print("adjustment sets:", career.adjustment_sets("D", "Y"))
for variable, reasons in career.bad_controls("D", "Y").items():
    for reason in reasons:
        print(f"{variable}: {reason}")

# %%
A = rng_e.normal(size=m)
grads["O"] = (0.8 * grads.D + 0.8 * A + rng_e.normal(size=m) > 0.5).astype(int)
grads["Y2"] = (0.6 * grads.D + 0.8 * grads.O + 1.0 * grads.I + 1.0 * A
               + rng_e.normal(size=m))
grads["H"] = (grads.Y2 + rng_e.normal(0, 1.5, m) > 1.5).astype(int)

# occupation depends on college and ability only, and ability is unrelated
# to college, so this difference is the effect of college on occupation
shift = grads.O.groupby(grads.D).mean()
total = 0.6 + 0.8 * (shift[1] - shift[0])
print(f"professional occupation: {shift[1]:.3f} of graduates, {shift[0]:.3f} of others")
print(f"total effect of college: 0.6 + 0.8 x {shift[1] - shift[0]:.3f} = {total:.3f}")

controls = {"I (the adjustment set)": "I", "I and occupation": "I + O",
            "I and home ownership": "I + H", "I, occupation and home": "I + O + H"}
bad = pd.DataFrame({
    name: {"coefficient on D": r.params["D"], "R-squared": r.r2}
    for name, rhs in controls.items()
    for r in [sp.regress(f"Y2 ~ D + {rhs}", grads, robust="hc2")]}).T
bad.round(3)

# %%
# Figure: Left: the college graph with occupation and home ownership added.
fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.0), gridspec_kw={"width_ratios": [1, 1.15]})
draw_dag(axes[0], {"I": (1.0, -0.4), "D": (0, 0.6), "O": (1.2, 1.3), "A": (2.3, 1.9),
                   "Y": (2.3, 0.6), "H": (2.3, -0.5)},
         [("I", "D"), ("I", "Y"), ("D", "Y"), ("D", "O", ORANGE),
          ("O", "Y"), ("A", "O", ORANGE), ("A", "Y", ORANGE), ("Y", "H")],
         hidden=["A"], boxed=["O"])
axes[0].set_xlim(-0.4, 2.8)
axes[0].set_ylim(-0.9, 2.4)

estimates = bad["coefficient on D"][::-1]
axes[1].scatter(estimates, range(4), color=[ORANGE, ORANGE, ORANGE, BLUE], s=45,
                zorder=3)
for row, value in enumerate(estimates):
    axes[1].text(value, row + 0.22, f"{value:.2f}", ha="center", fontsize=8.5,
                 color=INK)
axes[1].axvline(estimates.iloc[-1], color=INK, lw=1, ls="--")
axes[1].set_yticks(range(4))
axes[1].set_yticklabels(estimates.index)
axes[1].tick_params(axis="y", length=0, labelcolor=INK)
axes[1].spines["left"].set_visible(False)
axes[1].set_ylim(-0.5, 3.6)
axes[1].set_xlim(0, 1.0)
axes[1].set_xlabel("coefficient on college")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## M-bias and the kitchen-sink regression

# %% [markdown]
# ### A pre-treatment variable that creates bias

# %%
m_graph = sp.dag_example("m_bias").set_latent("U1", "U2")
print(m_graph.summary("X", "Y"))

# %%
rng_m = np.random.default_rng(1206)


def m_world(s, c=0.0, n=200_000):
    """Bias of two regressions in an M-structure whose four arrows have
    strength s. c adds a direct effect of M on the treatment and the outcome."""
    u1, u2 = rng_m.normal(size=n), rng_m.normal(size=n)
    M = s * u1 + s * u2 + rng_m.normal(size=n)
    x = s * u1 + c * M + rng_m.normal(size=n)
    y = 1.0 * x + s * u2 + c * M + rng_m.normal(size=n)
    return {"not adjusting for M": ols(y, x)[1] - 1.0,
            "adjusting for M": ols(y, x, M)[1] - 1.0}


def confounder_world(s, n=200_000):
    """Bias from leaving out a common cause whose two arrows have strength s."""
    u = rng_m.normal(size=n)
    x = s * u + rng_m.normal(size=n)
    return ols(1.0 * x + s * u + rng_m.normal(size=n), x)[1] - 1.0


s_grid = [0.25, 0.5, 0.75, 1.0, 1.5]
pure = pd.DataFrame([m_world(s) for s in s_grid], index=s_grid)
pure["omitting a confounder of the same strength"] = [confounder_world(s)
                                                      for s in s_grid]
pure.index.name = "strength of each arrow"
pure.round(3)

# %%
butterfly = pd.DataFrame([m_world(s, c=0.3) for s in s_grid], index=s_grid)
butterfly.index.name = "strength of each arrow"
butterfly.round(3)

# %%
# Figure: Left: the M-structure.
fig, axes = plt.subplots(1, 3, figsize=(8.2, 3.0), gridspec_kw={"width_ratios": [1, 1, 1]})
draw_dag(axes[0], {"U1": (0, 2), "U2": (2, 2), "M": (1, 1), "X": (0, 0), "Y": (2, 0)},
         [("U1", "X", ORANGE), ("U1", "M", ORANGE), ("U2", "M", ORANGE),
          ("U2", "Y", ORANGE), ("X", "Y")], hidden=["U1", "U2"], boxed=["M"])
axes[0].set_xlim(-0.5, 2.5)
axes[0].set_ylim(-0.5, 2.5)
for ax, table, title in ((axes[1], pure, "M is a collider only"),
                         (axes[2], butterfly, "M is also a confounder")):
    ax.plot(table.index, table["not adjusting for M"], color=BLUE, lw=2, marker="o", ms=4)
    ax.plot(table.index, table["adjusting for M"], color=ORANGE, lw=2, marker="o", ms=4)
    ax.axhline(0, color=INK, lw=0.8, ls=":")
    ax.set_ylim(-0.5, 0.5)
    ax.set_title(title, loc="left", fontsize=9.5, color=INK)
    ax.set_xlabel("strength of each arrow")
axes[1].set_ylabel("bias (true effect is 1)")
axes[2].set_yticklabels([])
axes[1].text(1.5, 0.05, "not adjusting", color=BLUE, fontsize=8.5, ha="right")
axes[1].text(0.28, -0.3, "adjusting", color=ORANGE, fontsize=8.5)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Everything in the file

# %%
kitchen = sp.dag("""ability -> course; ability -> earnings; age -> earnings;
    voucher -> course; course -> earnings;
    course -> hours; hours -> earnings; grit -> hours; grit -> earnings;
    trust -> course; trust -> registered; health -> registered; health -> earnings;
    earnings -> car""", latent=["grit", "trust", "health"])
print("adjustment sets:", kitchen.adjustment_sets("course", "earnings"))
for variable, reasons in kitchen.bad_controls("course", "earnings").items():
    print(f"  {variable}: {'; '.join(r.split(' — ')[0] for r in reasons)}")
for variable in ("age", "voucher"):
    print(f"  {variable}: {sorted(kitchen.classify_variable(variable, 'course', 'earnings'))}")

# %%
rng_k = np.random.default_rng(1209)
q = 20_000
ability, grit, trust, health, age = (rng_k.normal(size=q) for _ in range(5))
voucher = rng_k.binomial(1, 0.5, q)
registered = (0.9 * trust + 0.9 * health + rng_k.normal(size=q) > 0).astype(int)
course = (0.7 * ability + 0.9 * trust + 0.8 * voucher - 0.4
          + rng_k.normal(size=q) > 0).astype(int)
hours = 30 + 4 * course + 3 * grit + rng_k.normal(0, 3, q)
earn = (20 + 1.0 * course + 0.25 * (hours - 30) + 2.0 * ability + 1.5 * grit
        + 1.5 * health + 0.5 * age + rng_k.normal(0, 2, q))
car = (earn + rng_k.normal(0, 3, q) > 22).astype(int)
file = pd.DataFrame({"earnings": earn, "course": course, "ability": ability,
                     "age": age, "voucher": voucher, "registered": registered,
                     "hours": hours, "car": car})

specs = {
    "no controls": "",
    "voucher": "voucher",
    "ability (the adjustment set)": "ability",
    "ability, age": "ability + age",
    "ability, age, voucher": "ability + age + voucher",
    "ability, age, registered": "ability + age + registered",
    "ability, age, hours": "ability + age + hours",
    "ability, age, car": "ability + age + car",
    "everything in the file": "ability + age + voucher + registered + hours + car",
}
sink = pd.DataFrame({
    name: {"coefficient on course": r.params["course"],
           "std. error": r.std_errors["course"], "R-squared": r.r2}
    for name, rhs in specs.items()
    for r in [sp.regress("earnings ~ course" + (f" + {rhs}" if rhs else ""),
                         file, robust="hc2")]}).T
sink.round(3)

# %%
# Figure: The coefficient on the course under nine sets of controls, with 95% intervals.
fig, ax = plt.subplots(figsize=(7.4, 3.6))
shown = sink.iloc[::-1]
good = {"ability (the adjustment set)", "ability, age", "ability, age, voucher"}
for row, (name, r) in enumerate(shown.iterrows()):
    colour = BLUE if name in good else ORANGE
    ax.plot([r["coefficient on course"] - 1.96 * r["std. error"],
             r["coefficient on course"] + 1.96 * r["std. error"]], [row, row],
            color=colour, lw=2)
    ax.scatter(r["coefficient on course"], row, color=colour, s=30, zorder=3)
    ax.text(4.05, row, f"R² = {r['R-squared']:.2f}", va="center", fontsize=8.5,
            color=MUTED)
ax.axvline(2.0, color=INK, lw=1, ls="--")
ax.text(2.04, len(shown) - 0.45, "truth: 2.0", fontsize=8.5, color=INK)
ax.set_yticks(range(len(shown)))
ax.set_yticklabels(shown.index)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.set_xlim(-0.8, 4.9)
ax.set_ylim(-0.6, len(shown) - 0.1)
ax.set_xlabel("coefficient on the course, $000")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What an agent does with a file of columns

# %% [markdown]
# ## Measurement error in treatment, outcome and confounders

# %% [markdown]
# ### Error in the treatment: attenuation

# %%
rng_w = np.random.default_rng(1215)
n_w = 3000
true_hours = rng_w.normal(10, 2, n_w)
trainees = pd.DataFrame({
    "earn": 20 + 0.5 * true_hours + rng_w.normal(0, 2, n_w),
    "hours": true_hours,
    "reported": true_hours + rng_w.normal(0, 1.5, n_w),
    "reported2": true_hours + rng_w.normal(0, 1.5, n_w),
})

with_truth = sp.regress("earn ~ hours", trainees, robust="hc2")
with_report = sp.regress("earn ~ reported", trainees, robust="hc2")
pd.DataFrame({"true hours": [with_truth.params["hours"], with_truth.std_errors["hours"]],
              "reported hours": [with_report.params["reported"],
                                 with_report.std_errors["reported"]]},
             index=["slope", "std. error"]).round(3)

# %%
# Figure: The same 3,000 workers plotted against true hours and against reported hours.
fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2), sharex=True, sharey=True)
span = np.array([1.0, 19.0])
fit_true = ols(trainees.earn, trainees.hours)
fit_reported = ols(trainees.earn, trainees.reported)
for ax, column, fit, title in ((axes[0], "hours", fit_true, "True hours"),
                               (axes[1], "reported", fit_reported, "Reported hours")):
    ax.scatter(trainees[column], trainees.earn, s=3, color=BLUE, alpha=0.25)
    ax.plot(span, fit[0] + fit[1] * span, color=ORANGE, lw=2)
    ax.set_title(f"{title}: slope {fit[1]:.2f}", loc="left", fontsize=10, color=INK)
    ax.set_xlabel("hours of training per week")
axes[1].plot(span, fit_true[0] + fit_true[1] * span, color=INK, lw=1, ls="--")
axes[0].set_ylabel("earnings, $000")
axes[0].set_xlim(0, 20)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Error in the outcome: no bias, less precision

# %%
rng_o = np.random.default_rng(1208)
slopes = []
for _ in range(1000):
    x = rng_o.normal(10, 2, 500)
    y = 20 + 0.5 * x + rng_o.normal(0, 2, 500)
    slopes.append({"no error": ols(y, x)[1],
                   "error in earnings": ols(y + rng_o.normal(0, 3, 500), x)[1],
                   "error in hours": ols(y, x + rng_o.normal(0, 1.5, 500))[1]})
pd.DataFrame(slopes).agg(["mean", "std"]).T.round(3)


# %% [markdown]
# ### When a language model reads the outcome

# %%
def read_texts(rng_t, n=10_000):
    course = rng_t.integers(0, 2, n).astype(float)
    truth = rng_t.random(n) < 0.30 + 0.05 * course
    missed = rng_t.random(n) < np.where(course == 1, 0.25, 0.05)
    false_alarm = rng_t.random(n) < np.where(course == 1, 0.03, 0.08)
    label = np.where(truth, ~missed, false_alarm)
    return course, truth.astype(float), label.astype(float)


def label_gap(y, d):
    a, b = y[d == 1], y[d == 0]
    return a.mean() - b.mean(), np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))


label_rows, agree = [], []
for r in range(300):
    rng_t = np.random.default_rng([1213, r])
    course, truth, label = read_texts(rng_t)
    agree.append((truth == label).mean())
    by_hand = np.zeros(len(course), bool)
    by_hand[rng_t.choice(len(course), 500, replace=False)] = True
    X_t = pd.DataFrame({"course": course})
    both = sp.ppi_ols(X=X_t[by_hand], y=truth[by_hand], yhat=label[by_hand],
                      X_unlabeled=X_t[~by_hand], yhat_unlabeled=label[~by_hand], target="course")
    for how, (est_t, se_t) in {"model's labels, all 10,000": label_gap(label, course),
                                "read by hand, 500": label_gap(truth[by_hand], course[by_hand]),
                                "both combined": (both.estimate, both.se)}.items():
        label_rows.append({"outcome": how, "mean estimate": est_t, "standard error": se_t,
                           "covers 0.05": abs(est_t - 0.05) < 1.96 * se_t})
print(f"share of texts labelled correctly: {np.mean(agree):.2f}")
pd.DataFrame(label_rows).groupby("outcome", sort=False).mean().round(3)

# %% [markdown]
# ### Error in a confounder: residual confounding

# %%
rng_q = np.random.default_rng(1210)
y_chosen = earnings(chose)
pre_period = 15 + 3.0 * drive + rng_q.normal(0, 2, n)   # earnings two years earlier

residual = {}
for reliability in (1.0, 0.9, 0.8, 0.6, 0.4, 0.2):
    rating = drive + rng_q.normal(0, np.sqrt(1 / reliability - 1), n)
    residual[reliability] = {
        "course coefficient, adjusting for the rating": ols(y_chosen, chose, rating)[1],
        "negative control: effect on earlier earnings": ols(pre_period, chose, rating)[1]}
residual = pd.DataFrame(residual).T
residual.index.name = "reliability of the rating"
residual.loc["no adjustment"] = [gap(y_chosen, chose), gap(pre_period, chose)]
residual.round(2)

# %%
# Figure: The course coefficient after adjusting for a noisy measure of the confounder, by the reliability of the measure.
curve = residual.iloc[:-1, 0]
fig, ax = plt.subplots(figsize=(7, 3.0))
ax.plot([0, *curve.index[::-1]], [residual.iloc[-1, 0], *curve.values[::-1]],
        color=BLUE, lw=2, marker="o", ms=4)
ax.axhline(2.0, color=INK, lw=1, ls="--")
ax.text(0.02, 2.08, "true effect", fontsize=8.5, color=INK)
ax.text(0.03, residual.iloc[-1, 0] + 0.12, "no adjustment", fontsize=8.5, color=BLUE)
ax.set_xlabel("reliability of the measured confounder")
ax.set_ylabel("coefficient on the course")
ax.set_ylim(1.6, 5.5)
ax.set_xlim(-0.02, 1.02)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### SIMEX: add more noise on purpose, then extrapolate back

# %%
sigma_u = (trainees.reported - trainees.reported2).std() / np.sqrt(2)
reliability = 1 - sigma_u ** 2 / trainees.reported.var()
print(f"estimated error s.d.: {sigma_u:.3f} (truth 1.5)")
print(f"estimated reliability of one report: {reliability:.3f} (truth 0.64)")

# %%
rng_x = np.random.default_rng(1211)
lambdas = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
path = [np.mean([ols(trainees.earn,
                     trainees.reported + np.sqrt(lam) * sigma_u * rng_x.normal(size=n_w))[1]
                 for _ in range(100 if lam > 0 else 1)])
        for lam in lambdas]

quadratic = np.polyfit(lambdas, path, 2)             # slope as a curve in lambda
reciprocal = np.polyfit(lambdas, 1 / np.array(path), 1)   # 1 / slope as a line
print(pd.Series(path, index=pd.Index(lambdas, name="lambda"), name="slope").round(4).to_string())
print(f"\nquadratic extrapolated to lambda = -1 : {np.polyval(quadratic, -1):.3f}")
print(f"reciprocal line extrapolated to -1    : {1 / np.polyval(reciprocal, -1):.3f}")

# %%
# Figure: SIMEX on the hours data.
lam_grid = np.linspace(-1, 2, 200)
fig, ax = plt.subplots(figsize=(7, 3.3))
ax.axvspan(-1.08, 0, color="#f3f4f6", zorder=0)
ax.plot(lam_grid, np.polyval(quadratic, lam_grid), color=ORANGE, lw=1.8)
ax.plot(lam_grid, 1 / np.polyval(reciprocal, lam_grid), color=BLUE, lw=1.8)
ax.scatter(lambdas, path, color=INK, zorder=3, s=30)
ax.scatter([-1, -1], [np.polyval(quadratic, -1), 1 / np.polyval(reciprocal, -1)],
           facecolor="white", edgecolor=[ORANGE, BLUE], zorder=3, s=40, lw=1.6)
ax.axhline(with_truth.params["hours"], color=INK, lw=1, ls="--")
ax.text(2.0, with_truth.params["hours"] + 0.008, "slope with true hours", ha="right",
        fontsize=8.5, color=INK)
ax.text(-0.95, np.polyval(quadratic, -1) - 0.075, "quadratic", color=ORANGE,
        fontsize=8.5)
ax.annotate("reciprocal", (-0.8, 1 / np.polyval(reciprocal, -0.8)), xytext=(-0.52, 0.44),
            color=BLUE, fontsize=8.5, va="center",
            arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
ax.text(0.05, path[0] + 0.012, "the data as reported", fontsize=8.5, color=INK)
ax.text(-0.5, 0.13, "extrapolation", ha="center", fontsize=8.5, color=MUTED)
ax.text(1.0, 0.13, "simulation: noise added", ha="center", fontsize=8.5, color=MUTED)
ax.set_xlabel("λ: added error variance, as a multiple of the original")
ax.set_ylabel("slope on reported hours")
ax.set_xlim(-1.08, 2.08)
ax.set_ylim(0.1, 0.56)
fig.tight_layout()
plt.show()

# %%
simex_q = sp.simex("earn ~ reported", trainees,
                   error_sd={"reported": sigma_u}, B=100, seed=12)
print(simex_q.model_info["path"]["reported"].round(4).to_string())
print(f"\nnaive slope {simex_q.model_info['naive_params']['reported']:.3f}, "
      f"SIMEX (quadratic) {simex_q.params['reported']:.3f}, "
      f"std. error {simex_q.std_errors['reported']:.3f}")

# %% [markdown]
# ## In StatsPAI, Stata and R

# %% [markdown]
# ### The selection model

# %%
ml = sp.heckman(women, y="lnwage", x=["course", "educ"], select="employed",
                z=["course", "educ", "kids"], method="ml")
both = pd.DataFrame({
    "two-step": heck.params, "se": heck.std_errors,
    "maximum likelihood": ml.params, "se ": ml.std_errors,
}).loc[["course", "educ", "Intercept"]]
print(both.round(4))
print(f"\ntwo-step: lambda {heck.model_info['lambda_coef']:.4f}, "
      f"rho {heck.model_info['rho']:.4f}, sigma {heck.model_info['sigma']:.4f}")
print(f"ML      : lambda {ml.model_info['lambda_coef']:.4f}, "
      f"rho {ml.model_info['rho']:.4f}, sigma {ml.model_info['sigma']:.4f}, "
      f"log likelihood {ml.model_info['log_likelihood']:.3f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use women12, clear
# heckman lnwage course educ, select(employed = course educ kids) twostep
# heckman lnwage course educ, select(employed = course educ kids)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(sampleSelection)
#
# women <- as.data.frame(read_dta("women12.dta"))
# two_step <- selection(employed ~ course + educ + kids, lnwage ~ course + educ,
#                       data = women, method = "2step")
# ml <- selection(employed ~ course + educ + kids, lnwage ~ course + educ,
#                 data = women, method = "ml")
# summary(two_step)
# summary(ml)
# ```

# %% [markdown]
# ### Measurement error

# %%
simex_n = sp.simex("earn ~ reported", trainees,
                   error_sd={"reported": sigma_u}, B=100, seed=12,
                   extrapolant="nonlinear", variance="asymptotic")
jackknife_se = sp.simex("earn ~ reported", trainees, error_sd={"reported": sigma_u},
                        B=100, seed=12, extrapolant="nonlinear").std_errors["reported"]
print(f"nonlinear extrapolant, default jackknife std. error: {jackknife_se:.4f}")

pd.DataFrame({
    "slope on hours": [with_report.params["reported"], simex_q.params["reported"],
                       simex_n.params["reported"],
                       with_report.params["reported"] / reliability,
                       with_truth.params["hours"]],
    "std. error": [with_report.std_errors["reported"], simex_q.std_errors["reported"],
                   simex_n.std_errors["reported"], np.nan,
                   with_truth.std_errors["hours"]],
}, index=["naive, reported hours", "sp.simex, quadratic", "sp.simex, nonlinear",
          "naive slope / reliability", "true hours (not available in practice)"]).round(4)

# %% [markdown]
# *Stata:*
#
# ```stata
# use trainees12, clear
# regress earn reported
# correlate reported reported2
# eivreg earn reported, reliab(reported `=r(rho)')
#
# * community command (Hardin, Schmiediche and Carroll 2003), not run:
# * generate diff = reported - reported2
# * summarize diff
# * matrix suu = (r(Var) / 2)
# * simex (earn=) (hours: reported), suuinit(suu) seed(12)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(eivtools)
# library(simex)
#
# tr <- as.data.frame(read_dta("trainees12.dta"))
# reliability <- cor(tr$reported, tr$reported2)
# eiv <- eivreg(earn ~ reported, data = tr, reliability = c(reported = reliability))
# c(reliability = reliability, slope = coef(eiv)[["reported"]],
#   se = sqrt(vcov(eiv)["reported", "reported"]))
#
# # simulation-extrapolation, error SD from the two reports
# naive <- lm(earn ~ reported, data = tr, x = TRUE, y = TRUE)
# sigma_u <- sd(tr$reported - tr$reported2) / sqrt(2)
# set.seed(12)
# for (shape in c("quadratic", "nonlinear")) {
#   fit <- simex(naive, SIMEXvariable = "reported", measurement.error = sigma_u,
#                B = 100, fitting.method = shape, jackknife.estimation = FALSE)
#   row <- summary(fit)$coefficients$asymptotic["reported", ]
#   cat(sprintf("simex, %-9s  slope %.4f  se %.4f\n", shape, row[1], row[2]))
# }
# ```

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: two hundred workers, the other way round
#
# Change one thing in the table of two hundred workers. The course is now
# aimed at workers who are struggling, so it is the workers with low drive
# who mostly take it.
#
# | | Took the course | Employed | Did not | Employed |
# |---|---:|---:|---:|---:|
# | High drive | 20 | 14 | 80 | 48 |
# | Low drive | 80 | 24 | 20 | 4 |
#
# \(a\) Compute the effect of the course within each row. (b) Compute the
# difference in employment between all who took the course and all who did
# not. (c) Reproduce (b) from the omitted-variable formula: the effect, plus
# what drive does to employment, times the imbalance in drive. (d) An
# evaluator reports (b) and concludes that the course harms its
# participants. What would you ask for before believing the opposite?

# %% [markdown]
# ### By hand: misreporting when few are treated
#
# The chapter's opening example had equal groups, 15 per cent of each
# misreporting, and a difference in means multiplied by $1 - 2 \times 0.15 =
# 0.7$. Now take 1,000 workers of whom 200 took the course. Mean earnings
# are 22 among those who took it and 20 among the other 800, so the effect
# is 2. Ten per cent of each group, chosen without regard to earnings,
# report the wrong answer. (a) How many workers report having taken the
# course, and how many of them did? (b) Compute the difference in mean
# earnings between the two *reported* groups. (c) The rule from the opening
# example would predict $2 \times (1 - 2 \times 0.10) = 1.6$. Why is the
# answer smaller?

# %% [markdown]
# ### Which bias, if any?
#
# For each study, say whether the estimate suffers from confounding,
# selection bias, measurement bias, or none of the three, and in which
# direction if you can tell.
#
# \(a\) A factory study compares the lung function of workers exposed to a
# dust with that of unexposed workers, among those still employed at the
# factory after ten years.
#
# \(b\) Mothers of children born with a defect, and mothers of healthy
# children, are asked after the birth which medicines they took in
# pregnancy.
#
# \(c\) In a randomized trial, a flood closes one of the clinics that follow
# up the treatment arm, and a fifth of that arm is lost. Nobody is lost from
# the control arm.
#
# \(d\) A study of exercise and heart disease adjusts for "general health",
# rated by the participant on a five-point scale.
#
# \(e\) A survey of the effect of a training course on earnings is answered
# by 40 per cent of those sampled. People with high earnings respond less
# often, whether or not they took the course.

# %% [markdown]
# ### Compute: can selection be adjusted away?
#
# The chapter says that adjusting for another variable helps against
# selection "only when that variable sits on the path selection opened", and
# that weighting by the inverse probability of being kept works when
# selection depends only on measured variables. Check both claims with the
# randomized treatment `d`, the cause of the outcome `u` and the noise terms
# `shock` and `pick` of the table of selection rules, with an effect of 1.
# Apply two rules: keep a person when `d + u + pick > 0.5` (treatment and a
# cause of the outcome), and when `d + y + pick > 1` (treatment and the
# outcome). For each, compute the difference in means among those kept, the
# regression coefficient adjusting for `u`, and the difference in means
# weighted by one over the probability of being kept given `d` and `u`, from
# a probit fitted on everyone. Report the largest weight under the first
# rule.

# %%
y_one = 1.0 * d + u + shock                                   # the effect is 1
kept_by = {"treatment and a cause of the outcome": d + u + pick > 0.5,
           "treatment and the outcome": d + y_one + pick > 1.0}
design = sm.add_constant(np.column_stack([d, u]))

def weighted_gap(y, d, w, keep):
    t, c0 = keep & (d == 1), keep & (d == 0)
    return np.average(y[t], weights=w[t]) - np.average(y[c0], weights=w[c0])

repairs, largest = {}, {}
for name, keep in kept_by.items():
    w_kept = 1 / sm.Probit(keep.astype(int), design).fit(disp=0).predict()
    repairs[name] = {"difference in means": gap(y_one, d, keep),
                     "adjusting for u": ols(y_one[keep], d[keep], u[keep])[1],
                     "weighting by 1 / P(kept | d, u)": weighted_gap(y_one, d, w_kept, keep)}
    largest[name] = w_kept[keep].max()
print(pd.DataFrame(repairs).round(2).to_string())
print(f"\nlargest weight under the first rule: {largest['treatment and a cause of the outcome']:,.0f}")

# %% [markdown]
# ### Compute: a false exclusion restriction, and what does not need one
#
# [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html#fig-exclusion) showed over 300 samples that a Heckman model with a false
# exclusion restriction is precise and wrong. Look at one such sample as an
# analyst would. Draw 6,000 women from
# `labour_market(np.random.default_rng(1221), 6000, kids_in_wage=-0.10)`, a
# world in which each young child lowers the wage offer by 10 per cent, so
# that `kids` belongs in the wage equation. The effect of the course on the
# wage offer is still 0.10. (a) Fit `sp.heckman` with `kids` excluded from
# the wage equation, as in the chapter. (b) Fit it with `kids` in both
# equations. (c) Compute Lee bounds. (d) Which of the three results could a
# reader rely on, and can the output of (a) reveal that its assumption is
# false?

# %%
other_women, _, _ = labour_market(np.random.default_rng(1221), 6000, kids_in_wage=-0.10)

with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    h_excl = sp.heckman(other_women, y="lnwage", x=["course", "educ"], select="employed",
                        z=["course", "educ", "kids"])
    h_both = sp.heckman(other_women, y="lnwage", x=["course", "educ", "kids"],
                        select="employed", z=["course", "educ", "kids"])
    lee_other = sp.lee_bounds(other_women, y="lnwage", treat="course", selection="employed",
                              trimming="exact", n_bootstrap=50)

for name, h in [("kids excluded from the wage equation", h_excl), ("kids in both equations", h_both)]:
    print(f"Heckman, {name:37s}: {h.params['course']:.3f} (SE {h.std_errors['course']:.3f})")
print(f"Lee bounds: {lee_other.model_info['lower_bound']:.2f} to {lee_other.model_info['upper_bound']:.2f}")

# %% [markdown]
# ### Compute: let the data choose the controls
#
# The chapter says that data-driven rules for choosing controls favour
# `hours` and `car`. Try two such rules on `file`, where the true effect of
# the course is 2.0 and the valid adjustment set is `ability`. (a) The
# change-in-estimate rule: add each of the six columns on its own to the
# regression of earnings on the course, and keep those that move the course
# coefficient by more than 10 per cent. Report the t-statistic of each added
# column too. (b) Forward selection: starting from no controls, add at each
# step the column that raises the R-squared most, for three steps. (c) What
# do the two rules select, and what do they have in common?

# %%
columns = ["ability", "age", "voucher", "registered", "hours", "car"]
crude = sink.loc["no controls", "coefficient on course"]

one_at_a_time, chosen = {}, []
with sp.silence("specification_search"):
    for v in columns:
        r = sp.regress(f"earnings ~ course + {v}", file, robust="hc2")
        one_at_a_time[v] = {"coefficient on course": r.params["course"],
                            "change, per cent": 100 * (r.params["course"] / crude - 1),
                            "t of the added column": r.params[v] / r.std_errors[v],
                            "R-squared": r.r2}
    print(pd.DataFrame(one_at_a_time).T.round(2).to_string(), "\n")

    for step in range(3):
        rest = [v for v in columns if v not in chosen]
        chosen.append(max(rest, key=lambda v: sp.regress(
            "earnings ~ course + " + " + ".join(chosen + [v]), file).r2))
        r = sp.regress("earnings ~ course + " + " + ".join(chosen), file, robust="hc2")
        print(f"step {step + 1}: {', '.join(chosen):22s} coefficient {r.params['course']:5.2f}, "
              f"R-squared {r.r2:.2f}")

# %% [markdown]
# ### Simulation: when error in the outcome is not harmless
#
# The chapter showed that classical error in a continuous outcome leaves a
# slope unbiased, and stated without showing it that the good news stops
# there. Simulate 200,000 workers, half assigned to a course by a coin. The
# course raises earnings by 2 (earnings are $20 + 2 \times$ course plus
# noise with standard deviation 4) and raises the chance of being employed
# from 50 to 70 per cent. Compute the difference in means between the arms
# for: (a) earnings, measured exactly, and with added noise of standard
# deviation 4; (b) earnings when trained workers overstate theirs by 5 per
# cent; (c) employment, measured exactly; with 15 per cent of all records
# flipped at random; and with 15 per cent of the employed recorded as not
# employed and no error the other way. Explain each result.

# %%
rng_b = np.random.default_rng(1220)
n_b = 200_000
took = rng_b.binomial(1, 0.5, n_b)
earn_b = 20 + 2.0 * took + rng_b.normal(0, 4, n_b)
job = (rng_b.random(n_b) < 0.5 + 0.2 * took).astype(int)
wrong = rng_b.random(n_b) < 0.15

pd.Series({
    "earnings, exact": gap(earn_b, took),
    "earnings, with classical noise": gap(earn_b + rng_b.normal(0, 4, n_b), took),
    "earnings, the trained overstate by 5%": gap(earn_b * np.where(took == 1, 1.05, 1.0), took),
    "employed, exact": gap(job, took),
    "employed, 15% of records flipped": gap(np.where(wrong, 1 - job, job), took),
    "employed, 15% of jobs not recorded": gap(np.where(wrong & (job == 1), 0, job), took),
}).round(3).to_frame("difference between the arms")

# %% [markdown]
# ### Agent: review a report
#
# You give a coding agent the `women` file of the Heckman section, linked to
# a file with each employed woman's occupation and weekly hours, and ask for
# the effect of the course on wages. It returns this.
#
# > I dropped the 2,821 women with a missing wage. To reduce
# > omitted-variable bias I controlled for education, young children,
# > occupation and weekly hours. The course coefficient is close to zero and
# > changes by less than 10 per cent across the four specifications I tried,
# > so the result is robust. As a check for selection I fitted a Heckman
# > model with the course and education in both equations; the course coefficient
# > was 0.47 (SE 0.39), not significant, which confirms that the course has
# > no effect. Wages are self-reported, but reporting error is random and
# > cannot bias a regression coefficient.
#
# Find five problems. Then write the instruction you would have given at the
# start to prevent them.
