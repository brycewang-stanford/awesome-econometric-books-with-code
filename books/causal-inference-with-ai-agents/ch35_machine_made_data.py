# %% [markdown]
# # Chapter 35. Machine-Made Data: Texts, Images and Language Models
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Machine-Made Data: Texts, Images and Language Models](https://brycewang-stanford.github.io/statspai-book/chapters/35-machine-made-data.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/35-machine-made-data.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import numpy as np, pandas as pd, statspai as sp
#
# r = np.random.default_rng(3500)
# remote = (r.random(16_000) < 0.03).astype(float)
# wage = pd.Series(3 + 0.5 * remote + r.normal(0, 0.5, 16_000))
# label = pd.Series(np.where(remote == 1, r.random(16_000) > 0.10,
#                            r.random(16_000) < 0.012).astype(float))
# human = pd.Series(remote).where(r.random(16_000) < 1000 / 16_000)
#
# fit = sp.llm_annotator_correct(annotations_llm=label, outcome=wage,
#                                annotations_human=human)
# print(f"labels right         {(label == remote).mean():.1%}")
# print("true effect          0.50")
# print(f"using the labels     {fit.naive_estimate:.2f}")
# print(f"after the correction {fit.estimate:.2f} (SE {fit.se:.2f})")
# ```

# %%
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN = "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})
warnings.filterwarnings("ignore")
pd.set_option("display.width", 120)

# %% [markdown]
# ## Four jobs for a model

# %% [markdown]
# ## Measurement before language models

# %% [markdown]
# ### Counting words

# %% [markdown]
# ### Light from space

# %%
r = np.random.default_rng(3501)
n = 5_000
growth = r.normal(4, 2, n)
official = growth + r.normal(0, 2.0, n)
lights = growth + r.normal(0, 2.5, n)

w = (1 / 2.0**2) / (1 / 2.0**2 + 1 / 2.5**2)
both = w * official + (1 - w) * lights
print(f"weight on the official figure: {w:.2f}")
for name, m in {"official": official, "lights": lights, "both": both}.items():
    print(f"typical error, {name:9s} {np.sqrt(np.mean((m - growth) ** 2)):.2f}")

print(f"\nvariance of true growth {growth.var():.2f}, of the official figure {official.var():.2f}"
      f"\ncovariance of the two measures {np.cov(official, lights)[0, 1]:.2f}")

# %%
schooling = 0.5 * growth + r.normal(0, 1, n)          # an outcome with a true slope of 0.5
frame = pd.DataFrame({"schooling": schooling, "official": official, "lights": lights})
plain = sp.regress("schooling ~ official", frame).params["official"]
two = sp.ivreg("schooling ~ (official ~ lights)", frame).params["official"]
print(f"true slope 0.50   official figure {plain:.2f}   lights as its instrument {two:.2f}")

# %%
grid = r.integers(0, 2, n)
seen_from_space = growth + 2.0 * grid + r.normal(0, 2.5, n)   # the lamps, not the incomes
def gap(y, d):
    """Difference in means and its standard error."""
    y, d = np.asarray(y, float), np.asarray(d)
    a, b = y[d == 1], y[d == 0]
    return a.mean() - b.mean(), np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))

print("effect of the grid on true growth: %.2f (SE %.2f)" % gap(growth, grid))
print("effect of the grid on the lights:  %.2f (SE %.2f)" % gap(seen_from_space, grid))


# %% [markdown]
# ## A label that is 98 per cent right

# %% [markdown]
# ### By hand

# %% [markdown]
# ### A real case

# %% [markdown]
# ### The correction, and what it assumes

# %%
def postings(seed, n=16_000, share=0.03, effect=0.5, miss=0.10, false_alarm=0.012, lean=0.0):
    """Job ads with a true remote flag, a log wage and a model's label.

    lean > 0 makes false alarms more likely on well-paid jobs."""
    r = np.random.default_rng(seed)
    remote = (r.random(n) < share).astype(float)
    wage = 3.0 + effect * remote + r.normal(0, 0.5, n)
    alarm = np.clip(false_alarm * (1 + lean * (wage - 3.0) / 0.5), 0, 1)
    label = np.where(remote == 1, r.random(n) > miss, r.random(n) < alarm).astype(float)
    return pd.DataFrame({"wage": wage, "remote": remote, "label": label})


ads = postings(3502)
r = np.random.default_rng(3503)
read = r.random(len(ads)) < 1_000 / len(ads)          # a person reads about 1,000, drawn at random
human = ads.remote.where(read)                        # everything else stays unknown

print(f"labels that are right: {(ads.label == ads.remote).mean():.3f}")
print("with the true flag      %.3f (SE %.3f)" % gap(ads.wage, ads.remote))
print("with the model's label  %.3f (SE %.3f)" % gap(ads.wage, ads.label))
print("hand-read ads only      %.3f (SE %.3f)" % gap(ads.wage[read], ads.remote[read]))

fixed = sp.llm_annotator_correct(annotations_llm=ads.label, outcome=ads.wage, annotations_human=human)
print(f"corrected               {fixed.estimate:.3f} (SE {fixed.se:.3f}), "
      f"factor {fixed.correction_factor:.3f}")


# %% [markdown]
# ## When the errors follow the outcome

# %%
def audited_gap(y, label, truth, read, prob):
    """Difference in means between the true groups: labels for all rows,
    the truth for those read, with known probability `prob`."""
    y, label, truth = (np.asarray(v, float) for v in (y, label, truth))
    prob = np.broadcast_to(prob, len(y))
    fixed = label.copy()
    fixed[read] += (truth[read] - label[read]) / prob[read]  # what matters
    share, total, ybar = fixed.mean(), (fixed * y).mean(), y.mean()
    estimate = total / share - (ybar - total) / (1 - share)
    d_share, d_total, d_y = fixed - share, fixed * y - total, y - ybar
    influence = (d_total / share - total / share**2 * d_share
                 - (d_y - d_total) / (1 - share) - (ybar - total) / (1 - share) ** 2 * d_share)
    return estimate, influence.std(ddof=1) / np.sqrt(len(y))


def four_ways(seed, lean, reading=1_000):
    """Estimate and standard error of each approach in one sample."""
    a = postings([3510, seed], lean=lean)
    r = np.random.default_rng([3511, seed])
    n = len(a)
    read = r.random(n) < reading / n
    flagged = (a.label == 1).to_numpy()
    prob = np.where(flagged, min(1, reading / 2 / flagged.sum()), reading / 2 / (~flagged).sum())
    read_half = r.random(n) < prob
    c = sp.llm_annotator_correct(annotations_llm=a.label, outcome=a.wage,
                                 annotations_human=a.remote.where(read))
    return {"the label as data": gap(a.wage, a.label),
            "hand-read ads only": gap(a.wage[read], a.remote[read]),
            "divide by the factor": (c.estimate, c.se),
            "correct the averages": audited_gap(a.wage, a.label, a.remote, read, reading / n),
            "same, half on flagged ads":
                audited_gap(a.wage, a.label, a.remote, read_half, prob)}


def summary(lean, draws=200):
    rows = [(k, *v) for s in range(draws) for k, v in four_ways(s, lean).items()]
    t = pd.DataFrame(rows, columns=["approach", "estimate", "se"])
    t["covers"] = (t.estimate - 0.5).abs() < 1.96 * t.se
    g = t.groupby("approach", sort=False)
    return pd.DataFrame({"mean": g.estimate.mean(), "spread": g.estimate.std(),
                         "mean SE": g.se.mean(), "covers 0.50": g.covers.mean()}).round(3)


results = {lean: summary(lean) for lean in (0.0, 0.9)}
print("false alarms unrelated to the wage\n", results[0.0].to_string())
print("\nfalse alarms rise with the wage\n", results[0.9].to_string())

# %%
by_formula = (ads.label + np.where(read, (ads.remote - ads.label) / (1_000 / len(ads)), 0)).mean()
ppi = sp.ppi_mean(y=ads.remote[read], yhat=ads.label[read], yhat_unlabeled=ads.label[~read])
print(f"share remote: true {ads.remote.mean():.4f}, by the model's labels {ads.label.mean():.4f}")
print(f"corrected: by the formula {by_formula:.4f}, sp.ppi_mean {ppi.estimate:.4f} (SE {ppi.se:.4f})")

# %% [markdown]
# ### Read more where it matters

# %%
# Figure: The estimates from 200 samples under the two kinds of error.
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.3), sharey=True, sharex=True)
for ax, (lean, t) in zip(axes, results.items()):
    for i, (name, row) in enumerate(t[::-1].iterrows()):
        colour = BLUE if "averages" in name or "flagged" in name else MUTED if "hand" in name else ORANGE
        half = 1.96 * row["spread"]
        ax.plot([row["mean"] - half, row["mean"] + half], [i, i], color=colour, lw=1.8)
        ax.plot(row["mean"], i, "o", color=colour, ms=6)
    ax.axvline(0.5, color=INK, lw=1, ls="--")
    ax.set_title("errors unrelated to the wage" if lean == 0 else "errors rise with the wage",
                 fontsize=10, loc="left", color=INK)
    ax.set_xlabel("estimate (true effect 0.50)")
axes[0].set_yticks(range(5), ["same, half the reading\non flagged ads", "correct the averages",
                              "divide by the factor", "hand-read ads only", "the label as data"])
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Which model, which prompt

# %%
r = np.random.default_rng(3520)
n = 16_000
remote = (r.random(n) < 0.10).astype(float)
wage = 3 + r.normal(0, 0.5, n)
wage -= remote * gap(wage, remote)[0]                 # reading everything would show a gap of zero
z = (wage - 3) / 0.5

models = pd.DataFrame({"miss": r.uniform(0.05, 0.25, 5), "alarm": r.uniform(0.005, 0.03, 5),
                       "lean": r.normal(0, 0.35, 5)})
columns = []
for m in models.itertuples():
    for prompt in range(9):
        miss, alarm = m.miss * np.exp(r.normal(0, 0.2)), m.alarm * np.exp(r.normal(0, 0.2))
        lean = m.lean + r.normal(0, 0.25)
        hit = r.random(n) > np.clip(miss * (1 - lean * z), 0, 1)
        false = r.random(n) < np.clip(alarm * (1 + lean * z), 0, 1)
        columns.append(np.where(remote == 1, hit, false).astype(float))

first = columns[0] == 1
prob = np.where(first, 500 / first.sum(), 500 / (~first).sum())
read = r.random(n) < prob
rows = []
for label in columns:
    plug, audit = gap(wage, label), audited_gap(wage, label, remote, read, prob)
    rows.append({"accuracy": (label == remote).mean(), "plug": plug[0], "t_plug": plug[0] / plug[1],
                 "audit": audit[0], "t_audit": audit[0] / audit[1]})
many = pd.DataFrame(rows)
print(f"accuracy: {many.accuracy.min():.3f} to {many.accuracy.max():.3f}")
print(f"labels as data: estimates {many.plug.min():.2f} to {many.plug.max():.2f}")
print(f"  of 45, {(many.t_plug > 1.96).sum()} significantly positive, "
      f"{(many.t_plug < -1.96).sum()} significantly negative")
print(f"after the audit: estimates {many.audit.min():.2f} to {many.audit.max():.2f}, "
      f"{(many.t_audit.abs() > 1.96).sum()} of 45 significant")

# %%
# Figure: Forty-five labellings of the same advertisements, when the true gap is zero.
fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.0), sharey=True)
for ax, col, title in zip(axes, ("t_plug", "t_audit"), ("labels used as data", "corrected with one audit")):
    t = np.sort(many[col])
    ax.axhspan(-1.96, 1.96, color=MUTED, alpha=0.12, lw=0)
    ax.axhline(0, color=INK, lw=0.8)
    ax.scatter(range(1, 46), t, s=16, color=np.where(np.abs(t) > 1.96, ORANGE, BLUE))
    ax.set_title(title, fontsize=10, loc="left", color=INK)
    ax.set_xlabel("labelling, sorted")
axes[0].set_ylabel("t-statistic (true gap: 0)")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The text as a confounder

# %%
STRONG, WEAK = ["led", "managed", "designed", "certified"], ["assisted", "helped", "attended", "filed"]
OTHER = ["team", "project", "office", "client", "report", "budget", "school", "store", "data", "sales"]

def letters(seed, course_changes_style=False, n=3_000):
    r = np.random.default_rng(seed)
    if course_changes_style:                         # the course teaches people to write
        course = r.random(n) < 0.5
        strong = r.random(n) < np.where(course, 0.8, 0.3)
    else:                                            # good writers choose the course
        strong = r.random(n) < 0.5
        course = r.random(n) < np.where(strong, 0.7, 0.3)
    text = [" ".join(r.permutation([*r.choice(STRONG if s else WEAK, 3), *r.choice(OTHER, 5)]))
            for s in strong]
    score = 10 + 1.0 * course + 2.0 * strong + r.normal(0, 1.5, n)
    return pd.DataFrame({"text": text, "course": course.astype(float), "score": score})


def adjusted(frame, columns):
    return sp.text_treatment_effect(frame, text_col="text", outcome="score", treatment="course",
                                    n_components=columns)


print(letters([3530, 0]).text.iloc[0], "\n")
rows = []
for s in range(20):
    chosen = letters([3530, s])
    est, se = gap(chosen.score, chosen.course)
    rows.append(("no adjustment", est, se))
    for k in (4, 256, 1024):
        t = adjusted(chosen, k)
        rows.append((f"adjusted, {k} columns", t.estimate, t.se))
t = pd.DataFrame(rows, columns=["", "mean estimate", "mean SE"])
print(t.groupby("", sort=False).mean().round(2).to_string())

# %%
taught = letters(3531, course_changes_style=True)
t = adjusted(taught, 1024)
print("no adjustment            %.2f (SE %.2f)" % gap(taught.score, taught.course))
print(f"adjusted for the text    {t.estimate:.2f} (SE {t.se:.2f})")

# %% [markdown]
# ## Forecasting, or reciting

# %%
r = np.random.default_rng(3540)
n = 6_000
year = r.integers(2016, 2026, n)
happened = r.random(n) < 0.5
reasoned = np.where(r.random(n) < 0.60, happened, ~happened)       # skill: right 60% of the time
remembers = (year <= 2022) & (r.random(n) < 0.70)                  # has read about 70% of past events
answer = np.where(remembers, happened, reasoned)
events = pd.DataFrame({"year": year, "right": answer == happened})
print(events.groupby("year").right.mean().round(2).to_string())
print(f"\nright, up to 2022: {events.right[year <= 2022].mean():.2f}   after: {events.right[year > 2022].mean():.2f}")

# %%
n = 4_000
skill, course = r.normal(size=n), r.integers(0, 2, n).astype(float)
earned = 20 + 2 * course + 3 * skill + r.normal(0, 4, n)
rows = []
for leak in (0.0, 0.25, 0.50, 0.75):
    honest = 20 + 3 * skill + r.normal(0, 1.5, n)
    predicted = (1 - leak) * honest + leak * earned
    f = sp.regress("earned ~ course + predicted",
                   pd.DataFrame({"earned": earned, "course": course, "predicted": predicted}))
    rows.append({"share leaked": leak, "correlation with outcome": np.corrcoef(predicted, earned)[0, 1],
                 "effect of the course": f.params["course"], "SE": f.std_errors["course"]})
pd.DataFrame(rows).set_index("share leaked").round(2)


# %% [markdown]
# ## Simulated respondents

# %%
def survey(seed, people=600, simulated=20_000, twin_noise=0.25):
    r = np.random.default_rng(seed)
    m = people + simulated
    view = r.normal(size=m)                                       # what the profile says about a person
    person = (view + r.normal(0, 0.7, m) > -0.6).astype(float)
    twin = (view + r.normal(0, twin_noise, m) > -1.07).astype(float)
    return person[:people], twin[:people], twin[people:], person.mean()

rows = []
for kind, noise in {"twins that follow the profile": 0.25, "twins that ignore it": 20.0}.items():
    for s in range(200):
        person, twin, extra, truth = survey([3550, s], twin_noise=noise)
        ppi = sp.ppi_mean(y=person, yhat=twin, yhat_unlabeled=extra)
        rows.append({"simulated replies": kind, "people only": person.mean(), "replies only": extra.mean(),
                     "both": ppi.estimate, "SE, people only": person.std(ddof=1) / np.sqrt(len(person)),
                     "SE, both": ppi.se})
print(f"true share {truth:.3f}\n")
print(pd.DataFrame(rows).groupby("simulated replies", sort=False).mean().round(3).T.to_string())

# %% [markdown]
# ## A model as the estimator

# %% [markdown]
# ## Asking an agent for a column

# %% [markdown]
# ### Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: the same model, a rarer thing
#
# A model misses 20 per cent of hostile posts and flags 2 per cent of the
# others by mistake. You have 100,000 posts.
#
# \(a\) On platform A, 20 per cent of posts are hostile. Fill in the table of
# labels against the truth. What share of flagged posts is hostile, and what
# share of an effect survives when the label is used as the treatment? (b) The same
# on platform B, where 1 per cent are hostile. (c) A colleague compares the
# effect of hostile posts on the two platforms, finds it four times larger on A
# and proposes an explanation. What do you say?

# %% [markdown]
# ### By hand: the repaired label
#
# A model's label for an advertisement is $\hat D = 1$, the truth is $D = 0$, and it
# is read with probability $\pi = 0.25$.
#
# \(a\) What are the two possible values of $\tilde D$, and what is its mean over
# the draw of the audit? (b) What is its variance, for general $\pi$? (c) What
# is the variance for an advertisement whose label is right? (d) Use (b) and (c) to say
# which advertisements should be read more often, and why reading half of the flagged
# ones helped so much in the chapter.

# %% [markdown]
# ### Compute: how to spend a thousand readings
#
# The chapter put half of the reading on flagged advertisements. (a) With
# `postings` and `audited_gap`, try shares of 5, 20, 40, 60, 80 and 95 per cent
# of the 1,000 readings on flagged ones, with 150 samples each and
# `lean=0.9`, and report the spread of the estimates. (b) Why does it get worse
# again at the far end?

# %%
rows = []
for on_flagged in (0.05, 0.20, 0.40, 0.60, 0.80, 0.95):
    est = []
    for s in range(150):
        a = postings([3560, s], lean=0.9)
        r = np.random.default_rng([3561, s])
        f = (a.label == 1).to_numpy()
        p = np.where(f, min(1, on_flagged * 1_000 / f.sum()), (1 - on_flagged) * 1_000 / (~f).sum())
        est.append(audited_gap(a.wage, a.label, a.remote, r.random(len(a)) < p, p)[0])
    rows.append({"share on flagged ads": on_flagged, "mean": np.mean(est), "spread": np.std(est, ddof=1)})
pd.DataFrame(rows).set_index("share on flagged ads").round(3)

# %% [markdown]
# ### Compute: what the audit shows before any estimate
#
# Before correcting anything, an audit can show *whether* the errors follow the
# outcome. (a) Draw `postings(3570, lean=0.9)` and, since this is a simulation, use the
# truth for every row. Compare the mean wage of ordinary jobs flagged by mistake with that of
# ordinary jobs not flagged, and the mean wage of remote jobs found with that of remote jobs missed.
# Which of the two comparisons would a real audit estimate badly, and why? (b) What would you see if the errors had nothing to
# do with the wage? (c) Why is a table of accuracy by wage tercile less useful?

# %%
a = postings(3570, lean=0.9)
tercile = pd.qcut(a.wage, 3, labels=["low wage", "middle", "high wage"])
ordinary = a[a.remote == 0]
print("mean wage, ordinary jobs: not flagged %.2f, flagged by mistake %.2f" % (
    ordinary.wage[ordinary.label == 0].mean(), ordinary.wage[ordinary.label == 1].mean()))
print("mean wage, remote jobs:   found %.2f, missed %.2f\n" % (
    a.wage[(a.remote == 1) & (a.label == 1)].mean(), a.wage[(a.remote == 1) & (a.label == 0)].mean()))
print(pd.DataFrame({
    "accuracy": (a.label == a.remote).groupby(tercile, observed=True).mean(),
    "false alarm rate": ordinary.label.groupby(tercile, observed=True).mean()}).round(4).to_string())


# %% [markdown]
# ### Simulation: choosing the prompt that works
#
# An analyst has $k$ prompts, tries them all with the true gap at zero, and
# reports the one with the largest t-statistic. Every labeller is 97 per cent
# accurate and its errors lean at random, with `lean` drawn from a normal
# distribution with standard deviation 0.3. (a) Write the simulation for $k = 1, 3, 9$, with 10 per cent of jobs
# remote, a miss rate of 0.15 and a false alarm rate of 0.015. How often is the
# reported result significantly positive? (b) How often would it be if errors
# did not lean at all?

# %%
def best_of(k, spread, seed, n=8_000):
    r = np.random.default_rng(seed)
    remote, z = r.random(n) < 0.10, r.normal(size=n)
    best = -np.inf
    for _ in range(k):
        lean = r.normal(0, spread) if spread else 0.0
        label = np.where(remote, r.random(n) > 0.15, r.random(n) < np.clip(0.015 * (1 + lean * z), 0, 1))
        g, se = gap(z, label.astype(int))
        best = max(best, g / se)
    return best > 1.96

pd.DataFrame({f"{k} prompts": {("errors lean" if s else "errors do not lean"):
              np.mean([best_of(k, s, [3580, k, i]) for i in range(300)]) for s in (0.3, 0.0)}
              for k in (1, 3, 9)}).round(3)

# %% [markdown]
# ### Compute: how good must a twin be?
#
# In the cell on simulated twins, set `twin_noise` to 0, 0.25, 0.5, 1, 2 and
# 4. (a) For each, report the correlation between person and twin among the 600 and the
# standard error of the combined estimate relative to people alone. (b) Into how many
# extra real interviews does the best case translate? (c) What does that say
# about replacing a survey?

# %%
rows = []
for noise in (0, 0.25, 0.5, 1, 2, 4):
    keep = []
    for s in range(100):
        person, twin, extra, _ = survey([3590, s], twin_noise=noise)
        ratio = sp.ppi_mean(y=person, yhat=twin, yhat_unlabeled=extra).se / (person.std(ddof=1) / 600**0.5)
        keep.append((np.corrcoef(person, twin)[0, 1], ratio))
    c, q = np.mean(keep, axis=0)
    rows.append({"twin_noise": noise, "correlation": c, "relative SE": q, "worth": 600 / q**2})
pd.DataFrame(rows).set_index("twin_noise").round({"correlation": 2, "relative SE": 2, "worth": 0})

# %% [markdown]
# ### Agent: a column with an audit
#
# Pick any public set of short texts with at least 2,000 items: product reviews,
# petitions, abstracts. Choose something rare to measure in it and an outcome
# that is already in the file. (a) Write the definition and the brief from the
# last section for it. (b) Have an agent make the labels and draw the audit, and
# read 200 items yourself without looking at the labels. (c) Report the two
# error rates, the plain estimate and the corrected one. (d) Read the
# transcript. Did the agent load the outcome before the labels were fixed? Did
# it offer to do the audit for you?
