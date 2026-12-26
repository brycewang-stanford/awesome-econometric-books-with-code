# %% [markdown]
# # Chapter 32. Tables, Replication and Cross-Checks Against Stata
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Tables, Replication and Cross-Checks Against Stata](https://brycewang-stanford.github.io/statspai-book/chapters/32-tables-replication.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/32-tables-replication.ipynb)

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# castle = sp.load_dataset("castle_doctrine")
# model, by_state = "l_homicide ~ post | sid + year", {"CRV1": "sid"}
# m1 = sp.feols(model, castle, vcov=by_state)
# m2 = sp.feols(model, castle, vcov=by_state, weights="popwt")
# print(sp.regtable(m1, m2, keep=["post"], coef_labels={"post": "Self-defence law"},
#                   model_labels=["Unweighted", "By population"], stats=["N"]))
# print(f"column 2 in full: {m2.params['post']:.9f} ({m2.std_errors['post']:.9f})")
# ```

# %%
import json
import os
import tempfile
import textwrap
import warnings
import zipfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp

warnings.filterwarnings("ignore")
BLUE, ORANGE, INK, MUTED, GREEN = "#257de0", "#f47230", "#1c2333", "#666666", "#2a9d6f"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})

# %% [markdown]
# ## Publication tables: sp.regtable and esttab

# %%
castle = sp.load_dataset("castle_doctrine")
print(f"{len(castle)} rows: {castle.state.nunique()} states, {int(castle.year.min())} to {int(castle.year.max())}; "
      f"{castle.groupby('state').post.max().sum():.0f} states adopt")

CONTROLS = ["l_police", "unemployrt", "poverty", "l_income", "l_prisoner", "l_lagprisoner",
            "blackm_15_24", "whitem_15_24", "blackm_25_44", "whitem_25_44", "l_exp_subsidy", "l_exp_pubwelfare"]
by_state = {"CRV1": "sid"}
m1 = sp.feols("l_homicide ~ post | sid + year", data=castle, vcov=by_state)
m2 = sp.feols("l_homicide ~ post | sid + year", data=castle, weights="popwt", vcov=by_state)
m3 = sp.feols(f"l_homicide ~ post + {' + '.join(CONTROLS)} | sid + year", data=castle, weights="popwt", vcov=by_state)

# %% [markdown]
# ### What a table has to say

# %%
table = sp.regtable(
    m1, m2, m3,
    keep=["post"], coef_labels={"post": "Castle doctrine law"},
    add_rows={"Population weights": ["", "Yes", "Yes"], "Time-varying controls": ["", "", "Yes"]},
    title="Castle doctrine laws and log homicide rate",
    notes=["Standard errors are clustered by state."],
)
print(table)

# %% [markdown]
# ### One table, several formats

# %%
print(table.to_latex())


# %% [markdown]
# ### Several outcomes, placebos and journal styles

# %%
def twfe(outcome):
    return [sp.feols(f"{outcome} ~ post | sid + year", data=castle, vcov=by_state),
            sp.feols(f"{outcome} ~ post | sid + year", data=castle, weights="popwt", vcov=by_state)]

outcomes = sp.regtable(
    *twfe("l_homicide"), *twfe("l_larceny"), *twfe("l_motor"),
    column_spanners=[("Homicide", 2), ("Larceny", 2), ("Motor vehicle theft", 2)],
    model_labels=["Unweighted", "Weighted"] * 3,
    keep=["post"], coef_labels={"post": "Castle doctrine law"}, stats=["N"],
)
print(outcomes)

# %%
bundle = sp.paper_tables(main=[m1, m2, m3], placebo=twfe("l_larceny") + twfe("l_motor"), template="aer",
                         keep=["post"], coef_labels={"post": "Castle doctrine law"})
print("templates:", ", ".join(sp.PAPER_TABLE_TEMPLATES))
print(bundle.to_text()[:900])

# %% [markdown]
# ### The Stata and R counterparts

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# castle.to_stata("castle.dta", write_index=False)
# ```

# %%
print(sp.regtable(m1, m2, m3, keep=["post"], coef_labels={"post": "Castle doctrine law"}, stats=["N", "r2"]))

# %% [markdown]
# *Stata:*
#
# ```stata
# local ctrl l_police unemployrt poverty l_income l_prisoner l_lagprisoner ///
#     blackm_15_24 whitem_15_24 blackm_25_44 whitem_25_44 l_exp_subsidy l_exp_pubwelfare
# eststo clear
# quietly eststo: reghdfe l_homicide post, absorb(sid year) vce(cluster sid)
# quietly eststo: reghdfe l_homicide post [aweight=popwt], absorb(sid year) vce(cluster sid)
# quietly eststo: reghdfe l_homicide post `ctrl' [aweight=popwt], absorb(sid year) vce(cluster sid)
# esttab, keep(post) se b(3) star(* 0.10 ** 0.05 *** 0.01) ///
#     coeflabels(post "Castle doctrine law") stats(N r2, fmt(0 3) labels("N" "R-squared")) nomtitles
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# estimates store m1    // after each reghdfe, as above
# etable, estimates(m1 m2 m3) keep(post) ///
#     cstat(_r_b, nformat(%9.3f)) cstat(_r_se, nformat(%9.3f) sformat("(%s)")) ///
#     mstat(N) showstars showstarsnote stars(.10 "*" .05 "**" .01 "***")
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(haven)
# library(fixest)
#
# castle <- as.data.frame(read_dta("castle.dta"))
# ctrl <- c("l_police", "unemployrt", "poverty", "l_income", "l_prisoner", "l_lagprisoner",
#           "blackm_15_24", "whitem_15_24", "blackm_25_44", "whitem_25_44",
#           "l_exp_subsidy", "l_exp_pubwelfare")
# m1 <- feols(l_homicide ~ post | sid + year, data = castle, cluster = ~sid)
# m2 <- feols(l_homicide ~ post | sid + year, data = castle, weights = ~popwt, cluster = ~sid)
# m3 <- feols(l_homicide ~ post + .[ctrl] | sid + year, data = castle, weights = ~popwt, cluster = ~sid)
#
# etable(m1, m2, m3, keep = "Castle", dict = c(post = "Castle doctrine law"),
#        digits = "r3", digits.stats = "r3", fitstat = ~ n + r2,
#        signif.code = c("***" = 0.01, "**" = 0.05, "*" = 0.10))
# ```

# %% [markdown]
# ### Stars

# %% [markdown]
# ## Figures from results

# %%
# Figure: The estimated effect of castle doctrine laws on the log homicide rate in the three specifications of the table, with 95 per cent confidence intervals.
fig, ax = sp.coefplot(m1, m2, m3, model_names=["unweighted", "weighted", "weighted, controls"],
                      variables=["post"], figsize=(7.2, 2.6), colors=[MUTED, BLUE, ORANGE])
ax.set_yticklabels(["Castle doctrine law"])
ax.set_xlabel("effect on log homicide rate")
ax.set_title("")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8.5)
fig.tight_layout()
plt.show()

# %%
# Figure: Event study from the Callaway and Sant'Anna estimator on the mpdta replica: average effects on log county employment by years since the minimum wage rose, wi...
mp = sp.load_dataset("mpdta")
cs = sp.callaway_santanna(mp, y="lemp", g="first_treat", t="year", i="countyreal")
dynamic = sp.aggte(cs, type="dynamic")
es = dynamic.detail

fig, ax = plt.subplots(figsize=(6.2, 3.1))
colors = np.where(es.relative_time < 0, MUTED, BLUE)
ax.vlines(es.relative_time, es.ci_lower, es.ci_upper, color=colors, lw=2)
ax.scatter(es.relative_time, es.att, color=colors, zorder=3)
ax.axhline(0, color=INK, lw=0.8)
ax.axvline(-0.5, color=MUTED, lw=0.8, ls=":")
ax.set_xlabel("years since the minimum wage rose"); ax.set_ylabel("effect on log employment")
fig.tight_layout()
plt.show()

# %%
es.round(4)

# %% [markdown]
# ## Running the same model in Stata with stata-code

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# for m in (m1, m2, m3):
#     print(f"{m.params['post']:.9f}  {m.std_errors['post']:.9f}")
# ```

# %% [markdown]
# *Stata:*
#
# ```stata
# use castle.dta, clear
# local ctrl l_police unemployrt poverty l_income l_prisoner l_lagprisoner ///
#     blackm_15_24 whitem_15_24 blackm_25_44 whitem_25_44 l_exp_subsidy l_exp_pubwelfare
# quietly reghdfe l_homicide post, absorb(sid year) vce(cluster sid)
# estimates store m1
# quietly reghdfe l_homicide post [aweight=popwt], absorb(sid year) vce(cluster sid)
# estimates store m2
# quietly reghdfe l_homicide post `ctrl' [aweight=popwt], absorb(sid year) vce(cluster sid)
# estimates store m3
# estimates table m1 m2 m3, keep(post) b(%12.9f) se(%12.9f)
# ```

# %% [markdown]
# *R:*
#
# ```r
# for (m in list(m1, m2, m3)) cat(sprintf("%.9f  %.9f\n", coef(m)["post"], se(m)["post"]))
# ```

# %%
stata = {"unweighted": (0.069398434, 0.055859636),
         "weighted": (0.075533245, 0.033193607),
         "weighted, controls": (0.079634890, 0.030875582)}
rows = []
for (label, (b_stata, se_stata)), m in zip(stata.items(), (m1, m2, m3)):
    b, se = m.params["post"], m.std_errors["post"]
    rows.append({"model": label, "StatsPAI estimate": b, "Stata estimate": b_stata,
                 "relative difference": abs(b - b_stata) / abs(b_stata),
                 "StatsPAI s.e.": se, "Stata s.e.": se_stata,
                 "relative difference, s.e.": abs(se - se_stata) / se_stata})
pd.DataFrame(rows).set_index("model").style.format(
    {c: "{:.9f}" for c in ("StatsPAI estimate", "Stata estimate", "StatsPAI s.e.", "Stata s.e.")}
    | {"relative difference": "{:.1e}", "relative difference, s.e.": "{:.1e}"})

# %% [markdown]
# ## How StatsPAI is checked: evidence tiers T1 to T4

# %%
for name in ("feols", "ivreg", "callaway_santanna", "rdrobust", "causal_survival", "regtable"):
    print(sp.parity_status(name))

# %%
# Figure: Evidence attached to the estimator functions and other registered names of StatsPAI 1.64.0, by grade.
summary = sp.parity_summary()
grades = [("bit-exact", "matches reference software, error ≤ 1e-6", BLUE), ("aligned", "matches within a documented looser tolerance", BLUE),
          ("analytical-only", "recovers a known truth; no reference software", GREEN),
          ("external-replication", "reproduces published numbers", GREEN), ("unverified", "no numerical evidence yet", MUTED)]
fig, ax = plt.subplots(figsize=(6.8, 2.7))
for i, (key, label, color) in enumerate(grades[::-1]):
    n = summary["by_status"][key]
    ax.barh(i, n, color=color, height=0.62)
    ax.text(n + 8, i, str(n), va="center", fontsize=9, color=INK)
ax.set_yticks(range(5)); ax.set_yticklabels([g[1] for g in grades[::-1]], fontsize=8.5)
ax.set_xlabel("registered names"); ax.set_xlim(0, 990)
fig.tight_layout()
plt.show()

est = summary["denominators"]["estimator"]
print(f"StatsPAI {sp.__version__}: of {est['total']:,} estimator functions, {est['cross_language']} have been compared with "
      f"other software ({est['cross_language_fraction']:.0%}); {est['verified']:,} have some numerical evidence.")

# %%
scope = sp.validation_scope(m2)
print("configuration:", scope["configuration"])
print("status:", scope["status"])
for output, info in scope["outputs"].items():
    for ev in info["evidence"]:
        print(f"  {output:>8} [{ev['kind']}] {ev['compares']}")
        print(f"           {ev['artifact']}")

# %% [markdown]
# ## When StatsPAI and Stata disagree

# %% [markdown]
# ### Same estimator, different coding: 0.110 or 0.019

# %%
rows = []
for label, shift in [("first treated year = effyear", 0), ("first treated year = effyear + 1", 1)]:
    d = castle.assign(g=np.where(castle.effyear.notna(), castle.effyear + shift, 0).astype(int))
    att = sp.aggte(sp.callaway_santanna(d, y="l_homicide", g="g", t="year", i="sid"), type="simple")
    rows.append({"coding": label, "ATT": att.estimate, "s.e.": att.se})
pd.DataFrame(rows).set_index("coding").style.format("{:.7f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# use castle.dta, clear
# generate g0 = cond(missing(effyear), 0, effyear)
# generate g1 = cond(missing(effyear), 0, effyear + 1)
# quietly csdid l_homicide, ivar(sid) time(year) gvar(g0) method(dripw)
# estat simple
# quietly csdid l_homicide, ivar(sid) time(year) gvar(g1) method(dripw)
# estat simple
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(did)
#
# for (shift in 0:1) {
#   castle$g <- ifelse(is.na(castle$effyear), 0, castle$effyear + shift)
#   gt <- att_gt(yname = "l_homicide", tname = "year", idname = "sid", gname = "g",
#                data = castle, est_method = "dr", bstrap = FALSE, cband = FALSE)
#   att <- aggte(gt, type = "simple")
#   cat(sprintf("effyear + %d:  ATT %.7f  se %.7f\n", shift, att$overall.att, att$overall.se))
# }
# ```

# %%
# Figure: The same data and estimator under the two codings: event-study estimates of the effect on the log homicide rate, with 95 per cent intervals.
es_coding = {}
for label, shift in [("first treated year = effyear", 0), ("first treated year = effyear + 1", 1)]:
    d_shift = castle.assign(g=np.where(castle.effyear.notna(), castle.effyear + shift, 0).astype(int))
    dyn_shift = sp.aggte(sp.callaway_santanna(d_shift, y="l_homicide", g="g", t="year", i="sid"), type="dynamic").detail
    es_coding[label] = dyn_shift[dyn_shift.relative_time.between(-5, 4 - shift)]

fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.2), sharey=True)
for ax, (label, e), shift in zip(axes, es_coding.items(), (0, 1)):
    tone = np.where(e.relative_time < 0, MUTED, BLUE)
    ax.vlines(e.relative_time, e.ci_lower, e.ci_upper, color=tone, lw=2)
    ax.scatter(e.relative_time, e.att, color=tone, zorder=3)
    ax.scatter([-1], [0], facecolor="white", edgecolor=INK, zorder=4)                   # the baseline year
    adoption = e[e.relative_time == (0 if shift == 0 else -2)].iloc[0]                  # the calendar year effyear
    ax.scatter([adoption.relative_time], [adoption.att], s=150, facecolor="none", edgecolor=ORANGE, lw=1.8, zorder=5)
    ax.annotate(f"the adoption year\n{adoption.att:+.3f}", (adoption.relative_time, adoption.att),
                xytext=(adoption.relative_time + (-0.4 if shift == 0 else 0.4), 0.215 if shift == 0 else -0.215),
                ha="right" if shift == 0 else "left", va="center", fontsize=8.5, color=ORANGE,
                arrowprops={"arrowstyle": "-", "color": ORANGE, "lw": 0.8})
    ax.axhline(0, color=INK, lw=0.8)
    ax.axvline(-0.5, color=MUTED, lw=0.8, ls=":")
    ax.set_title(label, fontsize=9.5, color=INK, loc="left")
    ax.set_xlabel("years since the coded first treated year")
    ax.set_xticks(range(-5, 5))
axes[0].set_ylabel("effect on log homicide rate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Same estimate, different standard error

# %%
card = sp.load_dataset("card_1995")
IV = "lwage ~ exper + expersq + black + south + smsa + (educ ~ nearc4)"
fits = {
    "sp.ivreg, default": sp.ivreg(IV, data=card),
    "sp.ivreg, small=False": sp.ivreg(IV, data=card, small=False),
    "sp.ivreg, robust='hc1'": sp.ivreg(IV, data=card, robust="hc1"),
    "sp.ivreg, robust='hc0'": sp.ivreg(IV, data=card, robust="hc0"),
}
ours = pd.DataFrame({k: {"return to schooling": v.params["educ"], "s.e.": v.std_errors["educ"]} for k, v in fits.items()}).T
ours.style.format("{:.7f}")

# %% [markdown]
# *Stata:*
#
# ```stata
# * written from Python with card.to_stata("card.dta", write_index=False)
# use card.dta, clear
# ivregress 2sls lwage exper expersq black south smsa (educ = nearc4)
# ivregress 2sls lwage exper expersq black south smsa (educ = nearc4), small
# ivregress 2sls lwage exper expersq black south smsa (educ = nearc4), vce(robust)
# ```

# %% [markdown]
# *R:*
#
# ```r
# library(ivreg)
# library(sandwich)
#
# card <- as.data.frame(read_dta("card.dta"))
# iv <- ivreg(lwage ~ exper + expersq + black + south + smsa | educ | nearc4, data = card)
# n <- nobs(iv); k <- length(coef(iv))
# se <- function(V) sqrt(V["educ", "educ"])
# c("vcov(iv)" = se(vcov(iv)), "times (n - k) / n" = se(vcov(iv) * (n - k) / n),
#   HC0 = se(vcovHC(iv, type = "HC0")), HC1 = se(vcovHC(iv, type = "HC1")))
# ```

# %%
# Figure: How far apart two programs can be from convention alone, against the number of clusters, for a panel with eleven periods per cluster like the castle data.
from scipy import stats as sps

G_grid = np.arange(5, 101)
n_grid = 11 * G_grid                                              # eleven years per cluster
convention_gaps = {
    "t with G − 1 against normal (interval width)": (sps.t.ppf(0.975, G_grid - 1) / sps.norm.ppf(0.975), ORANGE, 0.7),
    "absorbed effects counted in k, or not": (np.sqrt((n_grid - 12) / (n_grid - (G_grid + 11))), BLUE, 0.7),
    "factor G / (G − 1) applied, or not": (np.sqrt(G_grid / (G_grid - 1)), GREEN, -1.9),
}
fig, ax = plt.subplots(figsize=(6.8, 3.3))
for label, (ratio, color, nudge) in convention_gaps.items():
    gap_pct = 100 * (ratio - 1)
    ax.plot(G_grid, gap_pct, color=color, lw=2, label=label)
    ax.scatter([50], [gap_pct[G_grid == 50][0]], color=color, zorder=3)
    ax.text(52, gap_pct[G_grid == 50][0] + nudge, f"{gap_pct[G_grid == 50][0]:.1f}%", fontsize=8.5, color=color)
ax.axvline(50, color=MUTED, lw=0.8, ls=":")
ax.set_xlabel("clusters, G")
ax.set_ylabel("gap between two conventions, per cent")
ax.set_ylim(-1.5, 32)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
fig.tight_layout()
plt.show()

print(pd.DataFrame({short: 100 * (ratio[np.isin(G_grid, [6, 10, 20, 50, 100])] - 1)
                    for short, (ratio, _, _) in zip(("t against normal", "absorbed effects", "G / (G − 1)"), convention_gaps.values())},
                   index=pd.Index([6, 10, 20, 50, 100], name="clusters")).round(1).to_string())

# %% [markdown]
# ### The usual suspects

# %%
# Figure: Six gaps from this chapter, as the relative difference between two numbers, on a logarithmic axis.
se_gap = lambda a, b: abs(a / b - 1)
castle_pairs = list(zip(stata.values(), (m1, m2, m3)))
gap_rows = [
    ("castle, estimates: sp.feols, reghdfe", max(se_gap(m.params["post"], b) for (b, _), m in castle_pairs), MUTED),
    ("castle, clustered s.e.: sp.feols, reghdfe", max(se_gap(m.std_errors["post"], s) for (_, s), m in castle_pairs), MUTED),
    ("Card, s.e.: divide by n − k, by n", se_gap(fits["sp.ivreg, default"].std_errors["educ"], fits["sp.ivreg, small=False"].std_errors["educ"]), BLUE),
    ("castle, interval: t with 49 df, normal", se_gap(sps.t.ppf(0.975, 49), sps.norm.ppf(0.975)), BLUE),
    ("castle, clustered s.e.: absorbed effects counted, not", se_gap(np.sqrt((550 - 12) / (550 - 61)), 1), BLUE),
    ("castle, effect: law year, year after", se_gap(*[sp.aggte(sp.callaway_santanna(
        castle.assign(g=np.where(castle.effyear.notna(), castle.effyear + shift, 0).astype(int)),
        y="l_homicide", g="g", t="year", i="sid"), type="simple").estimate for shift in (1, 0)]), ORANGE),
]
fig, ax = plt.subplots(figsize=(7.8, 3.1))
for i, (label, gap, colour) in enumerate(gap_rows[::-1]):
    ax.plot([1e-9, gap], [i, i], color="#dddddd", lw=1.2, zorder=1)
    ax.scatter([gap], [i], color=colour, s=45, zorder=3)
    ax.text(gap * 1.7, i, f"{gap:.0e}" if gap < 1e-4 else f"{gap:.1%}", va="center", fontsize=8.5, color=colour)
ax.set_xscale("log"); ax.set_xlim(1e-9, 40)
ax.set_yticks(range(6)); ax.set_yticklabels([r[0] for r in gap_rows[::-1]], fontsize=8.5)
ax.set_ylim(-0.6, 6.4)
for x, label, colour in ((2e-8, "printed digits", MUTED), (2e-3, "a convention", BLUE), (1.2, "another question", ORANGE)):
    ax.text(x, 5.95, label, ha="center", fontsize=9, color=colour)
ax.set_xticks([1e-8, 1e-6, 1e-4, 1e-2, 1]); ax.set_xticklabels(["$10^{-8}$", "$10^{-6}$", "0.01%", "1%", "100%"])
ax.set_xlabel("relative difference between the two numbers")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Citing the methods you used: sp.bibtex

# %%
print(cs.cite())

# %%
keys = [sp.bib_for(cs)["key"]]
print(keys)
print(sp.bibtex(keys))

# %%
print(m1.cite())
try:
    sp.bibtex(["wooldridge2010panel"])
except KeyError as err:
    print(str(err)[:260])

# %% [markdown]
# ## A replication package from day one

# %%
# Figure: How a number gets from the raw data to a reader.
chain = [("raw data", "read-only;\nsource and date\nrecorded"), ("analysis file", "its hash,\nin a manifest"),
         ("fitted model", "the same file\nin a second\nprogram"), ("table and text", "no number\ntyped"),
         ("archive", "unpack, rerun,\ncompare")]
links = ["cleaning\nscript", "estimation\ncall", "sp.regtable", "sp.replication_pack"]
fig, ax = plt.subplots(figsize=(7.8, 2.4))
for i, (box, check) in enumerate(chain):
    ax.text(2 * i, 1, box, ha="center", va="center", fontsize=9.5, color=INK,
            bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor=INK, lw=1.1))
    ax.plot([2 * i, 2 * i], [0.62, 0.32], color=BLUE, lw=1, ls=":")
    ax.text(2 * i, 0.22, check, ha="center", va="top", fontsize=8.5, color=BLUE)
for i, link in enumerate(links):
    ax.annotate("", xy=(2 * i + 1.36, 1), xytext=(2 * i + 0.64, 1), arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.3))
    ax.text(2 * i + 1, 1.42, link, ha="center", va="bottom", fontsize=8, color=MUTED)
ax.set_xlim(-0.85, 8.85); ax.set_ylim(-0.55, 1.95)
ax.axis("off")
fig.tight_layout()
plt.show()

# %%
work = tempfile.mkdtemp()
script = textwrap.dedent('''
    import pandas as pd
    import statspai as sp

    df = pd.read_csv("data/dataset.csv")
    fit = sp.feols("l_homicide ~ post | sid + year", data=df, weights="popwt", vcov={"CRV1": "sid"})
    print(sp.regtable(fit, keep=["post"]))
''')
pack = sp.replication_pack(m2, os.path.join(work, "castle_pack.zip"), data=castle, code=script,
                           title="Castle doctrine and homicide: column 2", strict=True)
print(f"{os.path.basename(pack.output_path)}: {len(pack.warnings)} warnings")
for name in zipfile.ZipFile(pack.output_path).namelist():
    print("  ", name)

# %%
archive = zipfile.ZipFile(pack.output_path)
manifest = json.loads(archive.read("MANIFEST.json"))
print({k: manifest[k] for k in ("statspai_version", "python_version", "platform", "n_results_with_provenance")})
print(archive.read("results/results.json").decode()[:420])

# %% [markdown]
# ### A package that checks itself

# %%
verdict = sp.verify_replication_pack(pack.output_path)
print(verdict.summary())

# %%
broken = os.path.join(work, "unpacked")
archive.extractall(broken)
data_file = os.path.join(broken, "data", "dataset.csv")
d = pd.read_csv(data_file)
d.loc[0, "l_homicide"] += 0.5                      # one cell out of 15,950
d.to_csv(data_file, index=False)

import shutil
tampered = shutil.make_archive(os.path.join(work, "castle_pack_changed"), "zip", broken)
print(sp.verify_replication_pack(tampered).summary())

# %%
hash_rows = castle[castle.state == "Florida"].query("2002 <= year <= 2009")[["state", "year", "l_homicide", "post"]].astype({"post": int})
hash_csv = hash_rows.to_csv(index=False, float_format="%.4f", lineterminator="\n")
import hashlib

# %%
# Figure: What the verifier compares, for the archive as built and for the copy with one changed cell.
import hashlib

def hashes_now(path):
    """The verifier's first step, redone by hand: the SHA-256 of every file as it is in the archive now."""
    z = zipfile.ZipFile(path)
    return {f["path"]: hashlib.sha256(z.read(f["path"])).hexdigest() for f in manifest["files"]}

hash_recorded = {f["path"]: f["sha256"] for f in manifest["files"]}
packs_checked = {"as built": (hashes_now(pack.output_path), verdict),
                 "one cell changed": (hashes_now(tampered), sp.verify_replication_pack(tampered))}
steps_checked = list(hash_recorded) + ["the script runs", "estimate and s.e. match"]

fig, ax = plt.subplots(figsize=(7.8, 3.9))
ax.axis("off")
for x, name in zip((0.42, 0.72), packs_checked):
    ax.text(x, 0.6, f"archive {name}", fontsize=9, color=INK, va="bottom", weight="bold")
for r, step in enumerate(steps_checked):
    is_file = r < len(hash_recorded)
    y = -r - (0 if is_file else 0.5)
    ax.text(0, y, step, fontsize=9, color=INK, va="center", family="monospace" if is_file else None)
    for x, (now, v) in zip((0.42, 0.72), packs_checked.values()):
        if is_file:
            same = now[step] == hash_recorded[step]
            shown = (f"{now[step][:8]}… " if step == "data/dataset.csv" else "") + ("= recorded hash" if same else "≠ recorded")
            ax.text(x, y, shown, fontsize=8.5, va="center", color=GREEN if same else ORANGE, weight=None if same else "bold")
        elif "rerun" not in v:
            ax.text(x, y, "not reached", fontsize=8.5, va="center", color=MUTED, style="italic")
        elif step == "the script runs":
            ax.text(x, y, f"exit code {v['rerun']['returncode']}", fontsize=8.5, va="center", color=GREEN)
        else:
            ax.text(x, y, f"{v['comparison']['n_matched']} of {v['comparison']['n_packed']}, to {v['comparison']['rtol']:.0e}",
                    fontsize=8.5, va="center", color=GREEN)
ax.plot([0, 1], [-len(hash_recorded) + 0.25] * 2, color="#bbbbbb", lw=0.8)
ax.text(0, -len(steps_checked) - 0.6, "status", fontsize=9, va="center", color=INK)
for x, (now, v) in zip((0.42, 0.72), packs_checked.values()):
    ax.text(x, -len(steps_checked) - 0.6, v["status"].replace("_", " "), fontsize=9.5, va="center", weight="bold",
            color=GREEN if v["status"] == "verified" else ORANGE)
ax.set_xlim(0, 1.02); ax.set_ylim(-len(steps_checked) - 1.2, 1.3)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Meeting the AEA data and code policy

# %% [markdown]
# ## Checklist

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: name the convention from the gap
#
# \(a\) For column 1 of the castle doctrine table, `sp.feols` and `reghdfe`
# report a clustered standard error of 0.0559. A co-author's log shows the
# same coefficient with a standard error of 0.0586. There are $n = 550$
# observations and $G = 50$ states. The regression has 12 coefficients if the
# 49 state dummies are left out of the count and 61 if they are included.
# Compute $\sqrt{G/(G-1)}$, and $\sqrt{(n-1)/(n-k)}$ for $k = 12$ and for
# $k = 61$. Which difference in convention produces the gap? (b) In the Card
# regression two of the standard errors were 0.049176 and 0.049233, with
# $n = 3{,}010$. If one divides the residual variance by $n$ and the other by
# $n - k$, what is $k$? (c) Column 3 has an estimate of 0.07963 and a
# standard error of 0.03088. The two-sided 1 per cent critical value is 2.576
# for the normal distribution and 2.680 for $t$ with 49 degrees of freedom.
# How many stars does the estimate get under each, at thresholds of 0.10,
# 0.05 and 0.01?

# %% [markdown]
# ### Concept: which step of the search?
#
# A colleague ran "the same model" in Stata and in StatsPAI. For each
# symptom, say which of the six steps of the chapter's search order it points
# to, and what you would compare first.
#
# (a) Stata reports 528 observations and StatsPAI 550.
#
# (b) The coefficients agree to seven digits. The clustered standard errors
# differ by 5 per cent.
#
# (c) Coefficients and standard errors agree to seven digits. The 95 per cent
# intervals differ in the third decimal.
#
# (d) A Callaway–Sant'Anna estimate is 0.110 in one program and 0.019 in the
# other, on the same 550 rows.
#
# (e) Both programs print 0.076 (0.033) in their formatted tables, and the
# colleague concludes that they agree.
#
# (f) After the fix, the two programs agree to nine digits, and the colleague
# concludes that the estimate is right.

# %% [markdown]
# ### Compute: a table that answers the five questions
#
# The table of three outcomes in this chapter (`outcomes`) does not say what
# the outcome is measured in, how many clusters there are, or which columns
# are weighted by what. (a) Rebuild it with notes that answer the chapter's
# five questions, and take every number in the notes from the fitted models
# or the data, not from your memory of them. (b) Write a check that the
# coefficients and standard errors printed in the table are those of the
# models. (c) Write one sentence about column 2 in which every number is
# generated.

# %%
placebo_models = twfe("l_homicide") + twfe("l_larceny") + twfe("l_motor")
info = [m.model_info for m in placebo_models]
(G_states,) = {i["n_clusters"] for i in info}          # an error here means the columns differ in their clusters
notes = [
    "Each column regresses the log of a crime rate on an indicator for the",
    "years after a state's castle doctrine law took effect, with state and",
    f"year fixed effects: {castle.sid.nunique()} states, {int(castle.year.min())} to {int(castle.year.max())}.",
    f"Standard errors are clustered by state ({G_states} clusters); stars use t with {G_states - 1}",
    f"degrees of freedom. Weighted columns use state population ({info[1]['weights_name']}).",
]
full = sp.regtable(
    *placebo_models,
    column_spanners=[("Homicide", 2), ("Larceny", 2), ("Motor vehicle theft", 2)],
    model_labels=["Unweighted", "Weighted"] * 3,
    keep=["post"], coef_labels={"post": "Castle doctrine law"}, stats=["N"], notes=notes,
)
print(full)

# %%
shown = full.to_dataframe()
check = pd.DataFrame({
    "printed": shown.iloc[0].str.rstrip("*").astype(float).to_numpy(),
    "model": [m.params["post"] for m in placebo_models],
    "printed s.e.": shown.iloc[1].str.strip("()").astype(float).to_numpy(),
    "model s.e.": [m.std_errors["post"] for m in placebo_models],
}, index=pd.MultiIndex.from_product([["homicide", "larceny", "vehicle theft"], ["unweighted", "weighted"]]))
check["agree"] = (np.isclose(check["printed"], check["model"].round(4))
                  & np.isclose(check["printed s.e."], check["model s.e."].round(4)))
print(check.round(6))

b2, se2 = m2.params["post"], m2.std_errors["post"]
low, high = m2.conf_int().loc["post"]
print(f"\nWeighted by population, the estimate is {b2:.3f} (standard error {se2:.3f}; "
      f"95 per cent interval {low:.3f} to {high:.3f}).")

# %% [markdown]
# ### Compute: trace a five per cent gap
#
# The chapter says that for column 1 `areg` reports a standard error of
# 0.0586 where `reghdfe` and `sp.feols` report 0.0559. Reproduce both numbers
# in Python. Fit the regression of `l_homicide` on `post` with state and year
# dummies by least squares, compute the cluster sandwich by hand, and apply
# the factor $\frac{G}{G-1} \cdot \frac{n-1}{n-k}$ with the two values of
# $k$. Which of the two is right?

# %%
X = np.column_stack([castle.post.to_numpy(float),
                     pd.get_dummies(castle.sid, drop_first=True).to_numpy(float),
                     pd.get_dummies(castle.year, drop_first=True).to_numpy(float),
                     np.ones(len(castle))])
y_hom = castle.l_homicide.to_numpy()
bread = np.linalg.inv(X.T @ X)
beta = bread @ X.T @ y_hom
scores = pd.DataFrame(X * (y_hom - X @ beta)[:, None]).groupby(castle.sid.to_numpy()).sum().to_numpy()
se_plain = np.sqrt((bread @ scores.T @ scores @ bread)[0, 0])          # the sandwich with no small-sample factor

n_obs, k_all, G = len(castle), X.shape[1], castle.sid.nunique()
print(f"coefficient {beta[0]:.6f}; n = {n_obs}, G = {G}, coefficients {k_all}, of which {G - 1} state dummies")
print(f"{'no factor:':<35}{se_plain:.6f}")
for label, k in {"state effects not counted, k = 12:": k_all - (G - 1), "state effects counted, k = 61:": k_all}.items():
    print(f"{label:<35}{se_plain * np.sqrt(G / (G - 1) * (n_obs - 1) / (n_obs - k)):.6f}")
print(f"{'sp.feols:':<35}{m1.std_errors['post']:.6f}")

# %% [markdown]
# ### Compute: four answers to "when does treatment start?"
#
# The chapter coded the first treated year as `effyear` and as `effyear + 1`
# and got 0.110 and 0.019. Add two more codings to the comparison. In the
# first, the first treated year is the first calendar year in which the law
# was in force for at least half the year (use `cdl` in the adoption year).
# In the second, the first treated year is `effyear + 1` and the estimator is
# told to allow one year of anticipation (`anticipation=1`), which moves the
# baseline one year earlier. (a) Report the four overall ATTs. (b) Why is the
# fourth so close to the first? (c) Which coding should the paper use?

# %%
share_first = castle.sid.map(castle[castle.year == castle.effyear].set_index("sid").cdl)   # share of the adoption year under the law
adopts = castle.effyear.notna()
codings = {
    "effyear": (castle.effyear, 0),
    "effyear + 1": (castle.effyear + 1, 0),
    "first year at least half under the law": (castle.effyear + (share_first < 0.5), 0),
    "effyear + 1, one year of anticipation": (castle.effyear + 1, 1),
}
att_by_coding = {}
for label, (first_year, lead) in codings.items():
    d = castle.assign(g=np.where(adopts, first_year, 0).astype(int))
    att = sp.aggte(sp.callaway_santanna(d, y="l_homicide", g="g", t="year", i="sid", anticipation=lead), type="simple")
    att_by_coding[label] = {"ATT": att.estimate, "s.e.": att.se, "p": att.pvalue}
print(pd.DataFrame(att_by_coding).T.round(4))
print(f"\nstates with less than half of the adoption year under the law: "
      f"{(share_first[castle.year == castle.effyear] < 0.5).sum()} of {adopts[castle.year == castle.effyear].sum()}")

# %% [markdown]
# ### Simulation: conventions when clusters are few
#
# With 50 clusters the factor $G/(G-1)$ and the choice between $t$ and the
# normal distribution each move a result by 1 or 2 per cent. Simulate a study
# in which they decide it. There are $G$ clusters of 20 people, half of the
# clusters are treated, the treatment does nothing, and the outcome is a
# cluster shock plus an individual shock, both standard normal. For $G = 6$,
# 10, 20 and 50 and 10,000 datasets each, compute the cluster-robust standard
# error of the difference in means three ways: with no small-sample factor
# and the normal critical value; with the factor
# $\frac{G}{G-1}\cdot\frac{n-1}{n-k}$ and the normal critical value; with the
# factor and $t$ with $G - 1$ degrees of freedom. How often does each reject
# at 5 per cent? Two programs that differ only in these defaults analyse the
# same six clusters. What happens?

# %%
from scipy import stats
rng_few = np.random.default_rng(3206)

def few_clusters(G, m=20, n_sim=10000):
    """Half of G clusters treated, no effect, outcomes share a cluster shock: how often a 5 per cent test rejects."""
    treated = np.arange(G) < G // 2
    ybar = rng_few.normal(size=(n_sim, G)) + rng_few.normal(size=(n_sim, G)) / np.sqrt(m)     # cluster means
    gap = ybar[:, treated].mean(axis=1) - ybar[:, ~treated].mean(axis=1)                      # the OLS coefficient
    dev = np.where(treated, ybar - ybar[:, treated].mean(axis=1, keepdims=True),
                   ybar - ybar[:, ~treated].mean(axis=1, keepdims=True))
    se_plain = np.sqrt((dev ** 2).sum(axis=1)) / (G // 2)                                     # cluster sandwich, no factor
    n, k = G * m, 2
    factor = np.sqrt(G / (G - 1) * (n - 1) / (n - k))
    t_plain, t_factor = np.abs(gap) / se_plain, np.abs(gap) / (se_plain * factor)
    return {"factor on the s.e.": factor, "t critical value": stats.t.ppf(0.975, G - 1),
            "no factor, normal": (t_plain > 1.96).mean(), "factor, normal": (t_factor > 1.96).mean(),
            "factor, t with G - 1": (t_factor > stats.t.ppf(0.975, G - 1)).mean()}

print(pd.DataFrame({G: few_clusters(G) for G in (6, 10, 20, 50)}).T.rename_axis("clusters").round(3).to_string())


# %% [markdown]
# ### Compute: three packages that should fail
#
# The chapter's tampered archive failed at the first step because a file had
# changed. A package can also be intact and still not reproduce. Build four
# packages from this chapter's objects and verify each: the chapter's own; one
# whose script fits the model without the weights while the recorded result
# is the weighted `m2`; one whose script reads the data from a path on the
# author's machine; and one that records both `m1` and `m2` although the
# script fits only `m2`. For each, report the status, whether the files are
# intact, the script's exit code, and how many recorded results the rerun
# reproduced. What does each failure correspond to in a real project?

# %%
def build_and_verify(name, results, code):
    built = sp.replication_pack(results, os.path.join(work, f"{name}.zip"), data=castle, code=code, title=name, strict=True)
    v = sp.verify_replication_pack(built.output_path)
    compared = v.get("comparison", {})
    return {"status": v["status"], "files intact": v["integrity"]["status"] == "ok",
            "script exit code": v.get("rerun", {}).get("returncode", "-"),
            "results recorded": compared.get("n_packed", "-"), "reproduced": compared.get("n_matched", "-")}

cases = {
    "as in the chapter": (m2, script),
    "script drops the weights": (m2, script.replace(', weights="popwt"', "")),
    "script reads the author's own path": (m2, script.replace("data/dataset.csv", "/Users/me/castle/dataset.csv")),
    "two results recorded, one in the script": ([m1, m2], script),
}
print(pd.DataFrame({name: build_and_verify(f"case{i}", *args) for i, (name, args) in enumerate(cases.items())}).T.to_string())

# %% [markdown]
# ### Agent: review a results section
#
# You ask a coding agent to "write up the castle doctrine results with a
# table, and get the replication materials ready". It returns this.
#
# > I ran the three specifications in StatsPAI and formatted the table below.
# > The weighted estimate is 0.076 (standard error 0.031), significant at the
# > 5 per cent level, and the estimate with controls is significant at the 1
# > per cent level. The results match Stata. StatsPAI is validated against
# > Stata, so I did not run a separate check. I wrote the BibTeX entries for
# > the methods from memory and added them to the bibliography. The scripts
# > and data are zipped in `replication.zip`.
# >
# > |                     | (1)     | (2)     | (3)      |
# > |---------------------|---------|---------|----------|
# > | Castle doctrine law | 0.069   | 0.076** | 0.080*** |
# > |                     | (0.056) | (0.031) | (0.031)  |
# > | N                   | 550     | 550     | 550      |
#
# Find six problems, using the chapter's own numbers where you can. Then
# write the instruction you would have given at the start.
