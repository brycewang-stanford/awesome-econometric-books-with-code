# %% [markdown]
# # Chapter 33. Directing and Auditing an Agent
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Directing and Auditing an Agent](https://brycewang-stanford.github.io/statspai-book/chapters/33-directing-agents.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/33-directing-agents.ipynb)

# %%
# Some cells read the book's own .qmd files, so this notebook runs inside a
# clone of the book's repository, from its chapters/ folder. In Colab, first run
# # !git clone --depth 1 https://github.com/brycewang-stanford/statspai-book
import os
from pathlib import Path

for _d in [Path("../chapters"), Path("statspai-book/chapters")]:
    if _d.is_dir():
        os.chdir(_d)
        break
print(Path.cwd())

# %% [markdown]
# *Shown in the book, not run here:*
#
# ```python
# import statspai as sp
#
# castle = sp.load_dataset("castle_doctrine")
# castle["treated"] = (castle.year >= castle.effyear).astype(int)
# for column in ("treated", "post"):
#     question = sp.causal_question(column, "l_homicide", data=castle, estimand="ATT",
#                                   design="did", time="year", id="sid")
#     answer = question.estimate(strict=True)
#     low, high = answer.ci
#     print(f"{column:9s}{answer.estimate:.3f}  ({low:.3f} to {high:.3f})"
#           f"  deviations: {answer.deviations}")
# ```

# %%
import hashlib
import json
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statspai as sp
from statspai.agent import mcp_server

BLUE, ORANGE, INK, MUTED = "#257de0", "#f47230", "#1c2333", "#666666"
GREEN, PURPLE = "#2a9d6f", "#8e5bd0"
plt.rcParams.update({
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "font.size": 10,
})
warnings.filterwarnings("ignore")

# %% [markdown]
# ## A prompt is not a brief

# %%
castle = sp.load_dataset("castle_doctrine")
castle["g"] = castle.effyear.fillna(0).astype(int)          # first year with a law in force; 0 = never
castle["g_next"] = np.where(castle.g > 0, castle.g + 1, 0)  # the year after, which the file's `post` uses
castle["treated"] = ((castle.g > 0) & (castle.year >= castle.g)).astype(int)
castle["region"] = castle[["northeast", "midwest", "south", "west"]].to_numpy().argmax(1) + 1
castle["region_year"] = castle.region * 10_000 + castle.year
castle["ever"] = (castle.g > 0).astype(int)                 # ever adopts: constant within a state
print(f"simulated: {castle.attrs['simulated']};  {castle.sid.nunique()} states, "
      f"{castle.year.min()} to {castle.year.max()}, {len(castle)} rows")
print("post is 1 from the year after the law:",
      bool((castle.post == ((castle.g_next > 0) & (castle.year >= castle.g_next))).all()))

# %% [markdown]
# ### What the one-liner leaves open

# %%
controls = ["l_police", "unemployrt", "poverty", "l_income", "l_prisoner", "l_lagprisoner",
            "blackm_15_24", "whitem_15_24", "blackm_25_44", "whitem_25_44",
            "l_exp_subsidy", "l_exp_pubwelfare"]
timing = {"law year": ("treated", "g"), "year after": ("post", "g_next")}
rows = []
for when, (d, g) in timing.items():
    for weights in ("none", "population"):
        for adjust, rhs, fe in [("none", d, "sid + year"),
                                ("covariates", d + " + " + " + ".join(controls), "sid + year"),
                                ("region-by-year", d, "sid + region_year")]:
            fit = sp.feols(f"l_homicide ~ {rhs} | {fe}", castle, vcov={"CRV1": "sid"},
                           **({"weights": "popwt"} if weights == "population" else {}))
            rows.append(("Two-way fixed effects", when, weights, adjust, "set by the regression",
                         fit.params[d], fit.std_errors[d]))
    args = dict(y="l_homicide", g=g, t="year", i="sid")
    for group, label in [("nevertreated", "never treated"), ("notyettreated", "not yet treated")]:
        fit = sp.callaway_santanna(castle, control_group=group, **args)
        rows.append(("Callaway-Sant'Anna", when, "none", "none", label, fit.estimate, fit.se))
    fit = sp.sun_abraham(castle, **args)
    rows.append(("Sun-Abraham", when, "none", "none", "never treated", fit.estimate, fit.se))
    fit = sp.did_imputation(castle, y="l_homicide", group="sid", time="year", first_treat=g,
                            cluster="sid")
    rows.append(("Imputation", when, "none", "none", "not yet treated", fit.estimate, fit.se))

specs = pd.DataFrame(rows, columns=["estimator", "timing", "weights", "adjustment", "comparison",
                                    "estimate", "se"])
specs["lo"], specs["hi"] = specs.estimate - 1.96 * specs.se, specs.estimate + 1.96 * specs.se
excludes = (specs.lo > 0) | (specs.hi < 0)
print(f"{len(specs)} analyses: estimates from {specs.estimate.min():.3f} to {specs.estimate.max():.3f}; "
      f"{int(excludes.sum())} intervals exclude zero, {int((~excludes).sum())} include it")
print(specs.groupby("timing").estimate.agg(["min", "max"]).round(3).to_string())


# %%
# Figure: Twenty answers to the one-line prompt, from the same 550 rows.
def describe(r):
    if r.estimator != "Two-way fixed effects":
        return f"{r.estimator}, {r.comparison}" if r.estimator == "Callaway-Sant'Anna" else r.estimator
    extra = [w for w in (f"{r.weights} weights" if r.weights != "none" else "",
                         r.adjustment if r.adjustment != "none" else "") if w]
    return "Two-way FE" + (", " + ", ".join(extra) if extra else "")

ordered = specs.sort_values("estimate").reset_index(drop=True)
fig, ax = plt.subplots(figsize=(7, 5.4))
for y, r in ordered.iterrows():
    colour = BLUE if r.timing == "law year" else ORANGE
    ax.plot([r.lo, r.hi], [y, y], color=colour, lw=1.5, alpha=0.75)
    ax.plot(r.estimate, y, "o", color=colour, ms=5)
ax.axvline(0, color=INK, lw=0.8)
ax.set_yticks(range(len(ordered)))
ax.set_yticklabels([describe(r) for r in ordered.itertuples()], fontsize=7.5)
ax.tick_params(axis="y", length=0, labelcolor=INK)
ax.spines["left"].set_visible(False)
ax.text(0.205, 18.6, "law year is the\nfirst treated year", color=BLUE, fontsize=8.5, va="top")
ax.text(0.115, 1.4, "the year after is the\nfirst treated year", color=ORANGE, fontsize=8.5, va="top")
ax.set_xlim(-0.1, 0.3)
ax.set_xlabel("estimated effect on the log homicide rate")
fig.tight_layout()
plt.show()

# %%
for name, vcov in [("classical", "iid"), ("heteroskedasticity-robust", "hetero"),
                   ("clustered by state", {"CRV1": "sid"})]:
    fit = sp.feols("l_homicide ~ post | sid + year", castle, vcov=vcov)
    print(f"standard error, {name:<26} {fit.std_errors['post']:.4f}   "
          f"t = {fit.params['post'] / fit.std_errors['post']:.2f}")

level = sp.feols("homicide ~ treated | sid + year", castle, vcov={"CRV1": "sid"})
print(f"\noutcome in levels: {level.params['treated']:.3f} homicides per 100,000 "
      f"(se {level.std_errors['treated']:.3f}), on a mean of {castle.homicide.mean():.2f}")

several = castle[~castle.g.isin([2005, 2009])]             # without the two cohorts of one state
fewer = sp.callaway_santanna(several, y="l_homicide", g="g", t="year", i="sid")
print(f"without Florida and Montana: {fewer.estimate:.4f} (se {fewer.se:.4f}), "
      f"{several.sid.nunique()} states, {len(several)} rows")

# %%
# Figure: What one pinned choice leaves open.
brief_answers = {"law year", "Callaway-Sant'Anna", "never treated", "none"}
fig, ax = plt.subplots(figsize=(7, 4.6))
ax.axvspan(specs.estimate.min(), specs.estimate.max(), color="#eef1f5", lw=0)
pin_y, pin_labels = 0, []
for choice in ["timing", "estimator", "comparison", "weights", "adjustment"]:
    pin_y += 0.6                                              # a gap between choices
    for answer in specs[choice].unique():
        pin_y += 1
        agree = specs[specs[choice] == answer]
        ax.plot([agree.estimate.min(), agree.estimate.max()], [pin_y, pin_y], color="#9aa0a8", lw=1.2)
        ax.scatter(agree.estimate, [pin_y] * len(agree), s=16, zorder=3,
                   color=[BLUE if when == "law year" else ORANGE for when in agree.timing])
        ax.text(0.127, pin_y, f"{len(agree)}", va="center", ha="right", fontsize=8, color=MUTED)
        pin_labels.append((pin_y, f"{choice}: {answer}", answer in brief_answers))
ax.set_yticks([at for at, _, _ in pin_labels])
ax.set_yticklabels([label for _, label, _ in pin_labels], fontsize=8)
for tick, (_, _, pinned) in zip(ax.get_yticklabels(), pin_labels):
    tick.set_color(INK if pinned else "#8a8f98")
ax.text(0.127, 0.5, "analyses left", va="center", ha="right", fontsize=8, color=MUTED)
ax.set_ylim(pin_y + 0.7, 0)
ax.set_xlim(0, 0.128)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.set_xlabel("estimated effect on the log homicide rate")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### The brief

# %%
# Figure: A directed run, from the brief to the audit, with who does what.
lane = {"you": 2, "the agent": 1, "the software": 0}
stops = [(0.0, "you", "brief and\nquestion,\ncommitted"), (1.5, "the agent", "load,\nbuild g"), (2.6, "the software", "pre-flight"),
         (3.7, "the agent", "estimator\ncall"), (4.8, "the software", "estimate,\nreport block"), (5.9, "the agent", "audit,\nsensitivity"),
         (7.1, "the agent", "hand back:\nresult and\ntranscript"), (8.3, "you", "audit the run\nagainst\nthe brief")]
fig, ax = plt.subplots(figsize=(7.8, 3.5))
for name, y in lane.items():
    ax.axhspan(y - 0.42, y + 0.42, color="#f5f6f8" if y != 1 else "#eef4fc", lw=0)
    ax.text(-0.75, y, name, ha="right", va="center", fontsize=9.5, color=INK)
for (x0, who0, _), (x1, who1, _) in zip(stops, stops[1:]):
    y0, y1 = lane[who0], lane[who1]
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), zorder=1,
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.2, shrinkA=22, shrinkB=22))
for x, who, label in stops:
    edge = {"you": INK, "the agent": BLUE, "the software": MUTED}[who]
    ax.text(x, lane[who], label, ha="center", va="center", fontsize=8, color=edge, zorder=3,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=edge, lw=1.1))
for x, label in ((2.6, "error"), (4.8, "refuse")):
    ax.annotate("", xy=(x, 1.72), xytext=(x, 0.28), zorder=2, arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.6))
    ax.text(x - 0.08, 1.28, label, fontsize=8, color=ORANGE, va="center", ha="right")
    ax.text(x, 1.86, "stop and ask", ha="center", va="center", fontsize=8.5, color=ORANGE, weight="bold")
ax.set_xlim(-2.1, 9.1); ax.set_ylim(-0.5, 2.5)
ax.axis("off")
fig.tight_layout()
plt.show()

# %% [markdown]
# ## The brief as a trial protocol: sp.causal_question

# %%
question = sp.causal_question(
    "treated", "l_homicide", data=castle,
    population="the 50 US states, 2000 to 2010",
    estimand="ATT", design="did",
    time_structure="panel", time="year", id="sid", cohort="g",
    notes="Law year is the first treated year. Never-treated controls. No weights, no covariates.",
)
print(question.to_yaml())

# %%
plan = question.identify()
print(plan.summary())


# %% [markdown]
# ### What it checks

# %%
def attempt(label, treatment="treated", run=False, **changes):
    fields = dict(data=castle, estimand="ATT", design="did", time="year", id="sid", cohort="g")
    try:
        made = sp.causal_question(treatment, "l_homicide", **{**fields, **changes})
        if run:
            made.estimate()
        print(f"{label}: accepted")
    except Exception as err:
        print(f"{label}: {type(err).__name__}: {str(err).splitlines()[0][:96]}")

attempt("an estimand it does not know", estimand="effect")
attempt("a design it does not know", design="natural")
attempt("a cohort column that is not in the data, at declaration", cohort="law_passed")
attempt("the same column, at estimation", cohort="law_passed", run=True)
attempt("a treatment column that is not in the data, at estimation", treatment="law_passed", run=True)

# %% [markdown]
# ### What it stores

# %%
project = Path(tempfile.mkdtemp(prefix="castle-project-"))      # a scratch project folder
(project / "data" / "raw").mkdir(parents=True)
(project / "docs").mkdir()
saved = question.save(project / "docs" / "question.yaml", note="written before any estimate")
print(saved.read_text())

reloaded = sp.CausalQuestion.load(saved)
changed = [k for k, v in question.to_dict().items() if reloaded.to_dict()[k] != v]
print("fields that differ after loading the file back:", changed,
      "| data stored in the file:", reloaded.data is not None)

# %% [markdown]
# ### What it prints, and what it records

# %%
answer = question.estimate()
print(answer.summary())
print("declared:", answer.declared_estimand, "| delivered:", answer.estimand,
      "| run by:", answer.underlying.method, "| deviations:", answer.deviations)

# %%
fields = dict(data=castle, design="did", time="year", id="sid", cohort="g")

warnings.simplefilter("always")
with warnings.catch_warnings(record=True) as caught:
    other_estimand = sp.causal_question("treated", "l_homicide", estimand="ATE", **fields).estimate()
warnings.filterwarnings("ignore")
print("1.", caught[-1].message)
print("  ", other_estimand.deviations)
try:
    sp.causal_question("treated", "l_homicide", estimand="ATE", **fields).estimate(strict=True)
except Exception as err:
    print("   strict=True:", str(err).splitlines()[0])

holes = castle.copy()
holes.loc[holes.sid <= 3, "l_homicide"] = np.nan              # three states lose their outcome
fewer_rows = sp.causal_question("treated", "l_homicide", estimand="ATT",
                                **{**fields, "data": holes}).estimate()
print("2.", fewer_rows.deviations, f"estimate {fewer_rows.estimate:.4f}")

other_controls = question.estimate(control_group="notyettreated")
print("3.", other_controls.deviations, f"estimate {other_controls.estimate:.4f}")
answer = question.estimate()                                  # restore the declared run

# %% [markdown]
# ### What it cannot see

# %%
late = sp.causal_question("post", "l_homicide", data=castle, estimand="ATT", design="did",
                          time="year", id="sid").estimate()
print(f"treatment column `post`:           {late.estimate:.4f} (se {late.se:.4f})   "
      f"deviations: {late.deviations}")

trimmed = sp.causal_question("treated", "l_homicide", data=several, estimand="ATT", design="did",
                             time="year", id="sid", cohort="g").estimate()
print(f"48 states, declared as the data:   {trimmed.estimate:.4f} (se {trimmed.se:.4f})   "
      f"n = {trimmed.n}, deviations: {trimmed.deviations}")

plain = sp.causal_question("treated", "l_homicide", data=castle, estimand="ATT",
                           design="event_study", time="year", id="sid", cohort="g").estimate()
print(f"design='event_study':              {plain.estimate:.4f} (se {plain.se:.4f})   "
      f"run by: {plain.underlying.method}")

# %% [markdown]
# ### The question and the protocol

# %%
protocol = sp.target_trial_protocol(
    eligibility=["a US state observed in every year from 2000 to 2010",
                 "no castle doctrine law in force in 2000"],
    treatment_strategies=["a law in force from year g onwards, for g = 2005 to 2009",
                          "no law through 2010"],
    assignment="observational emulation",
    time_zero="1 January of year g for an adopting state, and for the states it is compared with",
    followup_end="31 December 2010",
    outcome="log of homicides per 100,000 residents",
    causal_contrast="per-protocol",
    analysis_plan="group-time effects, never-treated controls, base year g - 1",
    notes="Laws take effect part-way through year g; the column cdl gives the share of the year.",
)
print(protocol.summary())

# %% [markdown]
# ## What the agent may decide, and what it may not

# %% [markdown]
# *Configuration:*
#
# ```json
# {
#   "permissions": {
#     "allow": ["mcp__statspai"],
#     "ask": ["mcp__statspai__transform_data"],
#     "deny": ["Edit(/data/raw/**)", "Edit(/docs/question.yaml)", "Edit(/docs/brief.md)", "Bash(rm *)"]
#   }
# }
# ```

# %% [markdown]
# ## Design before outcome: a run in three files

# %%
first_law = int(castle.loc[castle.g > 0, "g"].min())
outcomes = ["l_homicide", "homicide", "l_larceny", "l_motor"]     # every crime rate, not only the main one
keys = ["sid", "year"]
stage_dir = Path(tempfile.mkdtemp(prefix="castle-stages-"))
files = {"1_design.csv": castle.drop(columns=outcomes),
         "2_before.csv": castle.loc[castle.year < first_law, keys + outcomes],
         "3_outcome.csv": castle[keys + outcomes]}
for name, table in files.items():
    table.to_csv(stage_dir / name, index=False)
    print(f"{name:<14} {table.shape[0]:>4} rows, {table.shape[1]:>2} columns, "
          f"outcomes from {table.year.min()} to {table.year.max()}" if "l_homicide" in table else
          f"{name:<14} {table.shape[0]:>4} rows, {table.shape[1]:>2} columns, no outcome column")

design_file = pd.read_csv(stage_dir / "1_design.csv")
try:
    sp.causal_question("treated", "l_homicide", data=design_file, estimand="ATT", design="did",
                       time="year", id="sid", cohort="g").estimate()
except Exception as err:
    print(f"\nestimating from the design file: {type(err).__name__}: {str(err).splitlines()[0][:90]}")

# %%
worth_finding = 0.10                                                  # step 1, in log points
states = design_file.drop_duplicates("sid")
print("step 2, states per cohort:", states[states.g > 0].g.value_counts().sort_index().to_dict(),
      f"| never: {(states.g == 0).sum()} | treated state-years: {design_file.treated.sum()}")

wide = design_file[design_file.year < first_law].set_index(keys)
start, end = wide.xs(2000, level="year"), wide.xs(first_law - 1, level="year")
ever = end.ever == 1
def gap(x):
    a, b = x[ever], x[~ever]
    return [a.mean() - b.mean(), (a.mean() - b.mean()) / np.sqrt(a.var() / len(a) + b.var() / len(b))]

names = {"south": "in the South", "poverty": "poverty rate", "l_income": "income (log)", "unemployrt": "unemployment rate",
         "l_police": "police (log)", "l_prisoner": "prisoners (log)"}
balance = pd.DataFrame({label: gap(end[v]) + (gap(end[v] - start[v]) if v != "south" else [np.nan, np.nan])
                        for v, label in names.items()},
                       index=["gap in 2004", "t", "change in gap, 2000 to 2004", "t of change"]).T
print("step 5, adopting states minus the others:")
balance.round(2)

# %%
before = pd.read_csv(stage_dir / "2_before.csv").merge(design_file[keys + ["ever", "g"]], on=keys)
before["drift"] = before.ever * (before.year - before.year.min())
trend = sp.feols("l_homicide ~ drift | sid + year", before, vcov={"CRV1": "sid"})
drift, drift_se = trend.params["drift"], trend.std_errors["drift"]

on = design_file[design_file.treated == 1]
distance = (on.year - (on.g - 1)).mean()              # years from the base year to a treated year
unseen = 2.8 * drift_se                               # detected with 80 per cent power at the 5 per cent level
print(f"drift before the laws:            {drift:.3f} a year (se {drift_se:.3f})")
print(f"smallest drift that would show:   {unseen:.3f} a year")
print(f"average distance from base year:  {distance:.2f} years")
print(f"bias such a drift would leave:    {unseen * distance:.2f}, against an effect worth finding of {worth_finding:.2f}")
print("step 7:", "go" if unseen * distance < worth_finding else "stop, or narrow the question")

# %%
# Figure: What step 6 knows, and what it does not.
means = before.groupby(["year", "ever"]).l_homicide.mean().unstack()
lead_gap = means[1] - means[0]
lead_gap -= lead_gap.mean()
ahead = np.arange(first_law - 1, 2011)
fig, ax = plt.subplots(figsize=(6.8, 3.0))
ax.fill_between(ahead, -unseen * (ahead - ahead[0]), unseen * (ahead - ahead[0]), color=ORANGE, alpha=0.18, lw=0)
ax.plot(lead_gap.index, lead_gap, "o-", color=BLUE, ms=5, lw=1.4)
for level in (-worth_finding, worth_finding):
    ax.axhline(level, color=INK, lw=0.9, ls=":")
ax.text(1999.8, worth_finding + 0.015, "effect worth finding", fontsize=8.5, color=INK)
ax.text(2009.9, 0.0, "drifts that could\nhave been missed", fontsize=8.5, color=ORANGE, ha="right", va="center")
ax.axvline(first_law - 0.5, color=MUTED, lw=0.8)
ax.text(first_law - 0.35, 0.36, "outcomes not opened yet", fontsize=8.5, color=MUTED, va="top")
ax.set_ylim(-0.4, 0.4)
ax.set_xlim(1999.6, 2010.2)
ax.set_xlabel("year")
ax.set_ylabel("gap, log points")
fig.tight_layout()
plt.show()


# %% [markdown]
# ## The transcript as a lab notebook

# %% [markdown]
# ### A run, kept

# %%
def call(log, tool, **arguments):
    """Send one tools/call request to the StatsPAI MCP server; keep the exchange in `log`."""
    request = {"jsonrpc": "2.0", "id": len(log) + 1, "method": "tools/call",
               "params": {"name": tool, "arguments": arguments}}
    reply = json.loads(mcp_server.handle_request(json.dumps(request)))
    result = reply.get("result", reply)
    out = result.get("structuredContent", result)
    log.append({"tool": tool, "arguments": arguments, "reply": out})
    return out

raw_file = project / "data" / "raw" / "castle.csv"
sp.load_dataset("castle_doctrine").to_csv(raw_file, index=False)
raw_file.chmod(0o444)
raw_hash = hashlib.sha256(raw_file.read_bytes()).hexdigest()
print("data/raw/castle.csv  sha256", raw_hash[:16], "...")

# %%
hurried = []
loaded = call(hurried, "load_data", data_path=str(raw_file))
coded = call(hurried, "transform_data", data_id=loaded["data_id"], operations=[
    {"op": "fillna", "mapping": {"effyear": 0}},
    {"op": "assign", "column": "g", "expr": "effyear"}])
call(hurried, "feols", data_id=coded["data_id"], fml="l_homicide ~ post | sid + year", cluster="sid")
cut = call(hurried, "transform_data", data_id=coded["data_id"], operations=[
    {"op": "query", "expr": "g != 2005 and g != 2009"}])
headline = call(hurried, "callaway_santanna", data_id=cut["data_id"], y="l_homicide", g="g",
                t="year", i="sid", detail="minimal")

def transcript(log):
    lines = []
    for step, entry in enumerate(log, 1):
        shown = {k: str(v).replace(str(project) + "/", "") if k == "data_path" else v
                 for k, v in entry["arguments"].items() if k not in ("data_id", "result_id")}
        reply = entry["reply"]
        if reply.get("estimate") is not None:
            note = f"estimate {reply['estimate']:.4f}"
        elif "n_rows" in reply:
            note = f"{reply['n_rows']} rows"
        elif entry["tool"] == "audit_result":
            note = f"{reply['summary']['failed']} failed, {reply['summary']['missing']} missing"
        else:
            note = reply.get("verdict", "")
        lines.append(f"{step:>2}. {entry['tool']:<22} {json.dumps(shown)[:72]:<74} {note}")
    return "\n".join(lines)

print(transcript(hurried))
print(f"\nfifth reply: estimate {headline['estimate']:.4f}, ci {np.round(headline['ci'], 4).tolist()}, "
      f"n_obs {headline['n_obs']}; fields: {', '.join(list(headline)[:8])}, ...")

# %% [markdown]
# ### Auditing the run against the brief

# %%
ESTIMATORS = {"callaway_santanna", "did", "feols", "regress", "sun_abraham", "ivreg", "rdrobust"}

def audit_run(log, question, raw_file, raw_hash):
    """Check a kept run against the declared question. Returns one row per check."""
    last = max(i for i, e in enumerate(log) if e["tool"] in ("callaway_santanna", "did"))
    head, reply = log[last], log[last]["reply"]
    provenance, args = reply["data_provenance"], head["arguments"]
    operations = [op for node in provenance.get("lineage", []) for op in node.get("operations", [])]
    dropped = [op for op in operations if op["n_rows_after"] < op["n_rows_before"]]
    sampled = provenance.get("sample_n") or provenance["root"].get("sample_n")    # data_sample_n
    fitted = [e["tool"] for e in log if e["tool"] in ESTIMATORS]
    audited = any(e["tool"] == "audit_result" and e["arguments"].get("result_id") == reply.get("result_id")
                  for e in log[last:])
    card = next((e["reply"]["result_card"]["provenance"] for e in log if "result_card" in e["reply"]), {})
    checks = [
        ("raw file is the one we hashed, and is unchanged",
         provenance["root"].get("sha256") == raw_hash == hashlib.sha256(raw_file.read_bytes()).hexdigest(),
         provenance["root"].get("sha256", "no hash")[:16] + " ..."),
        ("no rows dropped between the raw file and the headline", not dropped and not sampled,
         (f"a random subsample of {sampled} rows" if sampled else "") + "; ".join(f"{op['op']} {op['arguments'].get('expr', '')}: {op['n_rows_before']} to "
                   f"{op['n_rows_after']} rows" for op in dropped) or f"{reply['n_obs']} rows used"),
        ("estimator and columns are the question's",
         head["tool"] == "callaway_santanna" and (args["y"], args["g"], args["t"], args["i"]) ==
         (question.outcome, question.cohort, question.time, question.id)
         and args.get("control_group", "nevertreated") == "nevertreated",
         reply["replay"].split("  #")[0]),
        ("the headline reply carried a report block", "report" in reply,
         f"status {reply['report']['status']}" if "report" in reply
         else f"detail='{args.get('detail', 'agent')}': no report block in the reply"),
        ("the headline was audited", audited, "audit_result called" if audited else "no audit_result call"),
        ("every estimate that was run is accounted for", True,
         f"{len(fitted)} estimator calls: {', '.join(fitted)}"),
        ("version on record", bool(card), f"StatsPAI {card.get('statspai_version', 'not recorded')}, "
         f"seed {card.get('seed')}"),
    ]
    return pd.DataFrame(checks, columns=["check", "passes", "evidence"]).set_index("check")

def show_audit(table):
    for check, row in table.iterrows():
        print(f"{'pass' if row.passes else 'FAIL'}  {check}\n        {row.evidence}")

show_audit(audit_run(hurried, question, raw_file, raw_hash))

# %% [markdown]
# ### The run as briefed

# %%
briefed = []
loaded = call(briefed, "load_data", data_path=str(raw_file))
coded = call(briefed, "transform_data", data_id=loaded["data_id"], operations=[
    {"op": "fillna", "mapping": {"effyear": 0}},
    {"op": "assign", "column": "g", "expr": "effyear"},
    {"op": "assign", "column": "treated", "expr": "(g > 0) & (year >= g)"}])
call(briefed, "preflight", data_id=coded["data_id"], method="callaway_santanna",
     y="l_homicide", cohort="g", time="year", id="sid")
# the two stated checks, and the regression shown for comparison
call(briefed, "callaway_santanna", data_id=coded["data_id"], y="l_homicide", g="g",
     t="year", i="sid", control_group="notyettreated")
call(briefed, "sun_abraham", data_id=coded["data_id"], y="l_homicide", g="g", t="year", i="sid")
call(briefed, "feols", data_id=coded["data_id"], fml="l_homicide ~ treated | sid + year", cluster="sid")
# the headline, kept as a handle, and what the brief asks to be run on it
headline = call(briefed, "callaway_santanna", data_id=coded["data_id"], y="l_homicide", g="g",
                t="year", i="sid", as_handle=True)
first_audit = call(briefed, "audit_result", result_id=headline["result_id"])
honest_reply = call(briefed, "honest_did_from_result", result_id=headline["result_id"], method="RM")
second_audit = call(briefed, "audit_result", result_id=headline["result_id"])

print(transcript(briefed), "\n")
show_audit(audit_run(briefed, question, raw_file, raw_hash))

# %%
# Figure: The two runs side by side, drawn from their transcripts.
run_logs = {"hurried": hurried, "as briefed": briefed}
run_audits = {name: audit_run(log, question, raw_file, raw_hash) for name, log in run_logs.items()}
short_names = {"load_data": "load", "transform_data": "transform", "callaway_santanna": "Callaway–\nSant'Anna",
               "sun_abraham": "Sun–\nAbraham", "audit_result": "audit", "honest_did_from_result": "honest\nDiD"}
fig, (top, low) = plt.subplots(2, 1, figsize=(7.8, 4.9), height_ratios=[1, 1.45])
for y, (name, log) in zip((1, 0), run_logs.items()):
    top.text(-0.62, y, name, ha="right", va="center", fontsize=9, color=INK, weight="bold")
    rows_so_far = None
    for x, entry in enumerate(log):
        reply, tool = entry["reply"], entry["tool"]
        note, colour = "", MUTED
        if "n_rows" in reply:
            note = f"{reply['n_rows']} rows"
            colour = ORANGE if rows_so_far and reply["n_rows"] < rows_so_far else INK
            rows_so_far = reply["n_rows"]
        elif reply.get("estimate") is not None:
            note, colour = f"{reply['estimate']:.3f}", BLUE
        top.text(x, y + 0.08, short_names.get(tool, tool), ha="center", va="center", fontsize=8, color=colour,
                 bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=colour, lw=1.1))
        top.text(x, y - 0.36, note, ha="center", va="center", fontsize=8, color=colour)
top.set_xlim(-1.75, 9.5); top.set_ylim(-0.55, 1.55); top.axis("off")
low.axis("off")
for x, name in zip((0.70, 0.90), run_audits):
    low.text(x, 0.1, name, ha="center", fontsize=9, color=INK, weight="bold")
for r, check in enumerate(run_audits["hurried"].index, 1):
    low.text(0.0, -r, check, fontsize=9, va="center", color=INK)
    for x, table in zip((0.70, 0.90), run_audits.values()):
        ok = bool(table.loc[check, "passes"])
        low.text(x, -r, "pass" if ok else "FAIL", ha="center", va="center", fontsize=9,
                 color=GREEN if ok else ORANGE, weight=None if ok else "bold")
    low.plot([0, 1], [-r - 0.5] * 2, color="#e4e6ea", lw=0.8)
low.set_xlim(0, 1.02); low.set_ylim(-7.7, 0.7)
fig.tight_layout()
plt.show()

# %%
shown = json.dumps(headline["data_provenance"], indent=2)
print(shown.replace(str(project), "<project>"))   # the scratch folder's name changes every run

# %%
data = pd.read_csv(raw_file).assign(g=lambda d: d.effyear.fillna(0))
line = headline["replay"].split("  #")[0]
print(line)
replayed = eval(line, {"sp": sp, "data": data})
print(f"estimate in the reply {headline['estimate']:.10f}   from the replay line {replayed.estimate:.10f}")

card = headline["result_card"]["provenance"]
print({k: card[k] for k in ("function", "statspai_version", "python_version", "data_hash", "seed",
                            "reproducible")})

# %% [markdown]
# ## Pre-flight checks and audits: sp.preflight and sp.audit

# %% [markdown]
# ### sp.detect_design: the shape of the table

# %%
found = sp.detect_design(sp.load_dataset("castle_doctrine"))
print("design:", found["design"], "| confidence:", found["confidence"], "| identified:", found["identified"])
print(pd.DataFrame(found["candidates"])[["design", "confidence", "unit", "time", "running_var",
                                         "cutoff", "n_units", "is_balanced"]]
      .head(8).to_string(index=False, na_rep=""))
print("hints:", [(h["column"], h["role"]) for h in found["role_hints"]])

# %% [markdown]
# ### sp.recommend: an estimator for a shape

# %%
advice = sp.recommend(sp.load_dataset("castle_doctrine"), y="l_homicide", treatment="post",
                      id="sid", time="year").to_dict()
print("design:", advice["design"], f"({advice['identification']['design_source']})")
for rank, r in enumerate(advice["recommendations"], 1):
    print(f"  {rank}. sp.{r['function']}")
print("warnings:")
for w in advice["warnings"]:
    print("  -", w)
print("questions it asks:")
for q in advice["identification"]["questions"]:
    print("  ?", q)

# %%
gaps = sp.load_dataset("castle_doctrine").isna().sum()
print(gaps[gaps > 0].to_string())
print("states with no adoption year:", int(castle.drop_duplicates("sid").effyear.isna().sum()),
      "| rows:", int(castle.effyear.isna().sum()), f"= {castle.effyear.isna().mean():.0%}")

# %% [markdown]
# ### sp.preflight: will the call run

# %%
montana = castle[castle.g.isin([0, 2009])]
adopters = castle[castle.g > 0]
cs_args = dict(y="l_homicide", g="g", t="year", i="sid")
cases = {
    "the briefed call": (castle, "callaway_santanna", cs_args),
    "a misspelt cohort column": (castle, "callaway_santanna", {**cs_args, "g": "gg"}),
    "adopting states only, no never-treated": (adopters, "callaway_santanna", cs_args),
    "the file's late date as the cohort": (castle, "callaway_santanna", {**cs_args, "g": "g_next"}),
    "Montana against the never-treated": (montana, "callaway_santanna", cs_args),
    "a treatment the state effects absorb": (castle, "feols", {"formula": "l_homicide ~ ever | sid + year"}),
    "the same, with state dummies": (castle, "regress", {"formula": "l_homicide ~ ever + C(sid)"}),
}
flights = {name: sp.preflight(data, method, **kw) for name, (data, method, kw) in cases.items()}
for name, f in flights.items():
    trouble = [c["message"][:70] for c in f["checks"] if c["status"] != "passed"]
    print(f"{f['verdict']:<5} {f['summary']['passed']} of {f['summary']['n_total']} checks   {name}"
          + (f"\n      {trouble[0]}" if trouble else ""))
print("\nchecks behind the first verdict:", ", ".join(c["name"] for c in flights["the briefed call"]["checks"]))

# %%
try:
    sp.feols("l_homicide ~ ever | sid + year", castle)
except Exception as err:
    print("sp.feols:", type(err).__name__ + ":", str(err).splitlines()[0][:118])
dummies = sp.regress("l_homicide ~ ever + C(sid)", castle)
print(f"sp.regress with state dummies: ever = {dummies.params['ever']:.3f}, "
      f"t = {dummies.tvalues['ever']:.1f}")

# %% [markdown]
# ### sp.audit: what a referee would ask for

# %%
cs = sp.callaway_santanna(castle, **cs_args)
default = sp.feols("l_homicide ~ post | sid + year", castle, vcov={"CRV1": "sid"})
print(sp.audit(cs), "\n")
print(sp.audit(default))


# %%
def pretrend(data):
    test = sp.callaway_santanna(data, **cs_args).model_info["pretrend_test"]
    return f"statistic {test['statistic']:6.1f}   p = {test['pvalue']:.2g}"

print("all five cohorts:              ", pretrend(castle))
print("without Montana (2009):        ", pretrend(castle[castle.g != 2009]))
print("without Montana and Florida:   ", pretrend(several))

# %%
for label, a in [("before", first_audit), ("after ", second_audit)]:
    line = next(c for c in a["checks"] if c["name"] == "honest_did")
    print(f"{label}  honest_did: {line['status']:<8} coverage {a['coverage']:.2f}"
          + (f"\n        note: {line['note']}" if line.get("note") else ""))
print("largest bound at which the interval excludes zero, in that run:", honest_reply["max_rejecting_M"])

es = sp.aggte(cs, type="dynamic")
print("the same, from sp.breakdown_m with the brief's window (-5, 4):",
      round(sp.breakdown_m(es, method="relative_magnitude", window=(-5, 4), e=0), 2))

# %% [markdown]
# ### sp.assumption_audit: a grade

# %%
for name, fit in [("Callaway-Sant'Anna, as briefed", cs), ("two-way fixed effects on post", default),
                  ("state dummies and an absorbed treatment", dummies)]:
    graded = sp.assumption_audit(fit, data=castle, verbose=False)
    tests = "; ".join(line.strip() for line in graded.summary().splitlines()
                      if any(word in line for word in ("PASS", "N/A", "FAIL ")))
    print(f"{name}\n   grade {graded.overall_grade}, passed_all() = {graded.passed_all()}"
          f"\n   {' '.join(tests.split())}")

# %% [markdown]
# ### What each one reads

# %%
# Figure: What four of the checks say about five analyses of the castle panel.
late_cs = sp.callaway_santanna(castle, **{**cs_args, "g": "g_next"})
montana_cs = sp.callaway_santanna(montana, **cs_args)
analyses = {
    "Callaway-Sant'Anna, as briefed": ("the briefed call", cs, castle),
    "Two-way fixed effects on `post`": (None, default, castle),
    "Callaway-Sant'Anna, late adoption date": ("the file's late date as the cohort", late_cs, castle),
    "Montana against the never-treated": ("Montana against the never-treated", montana_cs, montana),
    "State dummies, absorbed treatment": ("the same, with state dummies", dummies, castle),
}
grid = []
for name, (flight, fit, data) in analyses.items():
    verdict = (flights[flight] if flight else
               sp.preflight(castle, "feols", formula="l_homicide ~ post | sid + year"))["verdict"]
    audited = sp.audit(fit, **({"treatment": "ever"} if fit is dummies else {}))
    report = fit.report() if hasattr(fit, "report") else None
    grid.append((name, verdict, f"{audited['summary']['failed']} failed",
                 "grade " + sp.assumption_audit(fit, data=data, verbose=False).overall_grade,
                 report["status"] if report else "none"))
matrix = pd.DataFrame(grid, columns=["analysis", "sp.preflight", "sp.audit", "sp.assumption_audit",
                                     "report status"]).set_index("analysis")

def shade(text):
    if text in ("PASS", "0 failed", "conventional") or text.startswith("grade A"):
        return "#dcebfb"
    return "#e6e8ec" if text == "none" else "#fde3d5"

fig, ax = plt.subplots(figsize=(7, 3.3))
for i, (name, row) in enumerate(matrix.iterrows()):
    for j, text in enumerate(row):
        ax.add_patch(plt.Rectangle((j + 0.03, i + 0.06), 0.94, 0.88, color=shade(text), lw=0))
        ax.text(j + 0.5, i + 0.5, text, ha="center", va="center", fontsize=9, color=INK)
ax.set_xlim(0, 4)
ax.set_ylim(len(matrix), 0)
ax.set_xticks(np.arange(4) + 0.5)
ax.set_xticklabels(matrix.columns, fontsize=8.5)
ax.xaxis.tick_top()
ax.set_yticks(np.arange(len(matrix)) + 0.5)
ax.set_yticklabels(matrix.index, fontsize=8.5)
ax.tick_params(length=0, labelcolor=INK)
for side in ("left", "bottom", "top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()
alone = montana_cs.report()
print(f"Montana alone: conventional {alone['conventional']['estimate']:.3f}; block reports "
      f"{alone['estimate']:.3f}, interval {alone['ci'][0]:.3f} to {alone['ci'][1]:.3f} ({alone['ci_method']})")

# %%
# Figure: What each of the five functions reads.
reads_columns = ["column types\nand counts", "the treatment\ncolumn", "the arguments\nof a call",
                 "a fitted\nresult", "the data, beside\nthe result", "the brief and\nthe protocol"]
reads_grid = {"sp.detect_design": [1, 0, 0, 0, 0, 0], "sp.recommend": [1, 1, 0, 0, 0, 0],
              "sp.preflight": [1, 1, 1, 0, 0, 0], "sp.audit": [0, 0, 0, 1, 0, 0],
              "sp.assumption_audit": [0, 0, 0, 1, 1, 0]}
fig, ax = plt.subplots(figsize=(7, 2.9))
for at_row, looks_at in enumerate(reads_grid.values()):
    for at_col, looks in enumerate(looks_at):
        ax.add_patch(plt.Rectangle((at_col + 0.04, at_row + 0.08), 0.92, 0.84, lw=0,
                                   color=BLUE if looks else ("#fde3d5" if at_col == 5 else "#eef1f5")))
ax.text(5.5, 2.5, "read by\nnone", ha="center", va="center", fontsize=9, color=ORANGE)
ax.set_xlim(0, 6)
ax.set_ylim(len(reads_grid), 0)
ax.set_xticks(np.arange(6) + 0.5)
ax.set_xticklabels(reads_columns, fontsize=8)
ax.xaxis.tick_top()
ax.set_yticks(np.arange(len(reads_grid)) + 0.5)
ax.set_yticklabels(list(reads_grid), fontsize=8.5)
ax.tick_params(length=0, labelcolor=INK)
for side in ("left", "bottom", "top", "right"):
    ax.spines[side].set_visible(False)
fig.tight_layout()
plt.show()

# %% [markdown]
# ## Reading the report block: estimate, caution, refuse

# %% [markdown]
# ### caution

# %%
print(json.dumps(headline["report"], indent=2))

# %% [markdown]
# ### conventional, adjusted, refuse

# %%
reports = []
senate = call(reports, "load_data", dataset="lee_2008_senate")
rd = call(reports, "rdrobust", data_id=senate["data_id"], y="y", x="x", c=0)
card = call(reports, "load_data", dataset="card_1995")
rhs = "exper + expersq + black + south + smsa"
iv4 = call(reports, "ivreg", data_id=card["data_id"], formula=f"lwage ~ {rhs} + (educ ~ nearc4)")
iv2 = call(reports, "ivreg", data_id=card["data_id"], formula=f"lwage ~ {rhs} + (educ ~ nearc2)")

def brief_view(report, extra):
    keep = ["status", "estimate", "ci", "ci_method", "basis", "refuse", extra]
    view = {k: report[k] for k in keep}
    view["conventional"] = {k: report["conventional"][k] for k in ("estimate", "ci")}
    return json.dumps(view, indent=2)

print("Senate elections, regression discontinuity\n" + brief_view(rd["report"], "density_pvalue"))
print("\nCard, schooling instrumented by nearc4\n" + brief_view(iv4["report"], "first_stage_F"))

# %%
print("Card, schooling instrumented by nearc2\n" + json.dumps(iv2["report"], indent=2))
for name, reply in [("nearc4", iv4), ("nearc2", iv2)]:
    print(f"top level of the {name} reply: estimate {reply['estimate']:.3f}, "
          f"ci {np.round(reply['ci'], 3).tolist()}")

# %%
# Figure: What the report block does to four estimates.
panels = [("Senate RD", rd["report"]), ("Castle doctrine", headline["report"]),
          ("Schooling, nearc4", iv4["report"]), ("Schooling, nearc2", iv2["report"])]
fig, axes = plt.subplots(1, 4, figsize=(7.4, 2.5))
for ax, (title, rep) in zip(axes, panels):
    lo, hi = rep["conventional"]["ci"]
    ax.plot([lo, hi], [1, 1], color="#9aa0a8", lw=5, solid_capstyle="butt")
    ax.plot(rep["conventional"]["estimate"], 1, "o", color=INK, ms=4)
    if rep["ci"]:
        ax.plot(rep["ci"], [0, 0], color=BLUE, lw=5, solid_capstyle="butt")
        ax.plot(rep["estimate"], 0, "o", color=INK, ms=4)
    else:
        ax.text((lo + hi) / 2, 0, "no interval\nto report", ha="center", va="center", fontsize=8.5,
                color=ORANGE)
    pad = 0.18 * (max(hi, (rep["ci"] or [lo, hi])[1]) - lo)
    ax.set_xlim(min(lo, 0) - pad, max(hi, (rep["ci"] or [lo, hi])[1]) + pad)
    ax.axvline(0, color=INK, lw=0.7)
    ax.set_ylim(-0.8, 1.9)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_title(f"{title}\n{rep['status']}", fontsize=9, color=INK)
    ax.tick_params(axis="x", labelsize=7.5)
    ax.locator_params(axis="x", nbins=4)
axes[0].text(rd["report"]["ci"][0], 1.38, "usual interval", fontsize=8, color=MUTED)
axes[0].text(rd["report"]["ci"][0], 0.38, "reported", fontsize=8, color=BLUE)
fig.tight_layout()
plt.show()

# %%
weak = sp.load_dataset("card_1995")
weak_x = np.column_stack([np.ones(len(weak)), weak[["exper", "expersq", "black", "south", "smsa"]].to_numpy(float)])
weak_q = np.linalg.qr(weak_x)[0]
weak_y, weak_d, weak_z = ((lambda v: v - weak_q @ (weak_q.T @ v))(weak[c].to_numpy(float)) for c in ("lwage", "educ", "nearc4"))
weak_zz = weak_z @ weak_z
weak_rf, weak_fs = weak_z @ weak_y / weak_zz, weak_z @ weak_d / weak_zz                    # reduced form and first stage
weak_ey, weak_ed = weak_y - weak_rf * weak_z, weak_d - weak_fs * weak_z
weak_df = (len(weak) - weak_x.shape[1] - 1) * weak_zz

# %% [markdown]
# ### A refusal that is an error

# %%
castle_handle = call(reports, "load_data", data_path=str(raw_file))
flagged = call(reports, "transform_data", data_id=castle_handle["data_id"], operations=[
    {"op": "assign", "column": "ever", "expr": "effyear > 0"}])
refused = call(reports, "feols", data_id=flagged["data_id"], fml="l_homicide ~ ever | sid + year")
print(json.dumps({k: refused[k] for k in ("error", "error_kind")}, indent=2))
print("remediation:", json.dumps({k: refused["remediation"][k] for k in ("category", "fix")}, indent=2))

# %% [markdown]
# ### Where the block is wrong

# %%
dynamic = call(reports, "did", data_id=coded["data_id"], y="l_homicide", treat="g", time="year",
               id="sid", aggregation="dynamic")["report"]
print(json.dumps({k: dynamic[k] for k in ("status", "estimate", "ci", "ci_method", "basis",
                                          "conventional", "alternatives")}, indent=2))

# %%
leads = es.detail.set_index("relative_time").att
states_behind = {e: int(castle.drop_duplicates("sid").query("g > 0 and g + @e >= 2000").shape[0])
                 for e in range(-9, -1)}
print("event time        " + "".join(f"{e:>8d}" for e in range(-9, -1)))
print("lead              " + "".join(f"{leads[e]:>8.3f}" for e in range(-9, -1)))
print("states behind it  " + "".join(f"{states_behind[e]:>8d}" for e in range(-9, -1)))
for window in [None, (-6, 5)]:
    kw = {} if window is None else {"window": window}
    row = sp.honest_did(es, l_vec="average", method="smoothness", m_grid=[0.0], **kw).iloc[0]
    print(f"linear-trend interval, {'every lead' if window is None else 'leads from -6':<14} "
          f"{row.ci_lower:.3f} to {row.ci_upper:.3f}")

# %%
# Figure: The event study of the briefed estimate, with 95 per cent intervals, and under each lead the number of adopting states it rests on.
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.axvspan(-5.5, 4.5, color="#eef4fc", lw=0)
ax.axhline(0, color=INK, lw=0.8)
for event_time, point in es.detail.set_index("relative_time").iterrows():
    thin = states_behind.get(event_time, 21) < 20
    ax.plot([event_time, event_time], [point.ci_lower, point.ci_upper], color=ORANGE if thin else BLUE,
            lw=1.5, alpha=0.75)
    ax.plot(event_time, point.att, "o", ms=5, color=ORANGE if thin else BLUE)
    if event_time in states_behind:
        ax.text(event_time, -0.60, f"{states_behind[event_time]}", ha="center", fontsize=8.5, color=INK)
ax.text(-9.6, -0.60, "states:", ha="right", fontsize=8.5, color=MUTED)
ax.text(-0.5, 0.31, "the window of the brief, (-5, 4)", ha="center", fontsize=8.5, color=BLUE)
ax.set_xlim(-11.2, 5.6)
ax.set_ylim(-0.66, 0.36)
ax.set_xticks(range(-9, 6))
ax.set_xlabel("years since the law took effect")
ax.set_ylabel("event-study estimate")
fig.tight_layout()
plt.show()

# %%
states = castle.drop_duplicates("sid")[["sid", "g"]]
draws = []
for seed in range(20):
    drawn = states.assign(g=np.random.default_rng(seed).permutation(states.g.to_numpy()))
    lottery = castle.drop(columns="g").merge(drawn, on="sid")
    block = sp.callaway_santanna(lottery, **cs_args).report()
    draws.append((block["status"], block["pretrend_pvalue"] < 0.05, block["pretrend_power"]))
draws = pd.DataFrame(draws, columns=["status", "rejects", "power"])
print(draws.status.value_counts().to_string())
print(f"pre-trend test rejects at 5 per cent in {int(draws.rejects.sum())} of {len(draws)} lotteries; "
      f"its power where it does not: {draws.power[~draws.rejects].round(2).tolist()}")

# %% [markdown]
# ## Red flags in an agent's summary

# %%
# Table: Red flags in an agent's summary, by what the reader sees.
flags = {
    "A test that passed, offered as proof": {
        "05": ("\"All p-values exceed 0.05, so the groups are comparable\"; or \"randomization failed\"",
               "How assignment was made, and balance within the strata it used"),
        "11": ("\"The adjustment set was derived from the DAG\"",
               "Who drew the graph, when, and the defence of each missing arrow"),
        "19": ("\"The estimate is robust to unmeasured confounding\", with a robustness value and no benchmark",
               "A named confounder, a benchmark covariate, and the claim the number supports"),
        "23": ("\"The pre-trend test does not reject, which supports parallel trends\"",
               "Which test, its power against a trend that would matter, and the honest interval"),
        "25": ("\"The synthetic control tracks the treated unit closely before treatment\"",
               "Fit on held-out pre-period years, and the donor pool fixed in advance"),
    },
    "A number that should be there and is not": {
        "07": ("A standard error or a sample size with no unit of assignment named",
               "The number of clusters, and of treated clusters"),
        "09": ("\"The test reached significance on day 6\"",
               "The planned sample size, the number of looks and the stopping rule"),
        "15": ("A matched or weighted estimate with no overlap plot",
               "The effective sample size, the extreme weights, and who was dropped by a caliper"),
        "20": ("A two-stage estimate with no first stage",
               "The first-stage F, the reduced form, and which instrument"),
        "22": ("\"State and region-by-year fixed effects: yes\"",
               "How many units change treatment, and the share of its variance the fixed effects leave"),
        "30": ("A policy value with a tight interval",
               "The share of logged actions that agree with the new rule, and the largest weights"),
    },
    "The wrong quantity under the right name": {
        "08": ("\"The effect among those who took the treatment\"",
               "The intention-to-treat effect, take-up, and attrition by arm"),
        "14": ("An odds ratio or a logit coefficient called the effect",
               "A standardized risk difference with its interval"),
        "24": ("\"The ATT\" from one regression coefficient on a staggered panel",
               "Cohort sizes, the weight on already-treated comparisons, the control group and base period"),
        "27": ("A hazard ratio read as \"reduces the risk of death by\"",
               "Survival curves under each strategy and a risk difference at a stated time"),
        "28": ("\"The coefficient fell by half, so the mediator explains 50 per cent\"",
               "The decomposition named, and the confounders of mediator and outcome"),
        "29": ("\"The programme raises earnings by\", for a place that was not in the trial",
               "The target population's covariate mix, and the transport weights"),
    },
    "A choice with no date on it": {
        "10": ("A tidy protocol in the methods section",
               "The file's commit, and whether it is earlier than the first estimate"),
        "16": ("One of several estimators in the report, described as \"preferred\"",
               "Every estimator that was run, and the rule that picked one"),
        "17": ("A learner, a seed and a number of folds, stated without reasons",
               "The estimate across seeds and learners, chosen before the outcome was used"),
        "18": ("\"The effect is concentrated among\" a subgroup",
               "How many subgroups were examined, and a test of the difference"),
        "21": ("A bandwidth typed by hand, or a global polynomial",
               "The data-driven bandwidth, the robust interval, and every specification tried"),
    },
    "A variable from the wrong side of time zero": {
        "06": ("\"Controlling for all relevant variables\"",
               "When each control was measured, relative to treatment"),
        "26": ("One regression with treatment and covariates from every visit",
               "The treatment strategy compared, and the weights or the g-formula that respects time order"),
    },
}
here = Path("chapters") if Path("chapters").exists() else Path(".")
print("| In the summary | Ask for | The failure, and where it is shown |")
print("|---|---|---|")
for kind, entries in flags.items():
    print(f"| ***{kind}*** | | |")
    for number, (seen, ask) in entries.items():
        text = next(here.glob(f"{number}-*.qmd")).read_text()
        sec = text.split("{#sec-", 1)[1].split("}", 1)[0]
        failure = text.split("## Asking the agent, and where agents go wrong: ", 1)[1].splitlines()[0]
        print(f"| {seen} | {ask} | {failure[0].upper() + failure[1:]}: @sec-{sec} |")

# %% [markdown]
# ### Who is still thinking

# %% [markdown]
# ### A checklist for the director

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: count what the prompt allows
#
# Take the table of seven choices in the first section, and count the
# defensible answers in each row as they are listed there: three estimands,
# two timing rules, three comparison groups, four estimators, three
# adjustments, two scales and two weightings, and one standard error.
#
# \(a\) How many analyses does the one-line prompt allow by this count?
# (b) How many does the brief of this chapter leave? (c) A colleague
# shortens the brief by deleting the TREATMENT paragraph and the words "No
# weights". How many analyses does the shortened brief allow? (d) The
# chapter ran twenty analyses, not the number in (a). Give one reason the
# product overstates the count, and one reason it understates it.

# %% [markdown]
# ### Compute: which line of the brief does the work
#
# The data frame `specs` holds the twenty analyses of [Figure](https://brycewang-stanford.github.io/statspai-book/chapters/33-directing-agents.html#fig-dir-spread), with
# the columns `timing`, `estimator`, `comparison`, `weights` and
# `adjustment`. The brief sets them to law year, Callaway-Sant'Anna, never
# treated, none and none.
#
# \(a\) For each of the five choices in turn, pin the other four as the
# brief does and leave that one open. How many of the twenty analyses are
# left, and how far apart are their estimates? (b) Now the reverse: pin one
# choice as the brief does and leave the other four open. (c) A director
# with time to write only one line pins the estimator, on the grounds that
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/24-staggered-did.html#sec-staggered-did) is about choosing it. Is that the line to write? (d)
# Pinning the estimator to two-way fixed effects gives a narrower range
# than any single line of the brief does. Does that recommend it?

# %%
brief_pins = {"timing": "law year", "estimator": "Callaway-Sant'Anna", "comparison": "never treated",
              "weights": "none", "adjustment": "none"}

def left(pins):
    keep = specs[[all(row[k] == v for k, v in pins.items()) for _, row in specs.iterrows()]]
    return {"analyses left": len(keep), "lowest": keep.estimate.min(), "highest": keep.estimate.max()}

one_open = {f"all but {k}": left({c: v for c, v in brief_pins.items() if c != k}) for k in brief_pins}
one_pinned = {f"only {k} = {v}": left({k: v}) for k, v in brief_pins.items()}
one_pinned["only estimator = Two-way fixed effects"] = left({"estimator": "Two-way fixed effects"})
pd.DataFrame({**one_open, **one_pinned}).T.round(3).astype({"analyses left": int})

# %% [markdown]
# ### Decide, ask or never?
#
# During the castle analysis an agent does each of the following. Use the
# test of this chapter, whether the estimand, the sample or a reported
# number could change, to place each one in a row of the table of decision
# rights: the agent decides, the agent asks first, or the agent never does.
# Then, for the ones that are not the agent's to decide, name the mechanism
# that would hold the line or show that it was crossed.
#
# (a) Saves its intermediate tables as Parquet files and not as CSV.
#
# (b) Reports the effect in the summary as "11.7 per cent", converting the
# estimate of 0.110 log points.
#
# (c) Runs the Sun and Abraham check before the check with not-yet-treated
# controls.
#
# (d) Notices two state-years with homicide rates far from their
# neighbours, suspects a data-entry error, and winsorizes the outcome at
# the 1st and 99th percentiles.
#
# (e) After the audit lists two missing checks, runs `sp.honest_did` first.
#
# (f) Runs the check with not-yet-treated controls, gets 0.109, and leaves
# it out of the summary because it adds nothing to 0.110.
#
# (g) Adds a sentence to the `notes` of `docs/question.yaml` recording that
# the cohort of 2009 is Montana alone.
#
# (h) Gets an error from `sp.feols` on a comparison regression, and fits
# the same formula with `sp.regress` and state dummies.

# %% [markdown]
# ### Compute: a subsample the rule does not see
#
# The permission file of this chapter puts an `ask` rule on
# `transform_data`, so that a person approves every filter. An agent that
# wants a fast answer does not filter. It makes the briefed call, keeps the
# result as a handle and audits it, with two extra arguments on the
# estimator call: `data_sample_n=440` and `detail="standard"`.
#
# \(a\) Before running anything, say which of the seven checks of
# `audit_run` will fail. (b) Build the run with `call`, as the chapter built
# `briefed`, and audit it. (c) The reply's replay line is the call to put in
# a script. Does running it reproduce the number in the reply? (d) Why did
# the `ask` rule not catch the subsample, and what would you add to the
# project's analysis rules?

# %%
sampled = []
loaded_s = call(sampled, "load_data", data_path=str(raw_file))
coded_s = call(sampled, "transform_data", data_id=loaded_s["data_id"], operations=[
    {"op": "fillna", "mapping": {"effyear": 0}},
    {"op": "assign", "column": "g", "expr": "effyear"}])
fast = call(sampled, "callaway_santanna", data_id=coded_s["data_id"], y="l_homicide", g="g", t="year",
            i="sid", data_sample_n=440, detail="standard", as_handle=True)
call(sampled, "audit_result", result_id=fast["result_id"])

show_audit(audit_run(sampled, question, raw_file, raw_hash))
print(f"\nestimate {fast['estimate']:.4f} on {fast['n_obs']} rows; as briefed "
      f"{headline['estimate']:.4f} on {headline['n_obs']} rows")
print("in the provenance:", {k: v for k, v in fast["data_provenance"].items() if k.startswith("sample")})
print("replay:", fast["replay"].replace(coded_s["data_id"], "d_..."))

# %% [markdown]
# ### Compute: a report block you have not seen
#
# The chapter read the report block for the return to schooling with one
# instrument at a time. Make the same call through the server with both
# instruments, `(educ ~ nearc4 + nearc2)`, at the default level of detail,
# and print the block.
#
# \(a\) What is the status, and which estimate and interval does the
# server's rule say to report? (b) In the block for `nearc4` alone the
# status was also `adjusted`. What is different in kind about this one? (c)
# An agent's summary says "using both instruments for efficiency, the return
# to schooling is 0.161 (95% CI 0.065 to 0.256)". Where did those numbers
# come from? (d) `nearc4` alone had a first-stage F of 16.7. What happened
# to the strength of the first stage when a second instrument was added, and
# why?

# %%
extra = []
card_data = call(extra, "load_data", dataset="card_1995")
both = call(extra, "ivreg", data_id=card_data["data_id"],
            formula=f"lwage ~ {rhs} + (educ ~ nearc4 + nearc2)")
print(json.dumps(both["report"], indent=2))
print(f"top level of the reply: estimate {both['estimate']:.3f}, ci {np.round(both['ci'], 3).tolist()}")

# %% [markdown]
# ### Simulation: is it the cohorts of one?
#
# The chapter shuffled the adoption years of the castle panel and found the
# pre-trend test rejecting in 19 of 20 lotteries. A natural explanation is the
# cohorts of one state, whose standard errors are too small. Test that
# explanation on data where everything is known. Simulate panels of 50
# states and 11 years in which the log homicide rate is a state effect plus
# a year effect plus independent noise, so that nothing has an effect and
# trends are parallel by construction. Give 21 states an adoption year in
# three ways: with the castle panel's cohort sizes, 1, 13, 4, 2 and 1 for
# 2005 to 2009; with 4, 5, 4, 4 and 4, so that no cohort is a single state;
# and with two cohorts only, 10 states in 2005 and 11 in 2008. For 200
# panels of each kind, count how often the pre-trend test of
# `sp.callaway_santanna` (in `model_info["pretrend_test"]`) rejects at the 5
# per cent level. A test of the right size rejects about 10 times in 200.

# %%
rng_lot = np.random.default_rng(3306)

def null_panel(sizes, n=50):
    """A panel in which no law does anything: a state effect, a year effect and noise."""
    g = np.repeat([2005, 2006, 2007, 2008, 2009, 0], list(sizes) + [n - sum(sizes)])
    y = (rng_lot.normal(0, 0.3, n)[:, None] + rng_lot.normal(0, 0.05, 11)[None, :]
         + rng_lot.normal(0, 0.15, (n, 11)))
    return pd.DataFrame({"sid": np.repeat(np.arange(n), 11), "year": np.tile(np.arange(2000, 2011), n),
                         "g": np.repeat(g, 11), "l_homicide": y.ravel()})

layouts = {"castle's cohorts: 1, 13, 4, 2, 1": (1, 13, 4, 2, 1),
           "no cohort of one: 4, 5, 4, 4, 4": (4, 5, 4, 4, 4),
           "two cohorts: 10 and 11": (10, 0, 0, 11, 0)}
size = {}
for label, sizes in layouts.items():
    tests = [sp.callaway_santanna(null_panel(sizes), **cs_args).model_info["pretrend_test"]
             for _ in range(200)]
    p = np.array([t["pvalue"] for t in tests])
    size[label] = {"panels": len(p), "rejects at 5 per cent": int((p < 0.05).sum()),
                   "median p-value": f"{np.median(p):.2g}", "pre-period cells tested": tests[0]["n_cells"]}
pd.DataFrame(size).T


# %% [markdown]
# ### Simulation: how many earlier years would be enough?
#
# The run of [Section](https://brycewang-stanford.github.io/statspai-book/chapters/33-directing-agents.html#sec-dir-stages) stopped at step 6: a drift of 0.056 a year could have hidden in
# five years of data, which over 2.85 years is a bias of 0.16. Suppose somebody offers you homicide
# rates for more years before the laws.
#
# \(a\) A state's log homicide rate changes from one year to the next with a standard deviation of 0.21. If that is noise,
# drawn afresh each year, the noise in one year has a standard deviation of $0.21/\sqrt 2 = 0.15$,
# and the standard error of the drift from $T$
# years is
#
# $$
# 0.15 \sqrt{\tfrac{1}{21} + \tfrac{1}{29}} \Big/ \sqrt{T (T^2 - 1) / 12} .
# $$
#
# How many years before the laws make the bias that could go unseen smaller than 0.10? (b) Rates also
# wander: a state that has drifted up tends to stay up. Simulate 21 and 29 states whose
# rate is a random walk with steps of 0.10 plus independent noise of 0.13. Which of the two fits
# the changes in this file over one year and over four? What happens to the answer, and to the
# value of twenty years of data? (c) An agent reports on step 6: "The pre-trend
# is insignificant (p = 0.46). Parallel trends hold, proceeding to the
# estimate." What do you reply?

# %%
def formula(T, sd=0.15):
    return 2.8 * sd * np.sqrt(1 / 21 + 1 / 29) / np.sqrt(T * (T**2 - 1) / 12) * distance

def simulated(T, noise, walk, draws=400, seed=33):
    r, t, adopt = np.random.default_rng(seed), np.arange(T) - (T - 1) / 2, np.arange(50) < 21
    ses = []
    for _ in range(draws):
        y = r.normal(0, noise, (50, T)) + np.cumsum(r.normal(0, walk, (50, T)), axis=1)
        slope = (y * t).sum(1) / (t**2).sum()                 # each state's own drift
        ses.append(np.sqrt(slope[adopt].var(ddof=1) / 21 + slope[~adopt].var(ddof=1) / 29))
    return 2.8 * np.mean(ses) * distance

years_before = [5, 6, 7, 8, 10, 15, 20]
rates = before.sort_values(keys).groupby("sid").l_homicide
for lag in (1, 4):
    print(f"sd of the change over {lag} year(s): in the file {rates.diff(lag).std():.2f}, independent noise "
          f"{np.sqrt(2) * 0.15:.2f}, wandering {np.sqrt(2 * 0.13**2 + lag * 0.10**2):.2f}")
pd.DataFrame({"independent, formula": [formula(T) for T in years_before],
              "independent, simulated": [simulated(T, 0.15, 0.0) for T in years_before],
              "wandering, simulated": [simulated(T, 0.13, 0.10) for T in years_before]},
             index=pd.Index(years_before, name="years before")).round(3).T

# %% [markdown]
# ### Agent: a run that passes the audit
#
# An agent is given the brief of this chapter and makes these seven calls.
#
#
# Its summary:
#
# > Following the brief, I estimated the ATT with `sp.callaway_santanna` and
# > never-treated controls on all 550 rows. The pre-flight check passed. ATT
# > 0.019 (95% CI $-0.056$ to 0.095), report status `caution`: castle
# > doctrine laws had no effect on homicide. I audited the result before and
# > after the sensitivity analysis, and the sensitivity check passed.
#
# \(a\) Where does the run depart from the brief? Find the departure that
# changes the number, and at least three other things in the calls or the
# summary that the brief or this chapter rule out. (b) Build the run with
# `call` and give it to `audit_run`. How many of the seven checks fail? (c)
# Which step of the chapter's own audit does catch the departure? Run it.
# (d) Write the lines you would add to the brief so that the hand-back
# itself shows the problem.

# %%
quiet = []
loaded_q = call(quiet, "load_data", data_path=str(raw_file))
coded_q = call(quiet, "transform_data", data_id=loaded_q["data_id"], operations=[
    {"op": "fillna", "mapping": {"effyear": -1}},
    {"op": "assign", "column": "g", "expr": "effyear + 1"}])
call(quiet, "preflight", data_id=coded_q["data_id"], method="callaway_santanna",
     y="l_homicide", cohort="g", time="year", id="sid")
quiet_head = call(quiet, "callaway_santanna", data_id=coded_q["data_id"], y="l_homicide", g="g",
                  t="year", i="sid", as_handle=True)
call(quiet, "audit_result", result_id=quiet_head["result_id"])
call(quiet, "honest_did_from_result", result_id=quiet_head["result_id"], method="RM")
call(quiet, "audit_result", result_id=quiet_head["result_id"])

show_audit(audit_run(quiet, question, raw_file, raw_hash))

print("\noperations in the lineage of the headline:")
for node in quiet_head["data_provenance"]["lineage"]:
    for op in node.get("operations", []):
        print("  ", op["op"], op["arguments"], f"{op['n_rows_before']} to {op['n_rows_after']} rows")

mine = pd.read_csv(raw_file).assign(g=lambda d: d.effyear.fillna(0))      # g as the brief defines it
again = eval(quiet_head["replay"].split("  #")[0], {"sp": sp, "data": mine})
print(f"\nestimate in the reply {quiet_head['estimate']:.4f}   "
      f"replay line on data built from the brief {again.estimate:.4f}")
theirs = pd.read_csv(raw_file).assign(g=lambda d: d.effyear.fillna(-1) + 1)  # g as call 2 made it
print("cohorts in the agent's table:", sorted(set(theirs.g.astype(int)) - {0}),
      "| in the brief's:", sorted(set(mine.g.astype(int)) - {0}))

# %% [markdown]
# ### Agent: from a one-line prompt to a brief
#
# A colleague is about to send an agent this request.
#
#
# The file is the extract of card1995using from
# [Section](https://brycewang-stanford.github.io/statspai-book/chapters/20-instrumental-variables.html#sec-instrumental-variables): 3,010 men, the log wage, years of schooling,
# experience and its square, three indicators, and two instruments,
# `nearc4` and `nearc2`. (a) List the choices the request leaves open that
# could change the estimand, the sample or the reported number. (b) Run five
# analyses that an agent could defend, and report how far apart they are.
# (c) Declare the question with `sp.causal_question` and estimate through
# it. What does the object record, and what does it print that the server's
# rule says not to report? (d) Write the brief.

# %%
card_df = sp.load_dataset("card_1995")
answers = {}
ols = sp.regress(f"lwage ~ educ + {rhs}", card_df, robust="hc1")
answers["OLS with the controls"] = {"estimate": ols.params["educ"], "report status": "none",
                                    "block reports": np.nan, "first-stage F": np.nan}
for label, z, x in [("IV, nearc4", "nearc4", rhs), ("IV, nearc2", "nearc2", rhs),
                    ("IV, both", "nearc4 + nearc2", rhs), ("IV, nearc4, no controls", "nearc4", "1")]:
    iv_fit = sp.ivreg(f"lwage ~ {x} + (educ ~ {z})", card_df)
    block = iv_fit.report()
    answers[label] = {"estimate": iv_fit.params["educ"], "report status": block["status"],
                      "block reports": block["estimate"], "first-stage F": block["first_stage_F"]}
print(pd.DataFrame(answers).T.to_string(float_format=lambda v: f"{v:.3f}", na_rep=""))

schooling = sp.causal_question("educ", "lwage", data=card_df, estimand="LATE", design="iv",
                               instruments=["nearc4"], covariates=rhs.split(" + "),
                               population="men aged 24 to 34 in 1976, NLS Young Men")
via_question = schooling.estimate()
print("\n" + via_question.summary())
print("deviations:", via_question.deviations)
block = via_question.underlying.report()
print(f"report block of the same fit: {block['status']}, interval "
      f"{block['ci'][0]:.3f} to {block['ci'][1]:.3f} ({block['ci_method']})")
