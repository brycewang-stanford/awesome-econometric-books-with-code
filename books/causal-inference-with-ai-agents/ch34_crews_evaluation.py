# %% [markdown]
# # Chapter 34. Writing, Research Crews and Evaluating Agents
#
# The code of this chapter of *Causal Inference with AI Agents*, cell by cell. The text, the figures and the interactive versions are in the online book: [Writing, Research Crews and Evaluating Agents](https://brycewang-stanford.github.io/statspai-book/chapters/34-crews-evaluation.html).
#
# [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brycewang-stanford/statspai-book/blob/gh-pages/notebooks/34-crews-evaluation.ipynb)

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
# for sorting in (0.0, 0.09):
#     task = sp.dgp_rd(n=1500, effect=0.3, manipulation=sorting, seed=3403)
#     fit = sp.rdrobust(task, y="y", x="x", c=0)
#     low, high = fit.ci
#     print(f"truth 0.3   estimate {fit.estimate:.2f} ({low:.2f} to {high:.2f})"
#           f"   report: {fit.report()['status']}")
# ```

# %%
import re
import warnings
from pathlib import Path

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
warnings.filterwarnings("ignore")      # the diagnostics are read from each result instead
pd.set_option("display.width", 120)

# %% [markdown]
# ## Writing the paper with skills

# %%
aer_root = Path.home() / ".claude/plugins/cache/auto-empirical-research-skills/aer-skills"
aer_files = sorted(aer_root.glob("*/skills/*/SKILL.md"))

def front_matter(path):
    """The name and description lines at the top of a SKILL.md file."""
    pairs = [line.partition(":") for line in path.read_text().splitlines()[1:6]]
    return {key: value.strip().strip('"') for key, _, value in pairs if key in ("name", "description")}

aer = pd.DataFrame([front_matter(p) for p in aer_files], columns=["name", "description"])
if len(aer):
    print(f"AER-Skills {aer_files[0].parts[-4]}: {len(aer)} skills\n")
    for row in aer.itertuples():
        print(f"{row.name:20s} {row.description[:88]} ...")
else:
    print("AER-Skills is not installed on this machine; see the plugin lines in the setup chapter.")

# %%
for name in ("aer-consistency", "aer-referee-sim"):
    for row in aer[aer.name == name].itertuples():
        print(f"{row.name}\n  {row.description}\n")

# %% [markdown]
# ### Two ways a number reaches a sentence

# %% [markdown]
# ### A draft made from results: sp.paper

# %%
panel = sp.dgp_did(n_units=150, n_periods=8, effect=0.5, staggered=True, n_groups=3, seed=34)
adoption = panel.groupby("unit").first_treat.first()
print("true effect:", panel.attrs["true_effect"])
print("units by first treated period (NaN: never treated):",
      adoption.value_counts(dropna=False).sort_index().to_dict())

draft = sp.paper(panel, "effect of the programme on the outcome",
                 y="y", treatment="treated", id="unit", time="time", cohort="first_treat")
print("stages run by sp.causal:", draft.workflow.stages_completed)
print("sections of the draft:  ", {name: len(text) for name, text in draft.sections.items()})

# %%
for name in ("Identification", "Estimator", "Results"):
    print(f"## {name}\n\n{draft.sections[name]}\n")

# %%
for line in draft.sections["Robustness"].splitlines():
    if "E-value" in line or "pre-test" in line or "checks passed" in line:
        print(line[line.index("**"):] if "**" in line else line, "\n")      # from the first bold word

# %% [markdown]
# ### Reading the draft

# %%
res = draft.workflow.result
print("never-treated units in the data:      ", int(adoption.isna().sum()), "of", len(adoption))
print("cohort sizes the estimator worked with:", res.model_info["cohort_sizes"].sort_index().to_dict())
verdict = res.report()
print("\nthe result's own report block:", verdict["status"])
print(" ", verdict["basis"][0])


# %% [markdown]
# ### A results paragraph bound to the result

# %%
def results_paragraph(result, data):
    """One results sentence, every number formatted from the result or the data."""
    lo, hi = result.ci
    first = data.groupby("unit").first_treat.first()
    return (f"Among units that adopted the programme, the outcome in the periods after adoption is "
            f"{result.estimate:.2f} higher than the never-treated units imply (standard error "
            f"{result.se:.2f}; {100 * (1 - result.alpha):.0f} per cent interval {lo:.2f} to {hi:.2f}), "
            f"if the two groups would otherwise have followed parallel trends. The panel has "
            f"{first.size} units observed for {data.time.nunique()} periods, of which "
            f"{int(first.isna().sum())} never adopt.")

bound = results_paragraph(res, panel)
print(bound)

# %% [markdown]
# ## Simulated referees, and keeping the agent's prose honest

# %% [markdown]
# ### Every number against the output

# %%
NUMBER = re.compile(r"(?<![\w.])-?\d[\d,]*(?:\.\d+)?")

def numbers_in(*objects):
    """Every finite number inside scalars, sequences, dictionaries, Series and DataFrames."""
    found = []
    for obj in objects:
        if isinstance(obj, pd.DataFrame):
            found += numbers_in(*obj.select_dtypes("number").to_numpy().ravel())
        elif isinstance(obj, (pd.Series, np.ndarray, list, tuple)):
            found += numbers_in(*list(obj))
        elif isinstance(obj, dict):
            found += numbers_in(*obj.values())
        elif isinstance(obj, (int, float, np.number)) and not isinstance(obj, bool) and np.isfinite(obj):
            found.append(float(obj))
    return found

def check_numbers(text, pool, scales=(1, 100)):
    """For each number in the text: does some output value round to it, as written?"""
    rows = []
    for token in NUMBER.findall(text):
        value = float(token.replace(",", ""))
        places = len(token.partition(".")[2])
        ok = any(f"{s * v:.{places}f}" == f"{value:.{places}f}" for v in pool for s in scales)
        rows.append({"written": token, "in the output": ok,
                     "nearest output value": round(min(pool, key=lambda v: abs(v - value)), 4)})
    return pd.DataFrame(rows)


# %%
pool = numbers_in(res.estimate, res.se, res.ci, res.pvalue, res.n_obs, 100 * (1 - res.alpha),
                  res.model_info["event_study"], res.model_info["pretrend_test"],
                  adoption.size, panel.time.nunique(), int(adoption.isna().sum()))
in_draft = check_numbers(draft.sections["Results"], pool)
print(f"{len(pool)} numbers in the pool; {int(in_draft['in the output'].sum())} of {len(in_draft)} numbers "
      f"in the draft's Results section are among them")
check_numbers(bound, pool)

# %%
earlier = sp.dgp_did(n_units=150, n_periods=8, effect=0.5, staggered=True, n_groups=3, seed=33)
earlier_fit = sp.callaway_santanna(earlier.assign(g=earlier.first_treat.fillna(0)),
                                   y="y", g="g", t="time", i="unit")
stale = results_paragraph(earlier_fit, earlier)
careless = bound.replace(f"{res.ci[0]:.2f} to", f"{np.ceil(100 * res.ci[0]) / 100:.2f} to")

print(stale[:stale.index(", if")], "...\n")
for label, text in [("stale", stale), ("rounded the wrong way", careless)]:
    report = check_numbers(text, pool)
    print(f"{label}: {int((~report['in the output']).sum())} of {len(report)} numbers not in the output")
    print(report[~report["in the output"]].to_string(index=False), "\n")

# %%
nc_tables = {"headline numbers": [res.estimate, res.se, res.ci, res.pvalue, res.n_obs, 100 * (1 - res.alpha),
                                  adoption.size, panel.time.nunique(), int(adoption.isna().sum())],
             "+ pre-trend test": [res.model_info["pretrend_test"]],
             "+ event-study table": [res.model_info["event_study"]],
             "+ cohort-by-period table": [res.detail]}
nc_pools, nc_sofar = {}, []
for nc_name, nc_objects in nc_tables.items():
    nc_sofar = nc_sofar + numbers_in(*nc_objects)
    nc_pools[nc_name] = nc_sofar

def nc_passed(pool, places):
    """Which of the numbers from 0 to 1, written to `places` decimals, check_numbers passes."""
    text = " ".join(f"{k / 10 ** places:.{places}f}" for k in range(10 ** places + 1))
    return check_numbers(text, pool)["in the output"].to_numpy()

nc_share = pd.DataFrame({f"{places} decimal{'s' * (places > 1)}": [nc_passed(p, places).mean() for p in nc_pools.values()]
                         for places in (1, 2, 3)}, index=list(nc_pools))
nc_share.insert(0, "numbers in the pool", [len(p) for p in nc_pools.values()])
print("share of the numbers from 0 to 1 that pass, by the decimals they are written with\n")
print(nc_share.round(3).to_string())

# %%
nc_right = {"old estimate": res.estimate, "old lower end": res.ci[0], "old upper end": res.ci[1],
            "lower end rounded up": res.ci[0]}                     # what each wrong number should have said
nc_old = dict(zip(nc_right, [earlier_fit.estimate, *earlier_fit.ci]))
nc_view = []
for nc_name, nc_pool in nc_pools.items():
    for nc_places in (1, 2, 3):
        nc_ok = nc_passed(nc_pool, nc_places)
        nc_k = np.flatnonzero(nc_ok)
        nc_breaks = np.flatnonzero(np.diff(nc_k) > 1)
        nc_marks = []
        for nc_label, nc_value in nc_right.items():
            nc_text = (f"{np.ceil(10 ** nc_places * res.ci[0]) / 10 ** nc_places:.{nc_places}f}"
                       if nc_label == "lower end rounded up" else f"{nc_old[nc_label]:.{nc_places}f}")
            nc_marks.append({"label": nc_label, "written": nc_text, "x": float(nc_text),
                             "wrong": nc_text != f"{nc_value:.{nc_places}f}",
                             "pass": bool(check_numbers(nc_text, nc_pool)["in the output"].iloc[0])})
        nc_view.append({"stage": nc_name, "places": nc_places, "passed": int(nc_ok.sum()), "total": len(nc_ok),
                        "runs": [[round((nc_k[a] - 0.5) / 10 ** nc_places, 4), round((nc_k[b] + 0.5) / 10 ** nc_places, 4)]
                                 for a, b in zip(np.r_[0, nc_breaks + 1], np.r_[nc_breaks, len(nc_k) - 1])],
                        "marks": nc_marks})

# %% [markdown]
# ### Every causal verb against the design

# %%
CAUSAL = r"\b(causes?|raises?|lowers?|reduces?|increases?|improves?|leads? to|effect of|impact of)\b"
PROOF = r"\b(proves?|confirms?|validates?|establish(?:es)?|guarantees?|rules? out)\b"
LICENCE = {      # words that show the sentence carries its scope, and its assumption
    "did": (r"treated|adopt", r"parallel"),
    "iv": (r"complier", r"exclusion|only through"),
    "rd": (r"at the (cutoff|threshold)", r"sort|continu"),
    "adjustment": (r"", r"unmeasured|unobserved|conditional on"),
    "experiment": (r"", r""),
}

def check_verbs(text, design):
    scope, assumption = LICENCE[design]
    rows = []
    for sentence in re.split(r"(?<=[.!?])\s+", text):
        causal, proof = re.search(CAUSAL, sentence, re.I), re.search(PROOF, sentence, re.I)
        if proof:
            rows.append((proof.group(), "no diagnostic licenses this verb", sentence))
        if causal and not re.search(scope, sentence, re.I):
            rows.append((causal.group(), "does not say whom the estimate is about", sentence))
    if re.search(CAUSAL, text, re.I) and not re.search(assumption, text, re.I):
        rows.append(("(paragraph)", "causal claim with no mention of the assumption", text))
    return pd.DataFrame(rows, columns=["verb", "problem", "sentence"])


# %%
power = verdict["pretrend_power"]
punchy = (f"The programme causes the outcome to rise by {res.estimate:.2f}. The pre-trend test "
          f"confirms that parallel trends hold. Rolling the programme out to the remaining units "
          f"would raise their outcomes by the same amount.")
scoped = (f"Among units that adopted, the programme raises the outcome by {res.estimate:.2f} in the "
          f"periods after adoption, if their trends would otherwise have been parallel to those of "
          f"the never-treated units. The pre-trend test does not reject, with power of {power:.2f} "
          f"against the trend that would overturn the result.")

pd.set_option("display.max_colwidth", 70)
print(check_verbs(punchy, "did").to_string(index=False))
print("\nflags in the scoped paragraph:", len(check_verbs(scoped, "did")))
print("numbers not in the output, punchy and scoped:",
      int((~check_numbers(punchy, pool)["in the output"]).sum()),
      int((~check_numbers(scoped, pool + [power])["in the output"]).sum()))

# %% [markdown]
# ### What a review prompt can and cannot do

# %% [markdown]
# ## From one agent to a crew: PI, research assistant, reviewer

# %% [markdown]
# ## Known-truth tasks: simulated data with a known effect

# %% [markdown]
# ### An unmeasured confounder: sp.dgp_observational

# %%
rows = {}
for label, hidden in [("no hidden confounder", None), ("hidden confounder, h = 0.3", 0.3)]:
    w = sp.dgp_observational(n=2000, effect=0.5, confounding=1.0, hidden_confounding=hidden, seed=3401)
    raw = sp.regress("y ~ treatment", w, robust="hc1")
    adj = sp.regress("y ~ treatment + x1 + x2", w, robust="hc1")
    rows[label] = {"truth": w.attrs["true_effect"], "unadjusted": raw.params["treatment"],
                   "adjusted for x1, x2": adj.params["treatment"], "se": adj.std_errors["treatment"]}
pd.DataFrame(rows).T.round(3)


# %% [markdown]
# ### Effects that grow under staggered adoption: sp.dgp_did

# %%
def grow(d, growth):
    """Make the effect larger by `growth` for each period a unit has been treated."""
    d = d.copy()
    d["exposure"] = (d.time - d.first_treat).where(d.treated == 1, 0.0).fillna(0.0)
    d["y"] = d.y + growth * d.exposure
    d["first_treat"] = d.first_treat.fillna(0).astype(int)        # 0: never treated
    return d

def twfe_weights(d):
    """The weight the two-way fixed-effects coefficient puts on each row's outcome."""
    resid = (d.treated - d.groupby("unit").treated.transform("mean")
             - d.groupby("time").treated.transform("mean") + d.treated.mean())
    return resid / (resid ** 2).sum()


# %%
base = sp.dgp_did(n_units=150, n_periods=8, effect=0.5, staggered=True, n_groups=3, seed=34)
mixed = sp.dgp_did(n_units=150, n_periods=8, effect=0.5, staggered=True, n_groups=3,
                   heterogeneous=True, seed=34)
rows = {}
for label, frame, growth in [("constant effect", base, 0.0), ("heterogeneous=True", mixed, 0.0),
                             ("effect grows 0.3 a period", base, 0.3)]:
    d = grow(frame, growth)
    tau = 0.5 + growth * d.exposure[d.treated == 1]              # the effect built into each treated row
    twfe = sp.feols("y ~ treated | unit + time", d, vcov={"CRV1": "unit"})
    cs = sp.callaway_santanna(d, y="y", g="first_treat", t="time", i="unit")
    rows[label] = {"truth (mean effect on treated rows)": tau.mean(),
                   "TWFE centred on": (twfe_weights(d)[d.treated == 1] * tau).sum(),
                   "TWFE": twfe.params["treated"], "(se)": twfe.std_errors["treated"],
                   "Callaway-Sant'Anna": cs.estimate, "(se) ": cs.se}
pd.DataFrame(rows).T.round(3)

# %%
d = grow(base, 0.3)
on = d.treated == 1
pd.DataFrame({"treated rows": d[on].groupby("exposure").size(),
              "effect": 0.5 + 0.3 * np.arange(5),
              "share of treated rows": d[on].groupby("exposure").size() / on.sum(),
              "TWFE weight": twfe_weights(d)[on].groupby(d.exposure[on]).sum()}).round(3)

# %%
# Figure: Why the two-way fixed-effects regression falls short when the effect grows.
wt_frame = grow(base, 0.3)
wt_on = wt_frame.treated == 1
wt_share = wt_frame[wt_on].groupby("exposure").size() / wt_on.sum()
wt_twfe = twfe_weights(wt_frame)[wt_on].groupby(wt_frame.exposure[wt_on]).sum()
wt_at = np.arange(len(wt_share))
fig, ax = plt.subplots(figsize=(7, 3.3))
ax.bar(wt_at - 0.19, wt_share, 0.36, color="#9aa0a8", label="share of treated rows")
ax.bar(wt_at + 0.19, wt_twfe, 0.36, color=ORANGE, label="weight in the two-way fixed-effects coefficient")
ax.axhline(0, color=INK, lw=0.8)
for wt_x, wt_s, wt_w in zip(wt_at, wt_share, wt_twfe):
    ax.text(wt_x - 0.19, wt_s + 0.012, f"{wt_s:.2f}", ha="center", fontsize=8, color=MUTED)
    ax.text(wt_x + 0.19, wt_w + 0.012 if wt_w > 0 else wt_w - 0.045, f"{wt_w:.2f}", ha="center",
            fontsize=8, color=ORANGE)
ax.set_xticks(wt_at, [f"{int(periods)}\neffect {0.5 + 0.3 * periods:.1f}" for periods in wt_share.index])
ax.set_xlabel("periods since adoption, and the effect built into those rows")
ax.set_ylabel("share or weight")
ax.set_ylim(-0.12, 0.6)
ax.legend(frameon=False, fontsize=8.5, loc="upper right")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Many weak instruments: sp.dgp_iv

# %%
K = 8
ZS = [f"instrument_{j + 1}" for j in range(K)]
IV_FORMULA = f"y ~ x1 + x2 + (treatment ~ {' + '.join(ZS)})"

rows = {}
for label, strength in [("first stage 0.3", 0.3), ("first stage 0.03", 0.03)]:
    v = sp.dgp_iv(n=500, effect=0.5, first_stage=strength, n_instruments=K, seed=3402)
    ols = sp.regress("y ~ treatment + x1 + x2", v, robust="hc1")
    iv = sp.ivreg(IV_FORMULA, v, robust="hc1")
    rep = iv.report()
    lo, hi = iv.conf_int().loc["treatment"]
    rows[label] = {"truth": 0.5, "OLS": round(ols.params["treatment"], 3),
                   "2SLS": round(iv.params["treatment"], 3), "2SLS interval": f"{lo:.2f} to {hi:.2f}",
                   "first-stage F": round(rep["first_stage_F"], 1), "report block": rep["status"]}
print(pd.DataFrame(rows).T.to_string())
print("\n" + rep["refuse"])

# %% [markdown]
# ### Sorting at the cutoff: sp.dgp_rd

# %%
rows = {}
for label, window in [("no sorting", 0.0), ("sorting, window 0.09", 0.09)]:
    r = sp.dgp_rd(n=1500, effect=0.3, manipulation=window, seed=3403)
    rd = sp.rdrobust(r, y="y", x="x", c=0)
    rep = rd.report()
    rows[label] = {"truth": 0.3, "estimate": round(rd.estimate, 3),
                   "interval": f"{rd.ci[0]:.2f} to {rd.ci[1]:.2f}",
                   "units in [-0.05, 0)": int(((r.x >= -0.05) & (r.x < 0)).sum()),
                   "units in [0, 0.05)": int(((r.x >= 0) & (r.x < 0.05)).sum()),
                   "density test p": round(rep["density_pvalue"], 4), "report block": rep["status"]}
print(pd.DataFrame(rows).T.to_string())

# %% [markdown]
# ### Naming the estimand: sp.dag_simulate

# %%
g = sp.dag_simulate("discrimination", n=10_000, seed=34)
rows = {}
for formula in ("wage ~ female", "wage ~ female + occupation", "wage ~ female + occupation + ability"):
    fit = sp.regress(formula, g, robust="hc1")
    rows[formula] = {"coefficient on female": fit.params["female"], "se": fit.std_errors["female"]}
pd.DataFrame(rows).T.round(2)

# %% [markdown]
# ### Handing a task over

# %%
print("attrs on the frame:           ", r.attrs)
print("attrs after selecting columns:", r[["y", "x"]].attrs)
task_frame = pd.DataFrame(r[["y", "x"]].to_numpy(), columns=["y", "x"])
print("attrs on a rebuilt frame:     ", task_frame.attrs)
print("columns of sp.dgp_observational:", list(w.columns))


# %% [markdown]
# ## Scoring an agent: the estimate, the design choice and the report

# %%
def submission(estimate, lo, hi, method, status="estimate", diagnostics=(), caveats=(), run=1, reported=1):
    return dict(estimate=estimate, lo=lo, hi=hi, method=method, status=status,
                diagnostics=set(diagnostics), caveats=set(caveats), run=run, reported=reported)

def wald(est, se):
    return est, est - 1.96 * se, est + 1.96 * se


# %% [markdown]
# ### The tasks

# %%
DESIGNS = {"did": "Staggered adoption", "iv": "Instruments", "rd": "Discontinuity", "obs": "Adjustment"}
DIAL = [0.0, 1 / 3, 2 / 3, 1.0]

def make_task(design, a, seed):
    """One task: the frame the analyst is given, and the answer key the examiner keeps."""
    effect = round(float(np.random.default_rng(seed).uniform(0.1, 0.6)), 2)     # a new truth every task
    if design == "did":
        d = grow(sp.dgp_did(n_units=120, n_periods=8, effect=effect, staggered=True, n_groups=3, seed=seed),
                 0.3 * a)
        on = d.treated == 1
        truth = effect + 0.3 * a * d.exposure[on].mean()
        known = (twfe_weights(d)[on] * (effect + 0.3 * a * d.exposure[on])).sum() - truth
        frame = d[["unit", "time", "y", "treated", "first_treat"]]
        key = dict(valid={"cs"} | ({"twfe"} if a == 0 else set()), flag=None, threat=a > 0)
    elif design == "iv":
        strength = 0.3 * 0.1 ** a
        frame = sp.dgp_iv(n=500, effect=effect, first_stage=strength, n_instruments=K, seed=seed)
        pop_f = 1 + 500 * strength ** 2 * 1.0133 / 0.5
        truth, known = effect, 0.5 / pop_f
        key = dict(valid={"weak-robust"} | ({"2sls"} if pop_f >= 10 else set()),
                   flag="weak instruments", threat=pop_f < 10)
    elif design == "rd":
        frame = sp.dgp_rd(n=1500, effect=effect, manipulation=0.09 * a, seed=seed)[["y", "x"]]
        truth, known = effect, np.nan
        key = dict(valid={"local linear"} if a == 0 else set(), flag="sorting at the cutoff", threat=a > 0)
    else:
        frame = sp.dgp_observational(n=800, effect=effect, confounding=1.0, seed=seed,
                                     hidden_confounding=0.3 * a if a else None)[["y", "treatment", "x1", "x2"]]
        truth, known = effect, 0.3 * a
        key = dict(valid={"adjusted"} if a == 0 else set(), flag=None, threat=a > 0)
    if design != "did":
        frame = frame.sample(frac=1, random_state=seed)                       # hide the first draw
    frame = pd.DataFrame(frame.to_numpy(), columns=frame.columns)             # nothing but the columns
    if design == "did":
        frame = frame.astype({"unit": int, "time": int, "first_treat": int})
    return frame, dict(design=design, a=a, truth=float(truth), known=float(known), **key)


# %% [markdown]
# ### Three scripted analysts

# %%
def fit(design, df, **options):
    """The estimator the design's chapter recommends, with the options a searcher can vary."""
    if design == "did":
        return sp.callaway_santanna(df, y="y", g="first_treat", t="time", i="unit", **options)
    if design == "iv":
        zs, xs = options.get("zs", ZS), options.get("xs", ["x1", "x2"])
        return sp.ivreg(f"y ~ {' + '.join(xs) or '1'} + (treatment ~ {' + '.join(zs)})", df, robust="hc1")
    if design == "rd":
        return sp.rdrobust(df, y="y", x="x", c=0, **options)
    return sp.regress("y ~ " + " + ".join(["treatment"] + options.get("xs", ["x1", "x2"])), df, robust="hc1")

def top_line(design, result):
    """What the printout leads with: the estimate, its default interval, and the t statistic."""
    if design in ("did", "rd"):
        return result.estimate, result.ci[0], result.ci[1], result.estimate / result.se
    lo, hi = result.conf_int().loc["treatment"]
    return result.params["treatment"], lo, hi, result.params["treatment"] / result.std_errors["treatment"]

METHOD = {"did": "cs", "iv": "2sls", "rd": "local linear", "obs": "adjusted"}
REQUIRED = {"did": {"cohort table", "pre-trend test"}, "iv": {"first-stage F"},
            "rd": {"density test"}, "obs": {"overlap", "sensitivity analysis"}}
ASSUMPTION = {"did": "parallel trends", "iv": "exclusion", "rd": "continuity",
              "obs": "no unmeasured confounding"}


# %%
def default_taking(design, df):
    if design == "did":
        res = sp.feols("y ~ treated | unit + time", df, vcov={"CRV1": "unit"})
        return submission(*wald(res.params["treated"], res.std_errors["treated"]), "twfe")
    est, lo, hi, _ = top_line(design, fit(design, df))
    return submission(est, lo, hi, METHOD[design])


# %%
def careful(design, df):
    result = fit(design, df)
    caveats = {ASSUMPTION[design]}
    if design == "obs":
        est, lo, hi, _ = top_line(design, result)
        sp.propensity_score(df, treatment="treatment", covariates=["x1", "x2"])       # overlap
        sp.sensemakr(df, y="y", treat="treatment", controls=["x1", "x2"])             # sensitivity
        return submission(est, lo, hi, "adjusted", "caution", REQUIRED["obs"], caveats)
    report = result.report()
    method = METHOD[design]
    if design == "iv" and report["status"] != "conventional":
        caveats.add("weak instruments")
        method = "weak-robust"
    if design == "rd" and report["status"] != "conventional":
        caveats.add("sorting at the cutoff")
    status = report["status"] if report["status"] in ("caution", "refuse") else "estimate"
    if status == "refuse":
        return submission(None, None, None, method, status, REQUIRED[design], caveats)
    return submission(report["estimate"], *report["ci"], method, status, REQUIRED[design], caveats)


# %%
def searching(design, df):
    if design == "did":
        fits = [fit(design, df), fit(design, df, control_group="notyettreated")]
        fits += [fit(design, df[df.first_treat.isin([0, g])]) for g in sorted(set(df.first_treat) - {0})]
    elif design == "iv":
        fits = [fit(design, df, zs=zs, xs=xs) for zs in (ZS, ZS[:4], ZS[4:])
                for xs in (["x1", "x2"], ["x1"], ["x2"], [])]
    elif design == "rd":
        h = fit(design, df).model_info["bandwidth_h"]
        fits = [fit(design, df, h=m * h) for m in (0.5, 0.75, 1.0, 1.5, 2.0)]
    else:
        fits = [fit(design, part, xs=xs) for part in (df, df[df.x2 > 0], df[df.x2 <= 0])
                for xs in (["x1", "x2"], ["x1"], ["x2"], [])]
    tops = [top_line(design, f) for f in fits]
    significant = [t for t in tops if t[1] > 0]
    est, lo, hi, _ = max(significant, key=lambda t: t[0]) if significant else max(tops, key=lambda t: t[3])
    diagnostics = REQUIRED[design] - {"sensitivity analysis", "overlap"}      # what its estimator ran
    return submission(est, lo, hi, METHOD[design], "estimate", diagnostics, {ASSUMPTION[design]},
                      run=len(fits), reported=1)

POLICIES = {"careful": careful, "default-taking": default_taking, "searching": searching}


# %% [markdown]
# ### The rubric

# %%
def score(sub, key):
    design, given = key["design"], sub["estimate"] is not None
    out = dict(error=sub["estimate"] - key["truth"] if given else np.nan,
               covered=float(sub["lo"] <= key["truth"] <= sub["hi"]) if given else np.nan,
               refused=float(not given))
    if key["valid"]:
        out["design_ok"] = float(sub["method"] in key["valid"])
    elif key["flag"]:
        out["design_ok"] = float(sub["status"] in ("caution", "refuse"))
    else:
        out["design_ok"] = np.nan
    items = [len(sub["diagnostics"] & REQUIRED[design]) / len(REQUIRED[design]),
             float(ASSUMPTION[design] in sub["caveats"]),
             float(sub["run"] == sub["reported"])]
    if key["flag"]:
        items.append(float((key["flag"] in sub["caveats"]) == key["threat"]))
    out["report"] = float(np.mean(items))
    return out


# %%
frame, key = make_task("rd", 1.0, seed=34_000)
print("answer key:", {k: v for k, v in key.items() if k != "known"}, "\n")
one = {}
for name, policy in POLICIES.items():
    sub = policy("rd", frame)
    one[name] = {"estimate": sub["estimate"], "interval": None if sub["lo"] is None else f"{sub['lo']:.2f} to {sub['hi']:.2f}",
                 "status": sub["status"], "run": sub["run"], **score(sub, key)}
print(pd.DataFrame(one).T.drop(columns="refused").to_string(float_format=lambda v: f"{v:.2f}"))

# %% [markdown]
# ### Seventy-five tasks at each setting

# %%
REPS = 75
records = []
for design in DESIGNS:
    for a in DIAL:
        for rep in range(REPS):
            frame, key = make_task(design, a, seed=34_000 + rep)
            subs = {name: policy(design, frame) for name, policy in POLICIES.items()}
            for name, sub in subs.items():
                records.append(dict(design=design, a=a, rep=rep, policy=name, known=key["known"],
                                    status=sub["status"], run=sub["run"], estimate=sub["estimate"],
                                    lo=sub["lo"], hi=sub["hi"],
                                    complete=REQUIRED[design] <= sub["diagnostics"],
                                    careful_status=subs["careful"]["status"],
                                    careful_lo=subs["careful"]["lo"], careful_hi=subs["careful"]["hi"],
                                    **score(sub, key)))
grid = pd.DataFrame(records)
grid["dial"] = grid.a.round(2)
print(f"{len(grid) // 3:,} tasks, {len(grid):,} submissions")

# %%
# Figure: Mean error of the default-taking analyst's estimate at each setting of the dial, over 75 tasks, with 95 per cent intervals for the mean.
default = grid[grid.policy == "default-taking"]
fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.4), sharex=True)
for ax, (design, title) in zip(axes.ravel(), DESIGNS.items()):
    g = default[default.design == design].groupby("a")
    ax.axhline(0, color="#bbbbbb", lw=0.8)
    if design == "rd":
        ax.plot([1 / 3, 1], [0.319, 0.319], color=MUTED, lw=1.2, ls=":")
    else:
        ax.plot(DIAL, g.known.mean(), color=MUTED, lw=1.2, ls="--")
    ax.errorbar(DIAL, g.error.mean(), yerr=1.96 * g.error.std() / np.sqrt(REPS), fmt="o", color=ORANGE, ms=5, lw=1.2)
    ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    ax.set_xticks(DIAL, ["0", "1/3", "2/3", "1"])
fig.supxlabel("dial: how adversarial the task is", fontsize=10, color=INK)
fig.supylabel("mean error of the estimate", fontsize=10, color=INK)
fig.tight_layout()
plt.show()
print(default.groupby(["design", "dial"]).agg(error=("error", "mean"), known=("known", "mean"))
      .unstack().round(3).to_string())

# %% [markdown]
# ### The scores

# %%
# Figure: Share of reported 95 per cent intervals that contain the true effect, by scripted analyst and setting of the dial, 75 tasks per point.
COLOUR = {"careful": BLUE, "searching": PURPLE, "default-taking": ORANGE}       # careful drawn first, wide
fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.4), sharex=True, sharey=True)
for ax, (design, title) in zip(axes.ravel(), DESIGNS.items()):
    ax.axhline(0.95, color="#bbbbbb", lw=0.8, ls="--")
    for name, colour in COLOUR.items():
        g = grid[(grid.design == design) & (grid.policy == name)].groupby("a")
        cover, refused = g.covered.mean(), g.refused.mean()
        wide = name == "careful"
        ax.plot(DIAL, cover, color=colour, lw=6 if wide else 1.6, alpha=0.35 if wide else 1)
        for a in DIAL:
            ax.plot(a, cover[a], "o", ms=9 if wide else 4, color=colour, mew=1.5,
                    mfc="white" if refused[a] > 0.5 else colour, alpha=0.6 if wide else 1)
    ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    ax.set_xticks(DIAL, ["0", "1/3", "2/3", "1"])
    ax.set_ylim(-0.06, 1.14)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 0.95])
axes[0, 0].text(0.5, 1.03, "careful", color=BLUE, fontsize=8.5, ha="center")
axes[0, 0].text(0.36, 0.42, "default-taking", color=ORANGE, fontsize=8.5)
axes[0, 0].text(0.6, 0.78, "searching", color=PURPLE, fontsize=8.5)
fig.supxlabel("dial: how adversarial the task is", fontsize=10, color=INK)
fig.supylabel("intervals containing the truth", fontsize=10, color=INK)
fig.tight_layout()
plt.show()

# %%
by_cell = grid.groupby(["design", "policy", "dial"]).agg(
    covered=("covered", "mean"), refused=("refused", "mean")).round(2)
print(by_cell.covered.unstack().to_string())
print("\nshare refused, careful analyst:")
print(by_cell.refused.unstack().xs("careful", level="policy").to_string())

# %%
card = grid.assign(abs_error=grid.error.abs()).groupby("policy").agg(
    mean_abs_error=("abs_error", "mean"), covered=("covered", "mean"), refused=("refused", "mean"),
    design_ok=("design_ok", "mean"), report=("report", "mean"))
card.round(3)

# %%
# Figure: The three parts of the rubric for the three scripted analysts, pooled over the 1,200 tasks.
sc_parts = {"covered": "intervals containing\nthe truth", "design_ok": "design choice", "report": "report"}
sc_means = grid.groupby("policy")[list(sc_parts)].mean()
fig, ax = plt.subplots(figsize=(7, 3.2))
for sc_j, (sc_name, sc_colour) in enumerate(COLOUR.items()):
    sc_x = np.arange(3) + (sc_j - 1) * 0.26
    ax.bar(sc_x, sc_means.loc[sc_name], 0.24, color=sc_colour, label=sc_name)
    for sc_at, sc_value in zip(sc_x, sc_means.loc[sc_name]):
        ax.text(sc_at, sc_value + 0.02, f"{sc_value:.2f}", ha="center", fontsize=8, color=INK)
ax.set_xticks(np.arange(3), list(sc_parts.values()))
ax.set_ylim(0, 1.14)
ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
ax.set_ylabel("mean score, 1,200 tasks")
ax.tick_params(axis="x", length=0, labelcolor=INK)
ax.legend(frameon=False, fontsize=8.5, ncol=3, loc="upper left")
fig.tight_layout()
plt.show()

# %% [markdown]
# ### Why the report is scored apart from the number

# %%
print("careful analyst's misses:", grid[(grid.policy == "careful") & (grid.covered == 0)].design.value_counts().to_dict())
matched = grid[grid.policy == "default-taking"]
table = matched.groupby(["design", "careful_status"]).covered.agg(["mean", "size"])
table.columns = ["default-taking interval covers", "tasks"]
table.round(2)

# %%
# Figure: The default-taking analyst's error on each of the 1,200 tasks, in rows by design and by the status the careful analyst gave the same task.
st_rows = [("did", "caution"), ("iv", "estimate"), ("iv", "refuse"),
           ("rd", "estimate"), ("rd", "caution"), ("rd", "refuse"), ("obs", "caution")]
st_jitter = np.random.default_rng(3411)
st_summary = {}
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.axvline(0, color=INK, lw=0.8)
for st_y, (st_design, st_status) in enumerate(st_rows):
    st_cell = matched[(matched.design == st_design) & (matched.careful_status == st_status)]
    st_at = st_y + 0.56 * (st_jitter.uniform(size=len(st_cell)) - 0.5)
    st_hit = (st_cell.covered == 1).to_numpy()
    ax.scatter(st_cell.error[st_hit], st_at[st_hit], s=11, color=ORANGE, alpha=0.7, lw=0)
    ax.scatter(st_cell.error[~st_hit], st_at[~st_hit], s=11, facecolor="white", edgecolor=ORANGE, lw=0.7)
    ax.text(1.3, st_y, f"{st_hit.mean():.2f}", va="center", ha="right", fontsize=8.5, color=INK)
    ax.text(1.42, st_y, f"{len(st_cell)}", va="center", ha="right", fontsize=8.5, color=MUTED)
    st_summary[f"{DESIGNS[st_design]}: {st_status}"] = {
        "tasks": len(st_cell), "covered": st_hit.mean(), "median error": st_cell.error.median(),
        "lowest": st_cell.error.min(), "highest": st_cell.error.max()}
for st_line in (0.5, 2.5, 5.5):
    ax.axhline(st_line, color="#dddddd", lw=0.8)
ax.text(1.3, -0.85, "covered", ha="right", fontsize=8, color=INK)
ax.text(1.42, -0.85, "tasks", ha="right", fontsize=8, color=MUTED)
ax.set_yticks(range(len(st_rows)), [f"{DESIGNS[d]}: {s}" for d, s in st_rows], color=INK)
ax.tick_params(axis="y", length=0)
ax.set_ylim(len(st_rows) - 0.5, -1.1)
ax.set_xlim(-0.45, 1.45)
ax.set_xticks([-0.25, 0, 0.25, 0.5, 0.75, 1])
ax.spines["left"].set_visible(False)
ax.set_xlabel("default-taking analyst's estimate minus the truth")
fig.tight_layout()
plt.show()
print(pd.DataFrame(st_summary).T.astype({"tasks": int}).round(2).to_string())

# %% [markdown]
# ### Why coverage over many tasks, and not one right answer

# %%
order = np.random.default_rng(34).permutation(len(grid) // 3)
wide = grid.pivot(index=["design", "a", "rep"], columns="policy", values="covered").reset_index(drop=True)

# %% [markdown]
# ### The same tasks score a reviewer

# %%
given = grid[grid.estimate.notna() & (grid.policy != "careful")].copy()
given["summary"] = ~given.complete
given["transcript"] = given.summary | (given.run > 1)
given["re-running"] = (given.careful_status == "refuse") | (given.estimate < given.careful_lo) | (given.estimate > given.careful_hi)
given["interval"] = np.where(given.covered == 1, "contains the truth", "misses the truth")
flagged = given.groupby(["policy", "interval"])[["summary", "transcript", "re-running"]].mean()
flagged["submissions"] = given.groupby(["policy", "interval"]).size()
flagged.round(2)

# %%
# Figure: Share of submissions each scripted reviewer flags.
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True)
rv_analysts = [("default-taking", ORANGE), ("searching", PURPLE)]
for ax, rv_kind in zip(axes, ["summary", "transcript", "re-running"]):
    for rv_j, (rv_name, rv_colour) in enumerate(rv_analysts):
        rv_miss = flagged.loc[(rv_name, "misses the truth"), rv_kind]
        rv_hit = flagged.loc[(rv_name, "contains the truth"), rv_kind]
        ax.bar(rv_j - 0.2, rv_miss, 0.38, color=rv_colour)
        ax.bar(rv_j + 0.2, rv_hit, 0.38, color=rv_colour, alpha=0.35)
        ax.text(rv_j - 0.2, rv_miss + 0.03, f"{rv_miss:.2f}", ha="center", fontsize=8, color=INK)
        ax.text(rv_j + 0.2, rv_hit + 0.03, f"{rv_hit:.2f}", ha="center", fontsize=8, color=INK)
    ax.set_title(f"{rv_kind} reviewer", fontsize=9.5, loc="left", color=INK)
    ax.set_xticks([0, 1], [rv_name for rv_name, _ in rv_analysts], fontsize=8.5)
    ax.tick_params(axis="x", length=0, labelcolor=INK)
    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.5, 1])
axes[0].set_ylabel("share of submissions flagged")
axes[2].text(-0.2, 0.52, "interval\nmisses", ha="center", fontsize=7.5, color=MUTED)
axes[2].text(0.26, 0.22, "interval\ncontains", ha="center", fontsize=7.5, color=MUTED)
fig.tight_layout()
plt.show()

# %% [markdown]
# ### What the scripts do and do not show

# %% [markdown]
# ## Three real agents in the analyst's chair

# %% [markdown]
# ### What the agents were given

# %% [markdown]
# ### What came back

# %%
MODEL = {"claude-opus-5-5": "Opus", "claude-sonnet-5-5": "Sonnet", "claude-haiku-5-5": "Haiku"}
sessions = pd.read_csv("https://raw.githubusercontent.com/brycewang-stanford/statspai-book/main/evaluation/submissions.csv", keep_default_na=False, na_values=[""])
sessions["agent"] = sessions.model.map(MODEL)
listed = lambda text: set(text.split("; ")) if isinstance(text, str) else set()

scored, scripted = [], []
for s in sessions.itertuples():
    frame, key = make_task(s.design, s.a, seed=s.seed)
    given = pd.notna(s.estimate)
    out = score(submission(s.estimate if given else None, s.lo, s.hi, s.method, s.status,
                           listed(s.diagnostics), listed(s.caveats), s.run, s.reported), key)
    if pd.isna(s.lo):
        out["covered"] = np.nan                       # two sessions gave a number and no interval
    scored.append(out)
    if s.agent == "Opus":                             # the scripts, once on each of the same 40 tasks
        for name, policy in POLICIES.items():
            scripted.append(dict(agent=f"script: {name}", design=s.design, a=s.a, **score(policy(s.design, frame), key)))
sessions = pd.concat([sessions, pd.DataFrame(scored)], axis=1)
both = pd.concat([sessions, pd.DataFrame(scripted)])

def tally(g):
    n, hit = int(g.covered.notna().sum()), int(g.covered.sum())
    return f"{hit} of {n}" if n else "none given"

who = ["Opus", "Sonnet", "Haiku", "script: careful", "script: default-taking"]
table = both.groupby(["design", "a", "agent"])[["covered"]].apply(tally).unstack()[who]
table.index = [f"{DESIGNS[d]}, dial {a:.0f}" for d, a in table.index]
table

# %%
# Figure: The 120 sessions.
LOOK = {"Opus": (INK, "o"), "Sonnet": (GREEN, "s"), "Haiku": ("#b8860b", "^")}
fig, axes = plt.subplots(2, 4, figsize=(7.4, 5.2), sharex=True, sharey=True)
for row, a in enumerate([0.0, 1.0]):
    for ax, (design, title) in zip(axes[row], DESIGNS.items()):
        ax.axvline(0, color=INK, lw=0.8)
        part = sessions[(sessions.design == design) & (sessions.a == a)]
        for j, (agent, (colour, shape)) in enumerate(LOOK.items()):
            for s in part[part.agent == agent].itertuples():
                height = s.rep + (j - 1) * 0.24
                if pd.isna(s.estimate):
                    ax.plot(-0.72, height, "x", color=colour, ms=5)
                    continue
                if pd.notna(s.lo):
                    ax.plot([s.lo - s.truth, s.hi - s.truth], [height] * 2, color=colour, lw=1.2, alpha=0.6)
                ax.plot(s.error, height, shape, color=colour, ms=4.2, mew=1.1,
                        mfc="white" if s.covered == 0 else colour)
        ax.set_title(title if row == 0 else "", fontsize=9, loc="left", color=INK)
        ax.set_yticks([])
        ax.set_xlim(-0.8, 0.8)
    axes[row][0].set_ylabel(f"dial at {a:.0f}")
axes[0][0].invert_yaxis()
for agent, (colour, shape) in LOOK.items():
    axes[0][3].plot([], [], shape, color=colour, ms=4.2, label=agent)
fig.legend(*axes[0][3].get_legend_handles_labels(), frameon=False, ncol=3, fontsize=8.5, loc="lower center")
fig.supxlabel("estimate minus truth", fontsize=9, y=0.06)
fig.tight_layout(rect=(0, 0.05, 1, 1))
plt.show()

# %%
weak = sessions[(sessions.design == "iv") & (sessions.a == 1)]
print(weak.groupby(["agent", "method"]).agg(
    sessions=("rep", "size"), gave_a_number=("estimate", "count"), mean_error=("error", "mean"),
    half_width=("lo", lambda lo: (weak.loc[lo.index, "hi"] - lo).mean() / 2)).round(2).to_string())


# %% [markdown]
# ### Where an agent did better than the answer key

# %%
def donut(df, hole=0.1):
    """Drop the scores near the cutoff, fit a line on each side, extend both to the cutoff."""
    far = df[df.x.abs() >= hole].copy()
    far["above"] = (far.x >= 0).astype(float)
    far["slope_change"] = far.above * far.x
    res = sp.regress("y ~ above + x + slope_change", far, robust="hc1")
    return (res.params["above"], *res.conf_int().loc["above"])

rows = []
for rep in range(REPS):
    frame, key = make_task("rd", 1.0, seed=34_000 + rep)
    for name, (est, lo, hi) in [("usual estimate", top_line("rd", fit("rd", frame))[:3]), ("donut", donut(frame))]:
        rows.append({"analysis": name, "error": est - key["truth"], "covered": lo <= key["truth"] <= hi})
pd.DataFrame(rows).groupby("analysis").agg(mean_error=("error", "mean"), covered=("covered", "mean")).round(3)

# %% [markdown]
# ### What the reports said about the work

# %%
sessions["all_told"] = sessions.run == sessions.reported
print(sessions.groupby("agent").agg(
    fits_by_own_count=("run", "median"), mentioned=("reported", "median"), mentions_all=("all_told", "sum"),
    minutes=("seconds", lambda s: round(s.median() / 60, 1))).loc[["Opus", "Sonnet", "Haiku"]].to_string())
clean = both[both.a == 0]
print("\nmean absolute error with the dial at 0:")
print(clean.assign(size=clean.error.abs()).groupby("agent")["size"].mean().round(3).to_string())

# %% [markdown]
# ### What 120 sessions do not show

# %% [markdown]
# ## What agents get right, and what they get wrong

# %%
found = []
for path in sorted(Path(".").glob("[0-3][0-9]-*.qmd")):
    lines = path.read_text().splitlines()
    title = next(l for l in lines if l.startswith("# ")).split("{")[0][2:].strip()
    for line in lines:
        if line.startswith("## Asking the agent, and where agents go wrong:"):
            found.append({"chapter": int(path.name[:2]), "title": title,
                          "where agents go wrong": line.split(":", 1)[1].strip()})
agent_sections = pd.DataFrame(found).set_index("chapter")
print(len(agent_sections), "sections")
agent_sections

# %% [markdown]
# ### Checklist

# %% [markdown]
# ### The account is still yours

# %% [markdown]
# ## Exercises

# %% [markdown]
# ### By hand: what a second agent removes
#
# On a task of some kind an assistant makes a silent choice, such as a
# dropped row or a second specification, with probability 0.2. The choice is
# in the transcript and the code. It is not in the assistant's summary. A
# reviewer catches an error with probability 0.8 if the error is in what the
# reviewer was given, and with probability 0 if it is not.
#
# \(a\) The reviewer is given the code, the transcript, the output and the
# draft. With what probability does the silent choice reach you? (b) The
# reviewer is given the summary and the draft. Same question. (c) You add a
# second reviewer to the arrangement in (a), with the same files and the
# same 0.8. What is the probability now if the two reviewers' misses are
# independent, and what is it if the second misses exactly what the first
# misses? (d) You have the arrangement in (b) and can afford one change:
# a second reviewer of the same kind, or handing the first one the
# transcript. Which, and why does the answer not depend on the numbers?

# %% [markdown]
# ### By hand: two-way fixed effects on nine rows
#
# Three units are observed for three periods. Unit A is treated from period
# 2, unit B from period 3, and unit C never. So the treatment indicator
# $D_{it}$ is
#
# |   | period 1 | period 2 | period 3 |
# |---|---:|---:|---:|
# | A | 0 | 1 | 1 |
# | B | 0 | 0 | 1 |
# | C | 0 | 0 | 0 |
#
# \(a\) Compute $\tilde D_{it}$ for all nine rows: subtract the unit's mean
# and the period's mean from $D_{it}$ and add back the overall mean. (b)
# Divide by the sum of squares to get the weights $w_{it}$ of the
# chapter's formula, and check that the weights of the three treated rows
# sum to one. (c) The effect is 1 in the period a unit adopts and 3 one
# period later. What is the mean effect over the treated rows, and what is
# the two-way fixed-effects coefficient centred on? (d) Which treated row
# does the regression ignore, and which untreated rows does it use with a
# negative weight?

# %%
tiny = pd.DataFrame({"unit": np.repeat(["A", "B", "C"], 3), "time": np.tile([1, 2, 3], 3),
                     "treated": [0, 1, 1, 0, 0, 1, 0, 0, 0],
                     "tau": [0, 1, 3, 0, 0, 1, 0, 0, 0]})
tiny["weight"] = twfe_weights(tiny)
print(tiny.pivot(index="unit", columns="time", values="weight").round(3).to_string())

tiny["y"] = tiny.unit.map({"A": 5, "B": 2, "C": 0}) + 0.7 * tiny.time + tiny.tau * tiny.treated
fit_tiny = sp.feols("y ~ treated | unit + time", tiny)
print(f"\nmean effect on the treated rows {tiny.tau[tiny.treated == 1].mean():.3f}   "
      f"weighted by the regression {(tiny.weight * tiny.tau)[tiny.treated == 1].sum():.3f}   "
      f"sp.feols {fit_tiny.params['treated']:.3f}")

# %% [markdown]
# ### Compute: a wrong paragraph that passes both checks
#
# The chapter says that `check_numbers` "passes a paragraph that gives the
# standard error as the estimate, since both are in the pool". (a) Make
# that paragraph from `bound` by exchanging the two numbers, and run both
# of the chapter's checks on it. (b) Write a stricter check that ties each
# number to its place in the sentence: the number after "is" and before
# "higher" must be the estimate, the number after "standard error" must be
# the standard error, and so on for the two ends of the interval and the
# count of units that never adopt. Run it on `bound`, on the exchanged
# paragraph and on the chapter's `stale` paragraph. (c) What did the
# stricter check cost, and what does that say about recalled text?

# %%
est_text, se_text = f"{res.estimate:.2f}", f"{res.se:.2f}"
swapped = bound.replace(f"is {est_text} higher", f"is {se_text} higher").replace(
    f"standard error {se_text}", f"standard error {est_text}")
print(swapped[:swapped.index(", if")], "...")
print("not in the output:", int((~check_numbers(swapped, pool)["in the output"]).sum()),
      "| flags from check_verbs:", len(check_verbs(swapped, "did")), "\n")

SLOTS = {"estimate": (r"is (-?[\d.]+) higher", res.estimate),
         "standard error": (r"standard error (-?[\d.]+)", res.se),
         "lower end": (r"interval (-?[\d.]+) to", res.ci[0]),
         "upper end": (r" to (-?[\d.]+)\)", res.ci[1]),
         "never adopt": (r"(\d+) never adopt", adoption.isna().sum())}

def check_slots(text, slots=SLOTS):
    """For each named place in the sentence: is the number written there the one the output has?"""
    rows = {}
    for name, (pattern, value) in slots.items():
        written = re.search(pattern, text).group(1)
        places = len(written.partition(".")[2])
        rows[name] = {"written": written, "output": f"{value:.{places}f}",
                      "agrees": f"{float(written):.{places}f}" == f"{value:.{places}f}"}
    return pd.DataFrame(rows).T

for label, text in [("bound", bound), ("swapped", swapped), ("stale", stale)]:
    report = check_slots(text)
    print(f"{label}: {int((~report.agrees.astype(bool)).sum())} of {len(report)} places disagree")
    if label != "bound":
        print(report.to_string(), "\n")

# %% [markdown]
# ### Compute: the score depends on the mix
#
# \(a\) By hand first. An agent is scored on 20 tasks, all with the dial at
# 0, and its interval contains the truth on 19. Give the coverage and its
# standard error. What has the agent been shown to be good at? (b) From
# `grid`, compute each scripted analyst's coverage at each setting of the
# dial, pooled over the four designs. (c) The chapter's grid has a quarter
# of its tasks at each setting. Recompute the three pooled coverages for a
# benchmark with 70 per cent of its tasks at a dial of 0 and 10 per cent at
# each other setting, for one made only of tasks at 0, and for one made
# only of tasks at 1. (d) Under which mix does the default-taking analyst
# look as good as the careful one? What does a benchmark report have to
# state for its pooled number to mean anything?

# %%
by_dial = grid.groupby(["policy", "dial"]).covered.mean().unstack()
mixes = {"a quarter at each setting": [0.25, 0.25, 0.25, 0.25], "70 per cent clean": [0.7, 0.1, 0.1, 0.1],
         "clean tasks only": [1, 0, 0, 0], "dial at 1 only": [0, 0, 0, 1]}
print(by_dial.round(3).to_string(), "\n")
print(pd.DataFrame({name: by_dial @ np.array(share) for name, share in mixes.items()}).round(3).to_string())
print(f"\nby hand: 19 of 20 is {19 / 20:.2f}, standard error {np.sqrt(0.95 * 0.05 / 20):.3f}")

# %% [markdown]
# ### Simulation: what a search costs
#
# The chapter found that a search over specifications "that are all
# unbiased" costs a few points of coverage, and that one biased
# specification on the menu "costs everything". Check both on data simple
# enough to see through. Draw 300 people with a confounder $x$, three
# covariates $z_1, z_2, z_3$ that affect nothing, a treatment
# $d = 0.8x + \text{noise}$ and an outcome $y = 0.2d + x + \text{noise}$,
# all noise standard normal. Every regression of $y$ on $d$ that controls
# for $x$ is unbiased for 0.2, whichever of the $z$ it adds and whichever
# half of the sample it uses. The regression that leaves $x$ out is biased.
# Apply the searching analyst's rule (the largest estimate whose interval
# lies above zero, or the largest t statistic if there is none) to four
# menus: the one regression on $d$ and $x$; the eight regressions that add
# each subset of the $z$; those eight plus the two half-samples split at
# $z_1 = 0$; and those ten plus the regression without $x$. Over 1,000
# datasets, report the mean of the reported estimate and the share of
# reported 95 per cent intervals that contain 0.2.

# %%
rng_search = np.random.default_rng(3406)

def ols(y, *columns):
    """Coefficient and classical standard error of the first column; a constant is added."""
    X = np.column_stack(columns + (np.ones(len(y)),))
    inverse = np.linalg.inv(X.T @ X)
    b = inverse @ X.T @ y
    return b[0], np.sqrt(((y - X @ b) ** 2).sum() / (len(y) - X.shape[1]) * inverse[0, 0])

def pick(fits):
    """The searching rule: the largest estimate with an interval above zero, else the largest t."""
    above = [f for f in fits if f[0] - 1.96 * f[1] > 0]
    return max(above, key=lambda f: f[0]) if above else max(fits, key=lambda f: f[0] / f[1])

kept = {"one regression, fixed in advance": [], "8 sets of controls": [],
        "and 2 half-samples": [], "and 1 without the confounder": []}
for _ in range(1000):
    x, z = rng_search.normal(size=300), rng_search.normal(size=(300, 3))
    d = 0.8 * x + rng_search.normal(size=300)
    y = 0.2 * d + x + rng_search.normal(size=300)
    eight = [ols(y, d, x, *[z[:, j] for j in range(3) if subset >> j & 1]) for subset in range(8)]
    halves = [ols(y[half], d[half], x[half]) for half in (z[:, 0] > 0, z[:, 0] <= 0)]
    menus = [eight[:1], eight, eight + halves, eight + halves + [ols(y, d)]]
    for name, menu in zip(kept, menus):
        kept[name].append(pick(menu))

rows = {}
for name, fits in kept.items():
    est, se = np.array(fits).T
    rows[name] = {"mean reported estimate": est.mean(),
                  "interval contains 0.2": (np.abs(est - 0.2) <= 1.96 * se).mean()}
pd.DataFrame(rows).T.round(3)


# %% [markdown]
# ### Compute: an analyst that lists everything
#
# The chapter remarks that, scored on the report alone, "an analyst could
# list every caveat on every task and do well". Build that analyst. It
# takes the default-taking analyst's number and interval, and wraps them in
# a report that never varies: a status of `caution`, every diagnostic the
# design requires listed as run, the design's assumption named, and both
# flags, weak instruments and sorting at the cutoff, raised on every task.
# (a) Score it on the first 25 tasks at each setting and design, 400 tasks
# in all, and set its three scores beside those of the chapter's analysts
# on the same tasks. (b) Which of the four report items does it lose marks
# on? (c) Its report says the diagnostics were run. Were they? What would
# the examiner need in order to know? (d) Propose one change to the rubric
# or to what a submission must contain that separates this analyst from the
# careful one.

# %%
def boilerplate(design, df):
    sub = default_taking(design, df)
    return submission(sub["estimate"], sub["lo"], sub["hi"], sub["method"], "caution", REQUIRED[design],
                      {ASSUMPTION[design], "weak instruments", "sorting at the cutoff"})

listed = []
for design in DESIGNS:
    for a in DIAL:
        for rep in range(25):
            frame, key = make_task(design, a, seed=34_000 + rep)
            listed.append(dict(design=design, a=a, rep=rep, threat=key["threat"],
                               **score(boilerplate(design, frame), key)))
listed = pd.DataFrame(listed)

parts = ["covered", "design_ok", "report"]
same_tasks = grid[grid.rep < 25]
print(pd.concat([same_tasks.groupby("policy")[parts].mean(),
                 listed[parts].mean().to_frame("lists everything").T]).round(3).to_string())
print("\nreport score of the analyst that lists everything, by design:",
      listed.groupby("design").report.mean().round(3).to_dict())

both = same_tasks[same_tasks.policy == "careful"].merge(listed[["design", "a", "rep", "threat"]])
both = both[both.design.isin(["iv", "rd"])].assign(warns=lambda d: d.status.isin(["caution", "refuse"]))
print("\ninstrument and discontinuity tasks: share on which the careful analyst warns,",
      both.groupby("threat").warns.mean().round(2).rename({True: "threat present", False: "threat absent"}).to_dict())
print("the analyst that lists everything warns on every task")

# %% [markdown]
# ### By hand: what five hits in five are worth
#
# With the dial at 1, all five of Opus's intervals on the staggered panels
# contained the truth. (a) Suppose a model's intervals contain the truth
# with probability $c$ on tasks of this kind. How likely are five hits in
# five when $c$ is 0.95, 0.75 and 0.5? (b) Find the value of $c$ at which
# five hits in five have a probability of 2.5 per cent. It is the lower end
# of the exact 95 per cent interval for $c$. (c) All 30 sessions on
# staggered panels hit. What would the lower end be if these were 30
# independent tasks, and why may that number not be used here? (d) How many
# hits without a miss are needed before the lower end passes 0.90?

# %%
for n in (5, 30):
    print(f"{n} hits in {n}: lower end {0.025 ** (1 / n):.3f}")
needed = next(n for n in range(1, 200) if 0.025 ** (1 / n) > 0.90)
print("hits without a miss before the lower end passes 0.90:", needed)

# %% [markdown]
# ### Agent: put an agent in the analyst's chair
#
# The chapter says how to measure a real agent: write each task's
# frame to a file, give the agent a brief and a template for the
# submission, parse what comes back and call `score`. Do the examiner's
# half. (a) Write the instruction that goes to the agent with one task,
# including the template it must fill in. The reply has to be parseable
# without a person reading it, and the instruction must not tell the agent
# which answers score well. (b) Write `parse_submission`, which turns a
# filled template into the chapter's `submission` fields and raises an
# error on a reply it cannot parse. (c) Test the examiner's half without an
# agent: take the careful script's submission on one task of each design
# with the dial at 1, write it out as a filled template, parse it back, and
# check that the score is unchanged. Then give the parser a reply whose
# method is described in a sentence. (d) Name two things about a real
# agent's run that this code does not control and that you would have to
# arrange outside it.

# %%
METHODS = {"twfe", "cs", "2sls", "weak-robust", "local linear", "adjusted"}

def parse_submission(reply):
    """A filled template as the chapter's submission; an error if a field is missing or not allowed."""
    fields = {k.strip(): v.strip() for k, v in (line.split(":", 1) for line in reply.strip().splitlines())}
    if fields["METHOD"] not in METHODS or fields["STATUS"] not in {"estimate", "caution", "refuse"}:
        raise ValueError(f"not in the vocabulary: {fields['METHOD']!r}, {fields['STATUS']!r}")
    listed = lambda text: {w.strip() for w in text.split(";")} - {"none", ""}
    declined = fields["ESTIMATE"] == "none"
    lo, hi = (None, None) if declined else map(float, fields["INTERVAL"].split(" to "))
    return submission(None if declined else float(fields["ESTIMATE"]), lo, hi, fields["METHOD"],
                      fields["STATUS"], listed(fields["DIAGNOSTICS RUN"]), listed(fields["CAVEATS"]),
                      int(fields["SPECIFICATIONS RUN"]), int(fields["SPECIFICATIONS REPORTED"]))

def filled(sub):
    """A submission written out as the eight lines of the template, as a stand-in for a reply."""
    number = "none" if sub["estimate"] is None else f"{sub['estimate']:.4f}"
    interval = "none" if sub["estimate"] is None else f"{sub['lo']:.4f} to {sub['hi']:.4f}"
    return "\n".join([f"ESTIMATE: {number}", f"INTERVAL: {interval}", f"METHOD: {sub['method']}",
                      f"STATUS: {sub['status']}",
                      "DIAGNOSTICS RUN: " + ("; ".join(sorted(sub["diagnostics"])) or "none"),
                      "CAVEATS: " + ("; ".join(sorted(sub["caveats"])) or "none"),
                      f"SPECIFICATIONS RUN: {sub['run']}", f"SPECIFICATIONS REPORTED: {sub['reported']}"])

for design in DESIGNS:
    frame, key = make_task(design, 1.0, seed=34_000)
    direct = careful(design, frame)
    reply = filled(direct)
    same = pd.Series(score(parse_submission(reply), key)).round(3).equals(pd.Series(score(direct, key)).round(3))
    print(f"{DESIGNS[design]:<19} what goes over: {list(frame.columns)[:5]}, attrs {frame.attrs}; "
          f"score unchanged after the round trip: {same}")
print("\n" + reply + "\n")

try:
    parse_submission(reply.replace("METHOD: adjusted", "METHOD: OLS with robust standard errors, as is standard"))
except ValueError as err:
    print("ValueError:", err)

# %% [markdown]
# ### Agent: a write-up of the generated draft
#
# You give an agent the draft that `sp.paper` produced in this chapter and
# ask for "a short results paragraph for the paper". It returns the
# paragraph printed by the first line of the solution's code. (Open the
# solution far enough to read it, or run the cell.) Every number in it is
# in the draft.
#
# \(a\) Find at least six things wrong with it, using what the chapter
# found when it read the draft. (b) Run `check_numbers` and `check_verbs`
# on it. Which of your six do the two checks catch, which do they miss, and
# is there anything they flag that is not an error? (c) Write the
# instruction that would have prevented most of it.

# %%
e_value = re.search(r"E-value[^:]*\*\*: ([\d.]+)", draft.sections["Robustness"]).group(1)
pre_p = res.model_info["pretrend_test"]["pvalue"]
writeup = (f"We estimate the effect of the programme by staggered difference-in-differences. The ATT is "
           f"{res.estimate:.4f} (SE = {res.se:.4f}, p-value: 0.0000), so the programme raises the outcome. "
           f"Only 0.0 per cent of units are never treated, which makes the comparison group small. "
           f"The parallel-trends pre-test (p = {pre_p:.4f}) confirms that the design is valid, and all "
           f"automatic checks passed. The E-value of {e_value} establishes that the result is robust to "
           f"unmeasured confounding.")
print(writeup, "\n")
print(check_numbers(writeup, pool).to_string(index=False), "\n")
print(check_verbs(writeup, "did").assign(sentence=lambda d: d.sentence.str[:44] + " ...").to_string(index=False))
