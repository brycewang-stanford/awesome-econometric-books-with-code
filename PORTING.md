# Porting a book to StatsPAI: instructions for agents

This guide is for an agent (or a person) who takes one of the books whose data
and original code are in place and writes its StatsPAI version, checked against
Stata 18 one number at a time. It adds to [`CONTRIBUTING.md`](CONTRIBUTING.md),
which describes the folder layout, the chapter scripts, the do-files and the
parity tools; read that first. The finished books are the working examples:
[`books/tsay-financial-data-r/`](books/tsay-financial-data-r/) (R book, time
series), [`books/microeconometrics-using-stata/`](books/microeconometrics-using-stata/)
(Stata book), [`books/the-effect/`](books/the-effect/) (causal inference, Monte
Carlo).

Every book in the [queue](#queue) has its own plan,
`books/<slug>/PORTING.md`: the chapters to write, each example with its
original code, data, StatsPAI function, Stata command and whether it can be
checked, plus the book's pitfalls. Follow the plan; where it turns out wrong,
correct it in the same commit.

## What "done" means

A book is done when:

1. every example in the plan's scope has a StatsPAI version in a chapter
   script `chNN_<topic>.py`, or is listed under "Not covered" with the reason;
2. every example that Stata can compute has a Stata reference in
   `stata/chNN.do`, exported to `parity/stata_results/chNN.csv`;
3. `python tools/compare.py books/<slug>` has written `parity/PARITY.md`, and
   every result that is not ✅ has a written reason (a `PARITY_NOTES` entry);
4. the notebooks are built (`notebooks/`);
5. the StatsPAI problems found are written up, in Chinese, in
   `StatsPAI-problems/StatsPAI问题汇总-<slug>.md` (kept locally: the folder is in `.gitignore`);
6. the book's `README.md` and both top-level READMEs show the parity counts.

Never tune code to force a match, and never report a match that was not
computed. A ❌ with a clear reason is a good result: it is how StatsPAI gets
fixed.

## Before you start

- **Claim the book.** Several agents work in this repository at the same time.
  Set the book's row in the [queue](#queue) to "in progress" in your first
  commit, and touch only your book's files plus the shared files named in step
  9 below.
- **Use the latest StatsPAI.** `pip index versions statspai` gives the latest
  release; install it in `.venv` (`.venv/bin/python -m pip install -U statspai`
  or `uv pip install --python .venv/bin/python -U statspai`). The user
  maintains StatsPAI and releases fixes quickly: before you call something a
  StatsPAI problem, read the `[Unreleased]` section of `CHANGELOG.md` in
  <https://github.com/brycewang-stanford/StatsPAI> (or a local clone) and
  re-run the case on the latest release.
- **Stata.** Stata 18 MP is needed only for the reference run. Run do-files
  from the book's `stata/` folder (`cd books/<slug>/stata && stata-mp -b do chNN.do`,
  or the stata-code MCP tool). The finished books needed some SSC/net
  packages (rdrobust, ritest, ...): install what the plan lists with
  `ssc install`, and name each one in the do-file header. On the reference
  machine these are installed (2026-12-08): `zandrews`, `mvprobit`, `gllamm`,
  `mtreatreg`, `hplogit`, `eltmle`, `hodgesl`, `imbalance`, `nnmatch`, `mim`,
  `xtkr`, `nnest` (SSC); `powerlog` (UCLA); `spatdiag` (STB `sg162`);
  `xttest1` (SJ `sg164_1`); `gpscore`/`doseresponse` (SJ `st0150_4`), next to
  `rdrobust`, `rbounds`, `ritest`, `synth`, `did_multiplegt` and others. The
  plans were written before some of these were installed and mark their
  examples ⛔: treat them as checkable. Not usable on macOS: `qvf`, `simex`
  and `rcal` (SJ `st0049`, a compiled plugin built only for Windows and
  Linux) and `boost` (Windows plugin); their examples stay ⛔. Wodtke and
  Zhou's `cmed` is not installed: load the copy in the book's `original/`
  with `adopath +`.
- **Read the book's plan and `original/`.** `original/README.md` names the
  sources and the licence of the book's code. Do not edit `original/`; it is
  rebuilt by `tools/fetch_original.py`.

## Steps

### 1. Data

- Chapter scripts read data only through the book's data module:
  `from <p>_data import read`. If a chapter needs a file the module does not
  fetch, add it to the module (pinned URL, `urllib.request.urlopen`), then
  record it: `python tools/data_sources.py record books/<slug> --reuse-cache`.
- Stata must read exactly the numbers Python reads. For `.dta` sources, the
  do-file can `use` the cached file. For text, Excel or R data, add a
  `write_csv()` to the data module that writes `<cache>/csv/<name>.csv` with
  `float_format="%.17g"` and run it from `python <p>_data.py` (see
  [`books/tsay-financial-data-r/ts_data.py`](books/tsay-financial-data-r/ts_data.py)).
  Import in Stata with `import delimited ..., clear asdouble`.
- CI has no Stata and an empty cache. A chapter script must never read a file
  that only Stata writes. Check each script once with an empty cache:
  `<P>_CACHE=$(mktemp -d) .venv/bin/python books/<slug>/chNN_<topic>.py`.

### 2. Chapter scripts

Follow [`CONTRIBUTING.md`](CONTRIBUTING.md#chapter-scripts). In addition:

- The first markdown cell has, in this order: the chapter title; the book
  reference and the Stata reference file; a table mapping the book's commands
  (R, Stata, MATLAB, ...) to StatsPAI and Stata; how the book's own numbers
  compare with these (different defaults, presample, SE type); **Not
  covered** with reasons; and the line linking the files of `original/` the
  chapter follows. [`books/tsay-financial-data-r/ch04_volatility.py`](books/tsay-financial-data-r/ch04_volatility.py)
  shows all of these.
- One `# %% [markdown]` cell per example, then the code. Store each result in
  a variable named after the example (`ex4_2`, `sec5_3_probit`); the plan
  gives the ids. An id must match `^(ex|sec)\d+[a-z]?_\d+[A-Za-z0-9_]*$`:
  `tools/compare.py` skips any other name **without a warning**. Some plans
  use placeholders (`sec2_x_probit`, `ex3_1_share_<alt>`) or ids with no
  number after the first underscore (`ex5_caliper`, `sec10_bma`): turn them
  into valid ids from the book's numbering (`sec2_4_probit`,
  `ex3_1_share_bus`, `ex5_3_caliper`) and fix the plan. After a chapter
  runs, check that the number of results in `PARITY.md` equals the number of
  examples you wrote.
- Write regressors in the same order as the Stata command. With collinear
  terms, StatsPAI drops the later column in formula order, as Stata does in
  varlist order: `C(year)` first in Python when Stata has `i.year` first.
- Book-wide helpers go in a module next to the scripts (`tsfit.py`,
  `dgfit.py`), not in `original/` and not in StatsPAI.
- Use StatsPAI for every estimate the book makes, with the functions and
  options of the latest **released** StatsPAI (a function a plan marks "main
  only" counts as missing). Plain pandas/NumPy is fine for data preparation
  and simple descriptive numbers. When StatsPAI has no function or option
  for a method, do not hand-roll an estimator, here or in StatsPAI: list the
  example under "Not covered" and record the gap in the report's
  missing-features section (step 8).

### 3. Stata do-files

Follow [`CONTRIBUTING.md`](CONTRIBUTING.md#stata-do-files): `version 18`,
`adopath + "../../../tools/stata"`, `parity_open chNN`, then `pex <id>` after
each estimation and `psc <id> <scalar>` for single numbers, and `parity_close`.

- Book-local helper programs go in `stata/*.ado` (copy and adapt from the
  finished books: `pnum`, `parima`, `parch` in
  `books/tsay-financial-data-r/stata/`; `mcrun.ado` in
  `books/the-effect/stata/`).
- Stata `arima`/`arch`: use
  `technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)`
  (`nrtolerance(1e-12)` cannot be met and stalls). `technique(nr)` gives OIM
  standard errors: compare with `vce="oim"` in StatsPAI. EGARCH from default
  starts needs `technique(bhhh 20 nr 200) difficult`.
- `stata_run` (the MCP tool) stops after 10 minutes, even in the background;
  pass `timeout_ms` for long do-files. A killed run leaves a half-written CSV:
  re-run it.
- Several agents run Stata at once. To stop a run, kill it by PID after
  checking its working directory; never `pkill -f "stata-mp -b do chNN"`,
  which hits other books' runs.
- Stata syntax traps: `-x^2` is `-(x^2)`; square a negative local as
  `` (`e')^2 ``.

### 4. Simulation and random numbers

Stata and NumPy draw different random numbers. For a Monte Carlo study, a
bootstrap or a random subsample: draw once in Python with a fixed seed, write
the draws to CSV in the cache, and let Stata read them (loop over replications
with `mcrun.ado`; `statsby` is too slow). When both sides must simulate a
proportion (a permutation or bootstrap p-value), mark the result in
`PARITY_MC = {"ex3_4_p": R}` with the number of draws: `tools/compare.py`
accepts it (🎲) within three Monte Carlo standard errors of a proportion,
sqrt(2 p (1 − p) / R).

MCMC output (posterior means from `sp.bayes_*` against Stata's `bayes:` or
`bayesmh`) has its own rule. In the script, list the example in
`PARITY_MCMC = {"ex3_2": True}`; in the do-file, write `pmcmc ex3_2` after the
estimation (it exports each posterior mean with its MCSE from
`bayesstats summary`). `tools/compare.py` then compares the posterior means
term by term and gives 🎲 when every difference is within three Monte Carlo
standard errors of the difference, 3·sqrt(MCSE_StatsPAI² + MCSE_Stata²),
and ❌ otherwise; never ✅. For this to mean anything:

- set the same priors explicitly on both sides; never rely on either
  program's default priors;
- run long enough chains that the MCSEs are small (Stata `mcmcsize()`,
  StatsPAI `draws`), and fix the seeds (`rseed()`, `random_state`);
- compare the deterministic parts exactly as ordinary results: closed-form
  posteriors, likelihood values, posterior modes, the MLE the prior shrinks.

Posterior standard deviations and credible intervals are not compared this
way; mention them in a `PARITY_NOTES` entry if the book reports them.

A term that is zero by construction (the constant of a regression of
residuals on their lag, the mean of OLS or Poisson score residuals) is
rounding noise on both sides, so its relative difference means nothing. List
it in `PARITY_ZERO = {"ex10_6_ar1": {"_cons": "se"}}` under its Stata name,
with the scale its difference is divided by in place of its own Stata value:
a number (e.g. 1 for a standardised outcome), `"se"` (the term's own Stata
standard error; for `summarize` output, the standard deviation) or the name
of another term of the example (e.g. `"rmse"`). Say in the `PARITY_NOTES`
entry why the term is zero and which scale is used. Use it only for what is
zero in exact arithmetic, never for a small estimate.

### 5. Compare

```bash
.venv/bin/python tools/compare.py books/<slug> ch04      # one chapter, prints only
.venv/bin/python tools/compare.py books/<slug>           # all chapters, writes parity/PARITY.md
```

✅ largest relative difference ≤ 1e-4, ⚠️ ≤ 1e-2, ❌ otherwise, 🎲 Monte
Carlo within tolerance, 🎯 no unique solution but the same objective value
(`PARITY_OBJECTIVE`). `PARITY_REF` compares an example with R instead of Stata,
from `parity/r_results/chNN.csv`, written by `r/chNN.R`: only when the Stata
command is wrong or defines the quantity differently from the book's R code. `compare.py` exits 1 on any ❌, so the parity CI
workflow fails until the ❌ is fixed in StatsPAI; that is expected, leave it.

When a number differs, check in this order before blaming either side:

1. same data (same file, same edition, value labels off) and the same N;
2. same sample (missing values, `if` conditions, lags dropping rows);
3. same terms in the same order (collinear omissions);
4. same standard errors (OIM/OPG/robust/cluster, small-sample and df
   corrections);
5. both optimizers converged (Stata's default tolerances stop early in
   `arima`, `arch`, `synth`; compare log likelihoods).

Then decide: a StatsPAI error goes in the problem report (step 8) and stays
❌ with a note; a convention difference gets a `PARITY_NOTES` entry; a Stata
error goes in the report's "not a StatsPAI problem" section.

### 6. Notebooks

```bash
.venv/bin/python tools/build_notebooks.py books/<slug>
```

The executed notebooks keep warning output, which can contain local paths
(`/Users/...`). Remove such paths before you commit.

### 7. The book's README

Replace the "Status: groundwork only" paragraph with the parity summary, a
"Run it" section and a chapter table (Ch., topic, notebook, Stata, parity),
then "What the differences are" for every ⚠️ and ❌. Copy the format of
[`books/tsay-financial-data-r/README.md`](books/tsay-financial-data-r/README.md).
Keep the data and gaps sections.

### 8. StatsPAI problem report (in Chinese)

Write `StatsPAI-problems/StatsPAI问题汇总-<slug>.md` in Chinese, in the format
of the finished reports (for example
`StatsPAI问题汇总-tsay-financial-data-r-done.md`). The folder is in `.gitignore`, so the reports
stay on this machine and are not published:

- header bullets: StatsPAI version tested and date, which `CHANGELOG`
  `[Unreleased]` entries and main-branch commit you checked, the scope, where
  the data come from;
- one summary table (编号 / 问题 / 类别 / 章节) of problems in what StatsPAI
  already has, most severe first: wrong numbers returned without a warning,
  then wrong standard errors, then convergence, conventions, misleading
  warnings or documentation;
- one section per problem: a minimal reproduction, the Stata command, both
  numbers, and the suspected cause;
- a separate section for cases where Stata, not StatsPAI, is wrong;
- a last section, **缺少的功能（暂不开发，仅记录）**, listing the functions
  and options the book needs and StatsPAI lacks, one line each with the
  chapters affected. These are a record only: no new StatsPAI API is being
  added for now (see [Decisions](#decisions-that-apply-to-all-plans)).

Do not edit StatsPAI itself; the user fixes it from the report. Links from the
report into `books/` start with `../`.

### 9. Top-level READMEs and commit

- In both `README.md` (Chinese) and `README_EN.md` (English): add the book's
  row to the **Replication results** table (Compared, Identical, Close,
  Differ, Monte Carlo), and in the book list replace the "data and original
  code" link with the counts (`[118 / 120](books/<slug>/)`). Update the book
  counts and the totals in the text.
  Then run `python tools/cover_wall.py` so that the book's cover moves to the
  replicated wall.
- Set the book's row in the [queue](#queue) to "done".
- Stage only your own files. Other agents commit in parallel: before you
  commit, rebase on the current `main` and, for the shared files (READMEs,
  `PORTING.md`, `tools/data_manifest.json`), re-apply your lines to the
  current version rather than overwriting it.
- Commit messages: one plain sentence saying what changed, a short body if
  needed. Push only when the person running you asks.

## Decisions that apply to all plans

Taken on 2026-12-08; they override a plan where the two disagree.

- **No new StatsPAI API for now.** Port with the functions and options
  StatsPAI already has. Do not add functions, arguments or modules to
  StatsPAI, do not write them in the book's folder as a stand-in, and do not
  propose them as fixes. Problems in existing functions (wrong numbers,
  standard errors, convergence, conventions) are reported as before; what
  is missing goes only in the report's "缺少的功能（暂不开发，仅记录）"
  section, and the example is "Not covered". Where a plan says a missing
  feature should be filed or added, read it this way. Many plans list
  "StatsPAI gaps": they are a record, not a to-do list.
- **MCMC results** are compared with `PARITY_MCMC` and `pmcmc` (step 4):
  🎲 within three Monte Carlo standard errors, never ✅.
- **Methods that neither StatsPAI nor Stata has** (DEA, StoNED, most causal
  discovery, Rosenbaum's sensitivity family where Stata has no command) are
  not implemented in the book's folder to fill the gap. List them under
  "Not covered" in the chapter script and as missing features in the
  StatsPAI problem report. Where the plan offers a Mata or closed-form check
  of a StatsPAI function, that is fine: it checks StatsPAI.
- **Licensed or registration-only data** are out of scope: Jones, Chapters 4
  (SHARE) and 11 (ECHP). Khandker's data need accepting the World Bank's
  terms: the book waits until the user puts the three files in
  `~/.cache/hie-data`; do not mirror them.
- **Editions:** port the edition whose data are open and say which one in the
  book's README (Verbeek: the 2nd edition's data for 5th-edition examples
  where they agree; Rossi: bayesm's data, which follow the 2nd edition).

## Order

Take the books wave by wave; within a wave, any order. Wave 1 has the most
examples Stata can check and the fewest gaps.

1. **Wave 1:** Gertler, Zivot, Daníelsson, Hamilton, Cameron (*AED*),
   Murnane–Willett, Gerber–Green, Gould, Cryer–Chan, Shumway–Stoffer
   (*Time Series: A Data Analysis Approach*), Jones, Train, McNulty.
2. **Wave 2:** Hardin–Hilbe, Henderson–Parmeter, both Rosenbaum books,
   Wodtke–Zhou, Molak, Tsay (*Multivariate*), Pfaff (both books), Bivand,
   Bogetoft–Otto (SFA only), Bauwens, Rossi, Guo–Fraser.
3. **Wave 3:** Thompson, Ramírez-Hassan, Chan–Koop, Blair–Coppock–Humphreys,
   tlverse, Imbens–Rubin, Tsay–Chen, and Khandker once its data are in place.

## Queue

Counts come from the plans and are approximate; a book's plan has the detail. *Checkable* is the number of examples Stata can reproduce; the rest are Monte Carlo (🎲) or have no Stata or StatsPAI counterpart (⛔). Effort: S, M or L. Status: not started, in progress (who, date) or done (counts).

### Introductory and general econometrics

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Heiss, Brunner, *Using Julia for Introductory Econometrics*](books/heiss-using-julia-intro-econometrics/) | [plan](books/heiss-using-julia-intro-econometrics/PORTING.md) | 18 | 258 | 258 | S | done (260: 260 ✅ · 0 ⚠️ · 0 ❌) |
| [Gould, Pitblado, Poi, *Maximum Likelihood Estimation with Stata*](books/gould-ml-stata/) | [plan](books/gould-ml-stata/PORTING.md) | 5 | ~35 | ~30 | M | done (30: 30 ✅ · 0 ⚠️ · 0 ❌) |
| [Hardin, Hilbe, *Generalized Linear Models and Extensions*](books/hardin-hilbe-glm/) | [plan](books/hardin-hilbe-glm/PORTING.md) | 17 | ~210 | ~150 | L | done (180: 177 ✅ · 0 ⚠️ · 0 ❌ · 3 🎲) |
| [Ramírez-Hassan, *Introduction to Bayesian Econometrics*](books/ramirez-hassan-bayesian-econometrics/) | [plan](books/ramirez-hassan-bayesian-econometrics/PORTING.md) | 13 | 83 | 42 | L | done (75: 60 ✅ · 0 ⚠️ · 0 ❌ · 15 🎲) |
| [Henderson, Parmeter, *Applied Nonparametric Econometrics*](books/henderson-parmeter-nonparametric/) | [plan](books/henderson-parmeter-nonparametric/PORTING.md) | 9 | ~46 | 17 | M | done (69: 68 ✅ · 1 ⚠️ · 0 ❌) |
| [Thompson, *Bayesian Analysis with Stata*](books/thompson-bayesian-stata/) | [plan](books/thompson-bayesian-stata/PORTING.md) | 11 | ~70 | ~25 | L | done (53: 41 ✅ · 0 ⚠️ · 0 ❌ · 12 🎲) |
| [Cameron, *Analysis of Economics Data*](books/cameron-analysis-economics-data/) | [plan](books/cameron-analysis-economics-data/PORTING.md) | 16 | ~230 | ~220 | M | done (362: 359 ✅ · 1 ⚠️ · 0 ❌ · 2 🎲) |
| [Greene, *Econometric Analysis*](books/greene-econometric-analysis/) | [plan](books/greene-econometric-analysis/PORTING.md) | 20 | ~110–130 | 87 | L | done (185: 183 ✅ · 0 ⚠️ · 0 ❌ · 2 🎲) |
| [Verbeek, *A Guide to Modern Econometrics*](books/verbeek-modern-econometrics/) | [plan](books/verbeek-modern-econometrics/PORTING.md) | 9 | – | – | M | done (126: 125 ✅ · 1 ⚠️ · 0 ❌) |
| [Hayashi, *Econometrics*](books/hayashi-econometrics/) | [plan](books/hayashi-econometrics/PORTING.md) | 8 | – | – | M | done (112: 112 ✅ · 0 ⚠️ · 0 ❌) |
| [Chan, Koop, Poirier, Tobias, *Bayesian Econometric Methods*](books/chan-koop-bayesian-methods/) | [plan](books/chan-koop-bayesian-methods/PORTING.md) | 10 | 73 | 24 | L | done (39: 29 ✅ · 0 ⚠️ · 0 ❌ · 10 🎲) |

### Causal inference and program evaluation

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Murnane, Willett, *Methods Matter*](books/murnane-willett-methods-matter/) | [plan](books/murnane-willett-methods-matter/PORTING.md) | 7 | ~105 | ~90 | M | done (188: 188 ✅ · 0 ⚠️ · 0 ❌) |
| [Gerber, Green, *Field Experiments*](books/gerber-green-field-experiments/) | [plan](books/gerber-green-field-experiments/PORTING.md) | 11 | ~80 | ~73 | M | done (92: 81 ✅ · 1 ⚠️ · 0 ❌ · 10 🎲) |
| [Rosenbaum, *An Introduction to the Theory of Observational Studies*](books/rosenbaum-observational-studies-theory/) | [plan](books/rosenbaum-observational-studies-theory/PORTING.md) | 7 | ~60 | ~17 | M | done (48: 48 ✅ · 0 ⚠️ · 0 ❌) |
| [Guo, Fraser, *Propensity Score Analysis*](books/guo-fraser-propensity-score/) | [plan](books/guo-fraser-propensity-score/PORTING.md) | 9 | ~183 | ~130 | L | done (142: 142 ✅ · 0 ⚠️ · 0 ❌) |
| [Wodtke, Zhou, *Causal Mediation Analysis*](books/wodtke-zhou-causal-mediation/) | [plan](books/wodtke-zhou-causal-mediation/PORTING.md) | 4 | ~87 | ~38 | M | done (44: 44 ✅ · 0 ⚠️ · 0 ❌) |
| [Rosenbaum, *Design of Observational Studies*](books/rosenbaum-design-observational-studies/) | [plan](books/rosenbaum-design-observational-studies/PORTING.md) | 8 | ~75 | ~30 | M | done (59: 59 ✅ · 0 ⚠️ · 0 ❌) |
| [Imbens, Rubin, *Causal Inference for Statistics, Social, and Biomedical Sciences*](books/imbens-rubin-causal-inference/) | [plan](books/imbens-rubin-causal-inference/PORTING.md) | 6 | ~45 | ~30 | L | done (47: 42 ✅ · 0 ⚠️ · 0 ❌ · 5 🎲) |
| [Khandker, Koolwal, Samad, *Handbook on Impact Evaluation*](books/khandker-impact-evaluation-handbook/) | [plan](books/khandker-impact-evaluation-handbook/PORTING.md) | 5 | ~60 | ~50 | S–M | code ready; waits for the World Bank data (see the book's README) |
| [Blair, Coppock, Humphreys, *Research Design in the Social Sciences*](books/blair-coppock-humphreys-research-design/) | [plan](books/blair-coppock-humphreys-research-design/PORTING.md) | 14 | ~140 | ~120 | L | done (162: 162 ✅ · 0 ⚠️ · 0 ❌) |
| [Molak, *Causal Inference and Discovery in Python*](books/molak-causal-discovery-python/) | [plan](books/molak-causal-discovery-python/PORTING.md) | 12 | ~75 | ~30 | M | done (43: 43 ✅ · 0 ⚠️ · 0 ❌) |
| [van der Laan et al., *Targeted Learning in R*](books/tlverse-targeted-learning/) | [plan](books/tlverse-targeted-learning/PORTING.md) | 7 | ~45 | ~20 | L | done (25: 24 ✅ · 0 ⚠️ · 1 ❌) |
| [Gertler et al., *Impact Evaluation in Practice*](books/gertler-impact-evaluation-practice/) | [plan](books/gertler-impact-evaluation-practice/PORTING.md) | 7 | ~55 | ~47 | S–M | done (60: 60 ✅ · 0 ⚠️ · 0 ❌) |

### Microeconometrics and panel data

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Bogetoft, Otto, *Benchmarking with DEA, SFA, and R*](books/bogetoft-otto-benchmarking/) | [plan](books/bogetoft-otto-benchmarking/PORTING.md) | 1 | ~25 | 6 | S | done (12: 12 ✅ · 0 ⚠️ · 0 ❌) |
| [Jones et al., *Applied Health Economics*](books/jones-applied-health-economics/) | [plan](books/jones-applied-health-economics/PORTING.md) | 8 | ~150 | ~110 | M | done (211: 203 ✅ · 8 ⚠️ · 0 ❌) |
| [Rossi, Allenby, McCulloch, *Bayesian Statistics and Marketing*](books/rossi-allenby-bayesian-marketing/) | [plan](books/rossi-allenby-bayesian-marketing/PORTING.md) | 5 | 35 | 19 | M–L | done (34: 27 ✅ · 0 ⚠️ · 0 ❌ · 7 🎲) |
| [Cameron, Trivedi, *Regression Analysis of Count Data*](books/cameron-trivedi-count-data/) | [plan](books/cameron-trivedi-count-data/PORTING.md) | 12 | – (Ch. 6–13: ~150) | – (Ch. 6–13: ~85) | L | done (311: 307 ✅ · 3 ⚠️ · 0 ❌ · 1 🎲) |
| [Baltagi, *Econometric Analysis of Panel Data*](books/baltagi-panel-data/) | [plan](books/baltagi-panel-data/PORTING.md) | 9 | ~43 | 34 | M | done (97: 96 ✅ · 1 ⚠️ · 0 ❌) |
| [Train, *Discrete Choice Methods with Simulation*](books/train-discrete-choice/) | [plan](books/train-discrete-choice/PORTING.md) | 6 | 38 | 29 | M | done (41: 41 ✅ · 0 ⚠️ · 0 ❌) |

### Time series and forecasting

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Shumway, Stoffer, *Time Series: A Data Analysis Approach Using R*](books/shumway-stoffer-time-series-data-analysis/) | [plan](books/shumway-stoffer-time-series-data-analysis/PORTING.md) | 7 | 73 | 52 | M | done (145: 144 ✅ · 0 ⚠️ · 1 ❌) |
| [Tsay, *Multivariate Time Series Analysis with R*](books/tsay-multivariate-time-series/) | [plan](books/tsay-multivariate-time-series/PORTING.md) | 6 | 61 | 33 | M | done (121: 121 ✅ · 0 ⚠️ · 0 ❌) |
| [Bauwens, Lubrano, Richard, *Bayesian Inference in Dynamic Econometric Models*](books/bauwens-bayesian-dynamic/) | [plan](books/bauwens-bayesian-dynamic/PORTING.md) | 4 | 29 | 21 | M | done (28: 28 ✅ · 0 ⚠️ · 0 ❌) |
| [Pfaff, *Analysis of Integrated and Cointegrated Time Series with R*](books/pfaff-cointegrated-time-series/) | [plan](books/pfaff-cointegrated-time-series/PORTING.md) | 8 | 66 | 30 | M | done (118: 118 ✅ · 0 ⚠️ · 0 ❌) |
| [Tsay, Chen, *Nonlinear Time Series Analysis*](books/tsay-chen-nonlinear-time-series/) | [plan](books/tsay-chen-nonlinear-time-series/PORTING.md) | 7 | 55 | 30 | L | done (49: 48 ✅ · 0 ⚠️ · 1 ❌) |
| [Cryer, Chan, *Time Series Analysis with Applications in R*](books/cryer-chan-time-series/) | [plan](books/cryer-chan-time-series/PORTING.md) | 12 | 74 | 50 | M | done (147: 145 ✅ · 2 ⚠️ · 0 ❌) |
| [Hamilton, *Time Series Analysis*](books/hamilton-time-series/) | [plan](books/hamilton-time-series/PORTING.md) | 11 | 43 | 38 | M | done (112: 112 ✅ · 0 ⚠️ · 0 ❌) |
| [Enders, *Applied Econometric Time Series*](books/enders-applied-time-series/) | [plan](books/enders-applied-time-series/PORTING.md) | 7 | 105 | 83 | L | done (289: 285 ✅ · 4 ⚠️ · 0 ❌) |

### Financial econometrics

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R*](books/pfaff-financial-risk-modelling/) | [plan](books/pfaff-financial-risk-modelling/PORTING.md) | 7 | 55 | 37 | M | done (72: 66 ✅ · 6 ⚠️ · 0 ❌) |
| [Zivot, *Introduction to Computational Finance and Financial Econometrics with R*](books/zivot-computational-finance/) | [plan](books/zivot-computational-finance/PORTING.md) | 8 | ~57 | ~57 | S–M | done (96: 96 ✅ · 0 ⚠️ · 0 ❌) |
| [Daníelsson, *Financial Risk Forecasting*](books/danielsson-financial-risk-forecasting/) | [plan](books/danielsson-financial-risk-forecasting/PORTING.md) | 9 | ~51 | 47 | S–M | done (55: 55 ✅ · 0 ⚠️ · 0 ❌) |

### Programming and related texts

| Book | Plan | Scripts | Examples | Checkable | Effort | Status |
|---|---|--:|--:|--:|:-:|---|
| [Kohler, Kreuter, Haensch, *Data Analysis Using Stata*](books/kohler-kreuter-data-analysis-stata/) | [plan](books/kohler-kreuter-data-analysis-stata/PORTING.md) | 11 | – | – | M | done (157: 157 ✅ · 0 ⚠️ · 0 ❌) |
| [McNulty, *Handbook of Regression Modeling in People Analytics*](books/mcnulty-people-analytics/) | [plan](books/mcnulty-people-analytics/PORTING.md) | 13 | ~90 | ~65 | M | done (103: 86 ✅ · 2 ⚠️ · 0 ❌ · 15 🎲) |
| [Bivand, Pebesma, Gómez-Rubio, *Applied Spatial Data Analysis with R*](books/bivand-applied-spatial-data-r/) | [plan](books/bivand-applied-spatial-data-r/PORTING.md) | 4 | ~45 | ~30 | M | done (69: 63 ✅ · 3 ⚠️ · 1 ❌ · 2 🎲) |
