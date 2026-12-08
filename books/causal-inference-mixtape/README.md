# Cunningham, *Causal Inference: The Mixtape* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference: The Mixtape" width="180" align="right">

Scott Cunningham, *Causal Inference: The Mixtape* (Yale University Press,
2021; [1st edition online](https://mixtape-1ed.netlify.app/)). The book's
own Stata code, chapter by chapter, re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18.

This page covers the 1st edition. The 2nd edition, *Causal Inference: The
Remix* (Yale University Press, 2026; [online](https://mixtape.scunning.com/)),
reorganises the chapters (for example, a new chapter on complex
difference-in-differences designs) and is not yet replicated here. Its R and
Stata code is printed in the chapters and reads the same
[scunning1975/mixtape](https://github.com/scunning1975/mixtape) data.

**Parity with Stata: 312 / 312 results identical.** The comparison covers
coefficients, standard errors, N, test statistics, synthetic-control weights,
RMSPEs and placebo p-values. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python ch06_regression_discontinuity.py     # or open notebooks/ch06_regression_discontinuity.ipynb
```

[`mixtape_data.py`](mixtape_data.py) loads the book's datasets from
[scunning1975/mixtape](https://github.com/scunning1975/mixtape), as the
book's `read_data` does, and caches them in `~/.cache/mixtape-data`. The
do-files read the same files, or a local copy if the global `$mixtape` points
to one.

## Chapters

| Ch. | Topic | Examples (the book's do-files) | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [Probability and regression](ch02_probability_regression.py) | Yule's poverty regression; regression anatomy / FWL; simulations: OLS mechanics and algebraic properties, sampling distribution, cluster-robust SEs (`ols*.do`, `cluster*.do`) | [ipynb](notebooks/ch02_probability_regression.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 3 | [Directed acyclic graphs](ch03_directed_acyclic_graphs.py) | Discrimination collider, movie-star collider (simulations) | [ipynb](notebooks/ch03_directed_acyclic_graphs.ipynb) | [do](stata/ch03.do) | simulation |
| 4 | [Potential outcomes](ch04_potential_outcomes.py) | Independence and the SDO (simulation); lady tasting tea; exact randomization inference; Kolmogorov–Smirnov test; Thornton HIV | [ipynb](notebooks/ch04_potential_outcomes.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | [Matching and subclassification](ch05_matching.py) | Titanic subclassification; training example; bias adjustment; NSW experiment; propensity score; IPW (normalized, trimmed); `teffects ipw` / `psmatch`; CEM | [ipynb](notebooks/ch05_matching.ipynb) | [do](stata/ch05.do) | 22/22 ✅ |
| 6 | [Regression discontinuity](ch06_regression_discontinuity.py) | Simulated discontinuities and spurious jumps (`rdd_simulate*.do`); Lee–Moretti–Butler (`lmb_1`–`lmb_6`); `rdplot`; `rdrobust`; `rddensity`; Hansen drunk driving: density and covariate balance | [ipynb](notebooks/ch06_regression_discontinuity.ipynb) | [do](stata/ch06.do) | 32/32 ✅ |
| 7 | [Instrumental variables](ch07_instrumental_variables.py) | Card (college proximity): OLS, first stage, 2SLS; judge fixed effects: OLS, first stage, 2SLS, JIVE | [ipynb](notebooks/ch07_instrumental_variables.ipynb) | [do](stata/ch07.do) | 12/12 ✅ |
| 8 | [Panel data](ch08_panel_data.py) | Sex workers' panel (sasp): pooled OLS, FE, demeaned OLS | [ipynb](notebooks/ch08_panel_data.ipynb) | [do](stata/ch08.do) | 3/3 ✅ |
| 9 | [Difference-in-differences](ch09_difference_in_differences.py) | Castle doctrine DD and event study; TWFE + Bacon decomposition; abortion DD and DDD for ages 15–19 and 20–24; Baker's staggered-timing simulation: TWFE, Bacon, Callaway–Sant'Anna | [ipynb](notebooks/ch09_difference_in_differences.ipynb) | [do](stata/ch09.do) | 162/162 ✅ |
| 10 | [Synthetic control](ch10_synthetic_control.py) | Texas prisons: weights, RMSPE, gaps; placebo RMSPE ratios for all states, the p-value and the placebo-gap picture | [ipynb](notebooks/ch10_synthetic_control.ipynb) | [do](stata/ch10.do) | 70/70 ✅ |

Stata packages used by the do-files: `rdrobust`, `rddensity`, `lpdensity`,
`percom`, `cem`, `jive` (st0108), `bacondecomp` and `synth`. Each do-file
installs what it needs.

## Where the StatsPAI code had to work around a difference

All 312 numbers match, but a few needed care, and the notebooks say so where
it happens:

| Example | What | How the script handles it |
|---|---|---|
| 7.2 JIVE | `sp.jive` keeps collinear regressors, so on the book's full control list it returns 0.160 instead of Stata's 0.162, with no warning | Drops `t6` and `judge_pre_8`, the columns Stata's `jive` drops; then identical |
| 7.2 first stage | Stata's `test` skips the omitted dummy; `sp.test` refuses it | Tests the identified dummies |
| 7.1, 7.2 | `sp.ivreg` lists the endogenous regressor last; `sp.iv` defaults to small-sample SEs | `small=False`; the do-file reorders `e(b)` |
| 9.4 abortion | `sp.regress` refuses zero analytic weights; Stata drops those rows | Drops the zero-weight row |
| 10.1 synth | `sp.synth` has no `mspeperiod()` | `treatment_time=1994` with explicit predictor windows |
| 10.2 placebos | `placebo=True` leaves the treated unit out of the placebo donor pools; the book keeps it | Fits each placebo state directly |

## Simulations

Every do-file in the book's [`Do/`](https://github.com/scunning1975/mixtape/tree/master/Do)
folder is ported. The simulations (`ols*.do`, `cluster*.do`, `independence.do`,
`rdd_simulate*.do`, `baker.do`) draw with Stata's random number generator,
which NumPy cannot reproduce, so the notebooks redraw the same processes and
show the same lessons without a parity check. `rdd_overtime.do` plots a
count of RDD papers from a spreadsheet the book does not distribute.

## Traps in the book's own code (not StatsPAI issues)

* Hansen's data: `bac1 >= 0.08` compares a float with a double, so the 909
  drivers at exactly 0.080 are coded as under the limit (replicated and
  explained in Chapter 6).
* `ri.do`: the p-value depends on how `gsort` orders ties, so Chapter 4
  reports the exact 30/70.
* `cluster1.do`–`cluster4.do`: after `restore`, the confidence-interval lines
  have no ``in `i'``, so every interval ends up using the last replication's
  standard error. Chapter 2 keeps each replication's own.
* `rdd_simulate4.do`: in `reg y D##c.(x x2 x3)` the coefficient on `D` is the
  gap at x = 0, not at the cutoff 140; Chapter 6 centres x at the cutoff.
* `baker.do`: the event study with every lead and lag but −1 is not
  identified when every unit is eventually treated. Stata and StatsPAI drop
  different collinear columns, so the reported leads and lags differ
  completely; Chapter 9 uses Callaway–Sant'Anna instead.

StatsPAI issues found here are written up in
[StatsPAI问题汇总-causal-inference-mixtape-done.md](../../StatsPAI-problems/StatsPAI问题汇总-causal-inference-mixtape-done.md).
