# Barrett, D'Agostino McGowan & Gerke, *Causal Inference in R* — in StatsPAI

<img src="cover.jpg" alt="Title card for Causal Inference in R" width="180" align="right">

Malcolm Barrett, Lucy D'Agostino McGowan and Travis Gerke,
[*Causal Inference in R*](https://www.r-causal.org/) (online, CRC Press
forthcoming). The book's R code is in its Quarto source,
[r-causal/causal-inference-in-R](https://github.com/r-causal/causal-inference-in-R)
(commit `6b1aad5`, copied unchanged into [`original/`](original/), CC BY-NC-SA
4.0). It uses `propensity`, `halfmoon`, `MatchIt`, `WeightIt`, `lmw`,
`marginaleffects`, `survey`, `rsample`, `tipr` and `mice`. Here every chunk
that produces an estimate or a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18 (`logit`, `teffects ipw`, `regress` with weights, `svy`,
`margins`, `nlcom`, and small do-file helpers where Stata has no command:
MatchIt's matching in [`stata/nnround.ado`](stata/nnround.ado), Crump et
al.'s trimming in [`stata/crump.ado`](stata/crump.ado), `rsample::int_t` in
[`stata/intt.ado`](stata/intt.ado)).

**Parity with Stata: 139 of 146 results identical, 2 within 1e-2, and 5
that differ, each explained in the report.** All seven come from
`sp.match`: with `n_matches > 1` it matches each treated day's controls in
one go where MatchIt (and the do-file) match in rounds (⚠️ Examples 8-5,
8-6), and when two controls are tied it takes the first where MatchIt takes
the last, which changes one matched pair of Chapter 11 (❌ 11-1, 11-9,
11-10, 11-11). The fifth ❌ (6-8) is an exact fit whose coefficient is 0 in
both programs up to rounding. Compared: logit, probit and OLS coefficients
and standard errors, propensity-score weights (ATE, ATT, ATC, ATM, ATO,
stabilized, truncated, trimmed), matched sets, effective sample sizes,
weighted AUC and Kolmogorov–Smirnov distances, regression-implied weights
(`lmw`), sandwich, HC3, survey and cluster-robust standard errors,
M-estimation (`teffects ipw`), g-computation with `margins`, bootstrap-t,
percentile and BCa intervals on shared resamples, and tipping points. Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-barrett-causal-inference-in-r-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-barrett-causal-inference-in-r-done.md).

Along the way the port found a wrong number that the parity table does not
show, because the script avoids it: `sp.avg_comparisons` on `newdata` that
holds only exposed days compares exposure 2 with 1 instead of 1 with 0
(Chapter 13; the scripts spell the contrast `{t: [0, 1]}`).

## Run it

```bash
pip install statspai pyreadr jupytext
python cir_data.py              # downloads the data sets once (about 3 MB)
python ch08_propensity_scores.py   # or open notebooks/ch08_propensity_scores.ipynb
```

**Where the data come from.** The book reads its data from R packages.
[`cir_data.py`](cir_data.py) downloads their `.rda` files from fixed commits
of the packages' GitHub repositories (`touringplans`, `causalworkshop`,
`quartets`, `datasauRus`) into `~/.cache/cir-data` (or `$CIR_CACHE`), reads
them with `pyreadr` and writes one CSV per data set, which the scripts and
the do-files both read. Park closing times (`hms`) become seconds after
midnight, as in R's model matrices.

**Simulations and bootstraps.** The book draws with R's generator, often
without a seed. Here NumPy draws once, with a fixed seed and the book's
design, and writes the data (and the bootstrap resample counts) to
`~/.cache/cir-data/sim`; the do-files read the same draws, so Python and
Stata match exactly, and both differ from the book by simulation noise.
The chapter scripts run without Stata and without R.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [The whole game](ch02_whole_game.py) | bed nets and malaria: logit propensity model, ATE weights, weighted regression, bootstrap-t interval, tipping point and binary-confounder adjustment | [ipynb](notebooks/ch02_whole_game.ipynb) | [do](stata/ch02.do) | 9/9 ✅ |
| 3 | [Potential outcomes](ch03_potential_outcomes.py) | ice-cream potential outcomes: exchangeability, positivity, consistency, interference | [ipynb](notebooks/ch03_potential_outcomes.ipynb) | [do](stata/ch03.do) | 8/8 ✅ |
| 4 | [DAGs](ch04_dags.py) | podcast and exam: unadjusted and adjusted regressions on data simulated from the DAG | [ipynb](notebooks/ch04_dags.ipynb) | [do](stata/ch04.do) | 3/3 ✅ |
| 5 | [Not just a statistical problem](ch05_not_just_stats.py) | Datasaurus correlations; causal quartet (collider, confounder, mediator, M-bias) | [ipynb](notebooks/ch05_not_just_stats.ipynb) | [do](stata/ch05.do) | 18/18 ✅ |
| 6 | [Statistical models and confidence intervals](ch06_stats_models.py) | stratification, `ntile` bins, regression adjustment, cubic and natural splines, IPW with sandwich SE | [ipynb](notebooks/ch06_stats_models.ipynb) | [do](stata/ch06.do) | 12 ✅ · 1 ❌ |
| 7 | [Preparing data](ch07_prep_data.py) | building `seven_dwarfs_9` from the raw waits; positivity checks | [ipynb](notebooks/ch07_prep_data.ipynb) | [do](stata/ch07.do) | 7/7 ✅ |
| 8 | [Propensity scores](ch08_propensity_scores.py) | PS model, AUC, overlap, MatchIt 1:1, 1:4 and calipered 1:2, ATE / stabilized / truncated weights, adaptive trimming and refit | [ipynb](notebooks/ch08_propensity_scores.ipynb) | [do](stata/ch08.do) | 9 ✅ · 2 ⚠️ |
| 9 | [Evaluating the PS model](ch09_evaluating_ps.py) | weighted AUC, ESS, KS, spline and interaction PS models, optweight/energy (shown), caliper matching | [ipynb](notebooks/ch09_evaluating_ps.ipynb) | [do](stata/ch09.do) | 6/6 ✅ |
| 10 | [Causal estimands](ch10_estimands.py) | A/B test, finite-sample IPW bias, ATE/ATT/ATU/ATM/ATO populations, `lmw` implied weights | [ipynb](notebooks/ch10_estimands.ipynb) | [do](stata/ch10.do) | 11/11 ✅ |
| 11 | [The outcome model](ch11_outcome_model.py) | matched and weighted outcome models, bootstrap, sandwich, HC3, `svyglm`, `ipw()`, cluster SE and cluster bootstrap, non-collapsibility | [ipynb](notebooks/ch11_outcome_model.ipynb) | [do](stata/ch11.do) | 13 ✅ · 4 ❌ |
| 12 | [Continuous exposures](ch12_other_exposures.py) | normal-density stabilized weights for the 8 AM posted wait | [ipynb](notebooks/ch12_other_exposures.ipynb) | [do](stata/ch12.do) | 4/4 ✅ |
| 13 | [G-computation](ch13_g_comp.py) | clone–predict–average, `avg_comparisons` ATE/ATT/ATU, binary outcome RD/RR/OR, continuous exposure with splines, misspecification | [ipynb](notebooks/ch13_g_comp.ipynb) | [do](stata/ch13.do) | 10/10 ✅ |
| 14 | [Interaction](ch14_interaction.py) | effect modification by season: g-computation and ATE/ATT/ATC weights | [ipynb](notebooks/ch14_interaction.ipynb) | [do](stata/ch14.do) | 4/4 ✅ |
| 15 | [Missingness and measurement](ch15_missingness_measurement.py) | measurement error, five missingness DAGs, regression calibration and imputation, MICE (shown) | [ipynb](notebooks/ch15_missingness_measurement.ipynb) | [do](stata/ch15.do) | 13/13 ✅ |
| 16 | [Sensitivity analysis](ch16_sensitivity.py) | adjustment sets, negative-control exposure (lags 1–63) and outcomes, weekends and holidays, `tipr` | [ipynb](notebooks/ch16_sensitivity.ipynb) | [do](stata/ch16.do) | 9/9 ✅ |
| A | [The bootstrap](ch25_appendix_bootstrap.py) | regression on 1,000 resamples; percentile, bootstrap-t and BCa intervals; coverage | [ipynb](notebooks/ch25_appendix_bootstrap.ipynb) | [do](stata/ch25.do) | 3/3 ✅ |

Not ported: Chapter 1 (figures only), the DAG drawings and adjustment sets
of Chapters 4 and 16 (`ggdag`, `dagitty`), and Chapters 17–24, which are
still empty in the book. Shown but not compared: `optweight` and energy
weights (no Stata command), standardized mean differences
(`halfmoon::check_balance`, whose conventions could not be reproduced),
multiple imputation (random), and the coverage simulations.

Helpers: [`cir_data.py`](cir_data.py) (data), [`cirfit.py`](cirfit.py)
(results in comparable form, `ntile`, natural-spline knots, `int_t`, the
shared resamples), and in [`stata/`](stata/) the do-file helpers.
