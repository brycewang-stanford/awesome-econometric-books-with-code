# Ding, *A First Course in Causal Inference* — in StatsPAI

<img src="cover.jpg" alt="Cover of A First Course in Causal Inference" width="180" align="right">

Peng Ding,
[*A First Course in Causal Inference*](https://arxiv.org/abs/2305.18793)
(CRC Press, 2024; free on arXiv). The book's R code and data are on
[Harvard Dataverse](https://doi.org/10.7910/DVN/ZX3VEV) (CC0). Here every R
script that produces a number is redone in Python with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The scripts cover:

- randomized experiments: Fisher randomization tests, Neyman's variance,
  stratified and matched-pair experiments, rerandomization, Lin's estimator
  with HC2/HC3 and the super-population variance;
- observational studies: propensity-score stratification, IPW (Horvitz–Thompson
  and Hájek, truncated), doubly robust estimators of the ACE and the ATT,
  matching with bias correction (`teffects nnmatch`);
- sensitivity analysis: E-values, the ε-grid of Chapter 18, Rosenbaum bounds;
- regression discontinuity (`rdrobust`, local linear fits), noncompliance
  and IV (Wald, delta method, bootstrap, Fieller–Anderson–Rubin sets, 2SLS),
  fuzzy RD, Mendelian randomization, principal stratification, mediation,
  and time-varying treatments.

**Parity with Stata (StatsPAI 1.64.0): 148 of 181 results identical (✅ ≤ 1e-4 relative), and the other 33 are Monte Carlo p-values within three simulation standard errors (🎲).**
The full report is in [`parity/PARITY.md`](parity/PARITY.md).
The book's own R scripts are in [`original/`](original/) (fetched by
`python tools/fetch_original.py ding-first-course-causal-inference`).

## Run it

```bash
pip install statspai pyreadr jupytext
python ch12_doubly_robust.py   # or open notebooks/ch12_doubly_robust.ipynb
python dn_data.py              # only for the Stata run: exports the data as .dta
```

**Where the data come from.** [`dn_data.py`](dn_data.py) downloads each
file the book reads from Harvard Dataverse once, by its file id (dataset
version 4.0), into `~/.cache/ding-data` (or `$DING_CACHE`). A few examples
use data sets shipped with R packages: `lalonde` (Matching), `erpcp`
(sensitivitymw), `lead250` (sensitivitymv) and `BostonHousing` (mlbench)
come from the CRAN mirrors on GitHub at fixed commits, read with `pyreadr`;
`ZeaMays` and `UCBAdmissions` from Rdatasets at a fixed commit.
`python dn_data.py` writes every data set as `.dta` into the same folder for
the do-files in [`stata/`](stata/).

**Simulations, permutations and bootstraps.** R, NumPy and Stata draw
different random numbers. The chapter scripts draw with NumPy (fixed seeds,
the book's sample sizes and replications) and save the draws to
`<cache>/sim/`: normal and uniform draws, treatment assignments, and the
bootstrap resamples (`boot_index`). The do-files read them with
`dn_draws()` in [`stata/dn_setup.do`](stata/dn_setup.do), so simulation
results and bootstrap standard errors are identical in the two programs.
They are not the numbers printed in the book, which come from R's generator.
Permutation p-values (Chapters 3, 5, 8, 19) use each program's own draws and
are compared within three Monte Carlo standard errors (🎲). Run a chapter
script before its do-file. Where a simulation would need too many saved
draws, the do-file reproduces the estimates over the samples and the
script alone runs the inner bootstrap (Chapters 12, 21, 30; said in each
script). Chapter 29 runs 500 samples per design instead of the book's 10,000.

## Chapters

The book has no code for Chapters 10, 14 and 28. The appendices A1 and A2
are numbered 30 and 31 here.

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Correlation, association and the Yule–Simpson paradox](ch01_correlation_association_causation.py) | [ipynb](notebooks/ch01_correlation_association_causation.ipynb) | [do](stata/ch01.do) | 7/7 ✅ |
| 2 | [Potential outcomes](ch02_potential_outcomes.py) | [ipynb](notebooks/ch02_potential_outcomes.ipynb) | [do](stata/ch02.do) | 2/2 ✅ |
| 3 | [Completely randomized experiments and the Fisher randomization test](ch03_randomized_experiments_frt.py) | [ipynb](notebooks/ch03_randomized_experiments_frt.ipynb) | [do](stata/ch03.do) | 2/6 ✅ · 4 🎲 |
| 4 | [Neymanian repeated sampling inference](ch04_neymanian_inference.py) | [ipynb](notebooks/ch04_neymanian_inference.ipynb) | [do](stata/ch04.do) | 9/9 ✅ |
| 5 | [Stratification and post-stratification](ch05_stratified_experiments.py) | [ipynb](notebooks/ch05_stratified_experiments.ipynb) | [do](stata/ch05.do) | 7/9 ✅ · 2 🎲 |
| 6 | [Rerandomization and regression adjustment](ch06_rerandomization_regression_adjustment.py) | [ipynb](notebooks/ch06_rerandomization_regression_adjustment.ipynb) | [do](stata/ch06.do) | 4/4 ✅ |
| 7 | [Matched-pair experiments](ch07_matched_pair_experiments.py) | [ipynb](notebooks/ch07_matched_pair_experiments.ipynb) | [do](stata/ch07.do) | 4/4 ✅ |
| 8 | [Unifying the Fisherian and Neymanian inferences](ch08_frt_with_covariates.py) | [ipynb](notebooks/ch08_frt_with_covariates.ipynb) | [do](stata/ch08.do) | 12/36 ✅ · 24 🎲 |
| 9 | [Regression adjustment in the super-population](ch09_regression_adjustment_superpopulation.py) | [ipynb](notebooks/ch09_regression_adjustment_superpopulation.ipynb) | [do](stata/ch09.do) | 2/2 ✅ |
| 11 | [The propensity score: stratification and weighting](ch11_propensity_score.py) | [ipynb](notebooks/ch11_propensity_score.ipynb) | [do](stata/ch11.do) | 12/12 ✅ |
| 12 | [The doubly robust estimator](ch12_doubly_robust.py) | [ipynb](notebooks/ch12_doubly_robust.ipynb) | [do](stata/ch12.do) | 6/6 ✅ |
| 13 | [The average causal effect on the treated](ch13_att.py) | [ipynb](notebooks/ch13_att.ipynb) | [do](stata/ch13.do) | 2/2 ✅ |
| 15 | [Matching in observational studies](ch15_matching.py) | [ipynb](notebooks/ch15_matching.ipynb) | [do](stata/ch15.do) | 12/12 ✅ |
| 16 | [M-bias and Z-bias](ch16_overlap_bias.py) | [ipynb](notebooks/ch16_overlap_bias.ipynb) | [do](stata/ch16.do) | 10/10 ✅ |
| 17 | [The E-value](ch17_evalue.py) | [ipynb](notebooks/ch17_evalue.ipynb) | [do](stata/ch17.do) | 3/3 ✅ |
| 18 | [Sensitivity analysis for the average causal effect](ch18_sensitivity_dr.py) | [ipynb](notebooks/ch18_sensitivity_dr.ipynb) | [do](stata/ch18.do) | 2/2 ✅ |
| 19 | [Rosenbaum's sensitivity analysis for matched pairs](ch19_rosenbaum_sensitivity.py) | [ipynb](notebooks/ch19_rosenbaum_sensitivity.ipynb) | [do](stata/ch19.do) | 5/8 ✅ · 3 🎲 |
| 20 | [Regression discontinuity](ch20_regression_discontinuity.py) | [ipynb](notebooks/ch20_regression_discontinuity.ipynb) | [do](stata/ch20.do) | 8/8 ✅ |
| 21 | [Experiments with noncompliance: the CACE](ch21_instrumental_variables_experiments.py) | [ipynb](notebooks/ch21_instrumental_variables_experiments.ipynb) | [do](stata/ch21.do) | 11/11 ✅ |
| 22 | [Binary instrumental variables: mixture distributions](ch22_binary_iv.py) | [ipynb](notebooks/ch22_binary_iv.ipynb) | [do](stata/ch22.do) | 2/2 ✅ |
| 23 | [The econometric view of IV: Card (1995)](ch23_iv_card.py) | [ipynb](notebooks/ch23_iv_card.ipynb) | [do](stata/ch23.do) | 2/2 ✅ |
| 24 | [Fuzzy regression discontinuity](ch24_fuzzy_rd.py) | [ipynb](notebooks/ch24_fuzzy_rd.ipynb) | [do](stata/ch24.do) | 6/6 ✅ |
| 25 | [Mendelian randomization](ch25_mendelian_randomization.py) | [ipynb](notebooks/ch25_mendelian_randomization.ipynb) | [do](stata/ch25.do) | 3/3 ✅ |
| 26 | [Principal stratification](ch26_principal_stratification.py) | [ipynb](notebooks/ch26_principal_stratification.ipynb) | [do](stata/ch26.do) | 2/2 ✅ |
| 27 | [Mediation analysis](ch27_mediation.py) | [ipynb](notebooks/ch27_mediation.ipynb) | [do](stata/ch27.do) | 4/4 ✅ |
| 29 | [Time-varying treatment and confounding](ch29_time_varying_treatment.py) | [ipynb](notebooks/ch29_time_varying_treatment.ipynb) | [do](stata/ch29.do) | 2/2 ✅ |
| A1 | [Appendix A1: the bootstrap](ch30_appendix_bootstrap.py) | [ipynb](notebooks/ch30_appendix_bootstrap.ipynb) | [do](stata/ch30.do) | 1/1 ✅ |
| A2 | [Appendix A2: linear and logistic regressions](ch31_appendix_linear_models.py) | [ipynb](notebooks/ch31_appendix_linear_models.ipynb) | [do](stata/ch31.do) | 6/6 ✅ |

## Where the StatsPAI code needed care

| Book (R) | StatsPAI | Stata | Why |
|---|---|---|---|
| `car::hccm(fit)` | `sp.regress(..., robust="hc3")` | `regress ..., vce(hc3)` | `hccm` is HC3 by default |
| `lm(y ~ z * scale(x))`, coefficient of `z`, HC2 | `sp.lm_lin(data, y, z, xs, vce="hc2")` | `regress y z cx c.z#c.(cx), vce(hc2)` with standardised `cx` | — |
| Lin's estimator with the super-population variance (Ch. 9, 21) | `sp.lm_lin(..., vce="hc3", superpopulation=True)` | Mata | — |
| `Neyman_SRE()` | `sp.difference_in_means(..., blocks=)` | Mata | with K = 80 three strata have a single treated or control unit: StatsPAI 1.48.0 pools them for the variance (estimatr 2.0.0); the book and Stata have no standard error there, so it is not compared |
| `ipw.est()` with `pmax/pmin` truncation | `sp.ipw(normalize=False/True, trim=t, cross_fit=False)` | `teffects ipw` (Hájek) and Mata | `trim` clips the score at [t, 1 − t] |
| `OS_est()` doubly robust | `sp.aipw(cross_fit=False, trim=t, outcome_model="linear")` | `teffects aipw` and Mata | — |
| ATT with `pmin(0.9, e)` | `sp.ipw/sp.aipw(estimand="ATT", trim=(0, 0.9))` | `teffects ra/ipw, atet` and Mata | `teffects aipw` has no `atet` |
| `Match(Y, Tr, X, BiasAdjust=TRUE)` | `sp.match(method="nnmatch", estimand="ATT", metric="ivariance", bias_adjust=True)` | `teffects nnmatch, atet metric(ivariance) biasadj()` | `Match()`'s standard error is the homoskedastic one, `vce="iid"`; the matched pairs are `model_info["matches"]` |
| `senmw(method="t")` | `sp.rosenbaum_bounds(method="t", gamma_grid=)` | Mata | — |
| `rdrobust(y, x)`, `rdrobust(..., fuzzy=)` | `sp.rdrobust(..., rdrobust_version="4.1.1")` | `rdrobust` | Stata's rdrobust 11.1.1 picks slightly other bandwidths than R's 4.0.0 (the book's, StatsPAI's default) where the running variable has mass points; `rdrobust_version="4.1.1"` follows 11.1.1 and is compared, the book's 4.0.0 fit is printed |
| 2SLS by hand with `hccm(type="hc2")` | `sp.ivreg(..., robust="hc2")` | Mata | Stata's `ivregress` has no HC2 |
| `evalue()` | `sp.evalue(..., measure="RR" / "OR", rare=True)` | `csi`, `logit` | — |
| `glm(..., family=binomial)` inside bootstraps | `sp.logit` for the point estimates; Newton's method in [`dnfit.py`](dnfit.py) (`logit_ps`, `logit_coef`) inside the loops | `logit`; `dn_logit()` in Mata | thousands of refits; aliased columns dropped as `glm()` does |
| `lm()` with aliased columns in bootstrap resamples | `lm_coef` in [`dnfit.py`](dnfit.py) | `invsym()` | `lm()` drops a column that is a combination of earlier ones |

## Notes

- Chapter 8.3 (the simulation comparing FRTs with and without covariates)
  is not redone: it only illustrates power, and every statistic it uses is
  checked in 8.5.
- Chapter 18: the book's `OS_est_sa` adds the augmentation term where it
  must subtract it (at ε1 = ε0 = 1 it gives −3.01, not the doubly robust
  −0.019 of Chapter 12). The script reports the grid of the book's code and
  the corrected grid; both are checked against Stata.
- Chapter 21: with a weak instrument the first stage of a sample can be
  exactly zero; the summaries are over the finite Wald estimates.
