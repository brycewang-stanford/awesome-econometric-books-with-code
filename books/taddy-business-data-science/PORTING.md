# Porting plan: Taddy, *Business Data Science* (2019)

Status: **done** (2026-12-08; updated 2026-12-25). 9 scripts (ch01–ch09), 141 results compared with Stata 18
(one of them with R): 138 ✅ · 2 ⚠️ · 0 ❌ · 1 🎯 (none of the three is a StatsPAI error). Tested with
StatsPAI 1.62.0 and Stata 18 MP.
See the book README.

## Scope

- Book's code: the R scripts of `examples/` in TaddyLab/BDS (commit
  `1191b354a7b6e5dafd16de863eeb84267d693b9e`), copied to `original/` by
  `tools/fetch_original.py`. The scripts are not numbered by chapter; the
  table below maps them. The repository's per-chapter Jupyter notebooks run
  the same code and are not copied.
- Data: the files of `examples/` at the same commit; R package data
  (`MASS`, `Synth`, `textir`) from the CRAN mirror at fixed commits;
  `airquality` from Rdatasets; the GWAS p-values of `lipids.R` from the
  Global Lipids Genetics Consortium. All in `bds_data.py`.
- Random draws (folds, bootstrap and half-sample splits, k-means starts,
  the `endo.R` simulation): drawn with NumPy and saved to
  `~/.cache/bds-data/csv/`, so Stata uses the same ones.
- Lasso: `gamlr` (AICc by default) is replaced by `sp.glmnet` with saved
  folds and a fixed path; Stata repeats it with `stata/cvlam.ado` and
  `stata/lampath.ado` (see the README).

## Coverage

| Ch. | Book code | Ids | Stata |
|---|---|---|---|
| 1 | `web-browsers.R`, `lipids.R` (`betabayes.R`: not covered) | `sec1_*` | `summarize`, `regress`, BH step-up (`bh.ado`) |
| 2 | `oj.R`, `spam.R`, `ozone.R`, `timespace.R`, `pickup.R`, `stocks.R` | `sec2_*` | `regress`, `logit`, `ac` |
| 3 | `semiconductor.R`, `browsers.R` (`hockey.R`: not covered) | `sec3_*` | `logit`, forward AIC loop, lasso (`cvlam`) |
| 4 | `credit.R`, `naref.R`, `roc.R` (`glass.R`: not covered) | `sec4_*` | `lassologit`, `roctab` |
| 5 | `ORhealth.R`, `paidsearch.R`, `RD.R`, `endo.R` | `sec5_*` | `ttest`, `regress`, `logit` + `margins`, `ivregress`, `rdrobust` |
| 6 | `oj.R` (FWL), `abortion.R`, `orthoML.R`, `ORhealth.R` (HTE), `dominicks-beer.R`, `basque.R` | `sec6_*` | `regress`, lasso (`cvlam`), `rlasso` cross-fitting, `reghdfe` |
| 7 | `protein.R`, `rollcall_votes.R`, `nbc.R`, `gas.R`, `wine.R` | `sec7_*` | `cluster kmeans`, `pca`, `regress`, lasso |
| 8 | `text.R` (congress109, we8there), `lastfm.R` (not covered) | `sec8_*` | lasso, `pca` |
| 9 | `calhomes.R` (lasso), `prostate_cancer.R` and trees (not covered), `lagp.R` (shown) | `sec9_*` | lasso |

`deviance.R` (the book's `deviance()` and `R2()`) is in `bdsfit.py`;
`beerproc.R` builds `dominicks-beer.rda` from the Kilts Center's raw files,
which are not distributed (the `.rda` is).
