# Taddy, *Business Data Science* — in StatsPAI

Matt Taddy, *Business Data Science: Combining Machine Learning and Economics
to Optimize, Automate, and Accelerate Business Decisions* (McGraw-Hill,
2019). The author's R scripts for the book's examples (GitHub
[TaddyLab/BDS](https://github.com/TaddyLab/BDS)) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 138 of 141 results identical, 2 close (⚠️), 1 at the
same optimum of a tie (🎯). None of the three is a StatsPAI error; the reason for each is given
below and in the report.** Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext rdata scikit-learn
python bds_data.py                # downloads the book's data once
python ch05_experiments.py        # or open notebooks/ch05_experiments.ipynb
```

**Where the data come from.** [`bds_data.py`](bds_data.py) downloads into
`~/.cache/bds-data` (or `$BDS_CACHE`):

- the data files of the book's repository, pinned to one commit:
  `https://raw.githubusercontent.com/TaddyLab/BDS/1191b354a7b6e5dafd16de863eeb84267d693b9e/examples/<file>`
  (`web-browsers.csv`, `browser-domains.csv`, `browser-sites.txt`,
  `browser-totalspend.csv`, `oj.csv`, `spam.csv`, `airline.csv`, `dja.csv`,
  `pickup.csv`, `stocks.csv`, `tbills.csv`, `bigstocks.csv`,
  `semiconductor.csv`, `credit.csv`, `RD.csv`, `paidsearch.csv`,
  `abortion.dat`, `us_cellphone.csv`, `dominicks-beer.rda`, `protein.csv`,
  `rollcall-votes.csv`, `rollcall-members.csv`, `nbc_showdetails.csv`,
  `nbc_pilotsurvey.csv`, `nbc_demographics.csv`, `gasoline.csv`, `wine.csv`,
  `CAhousing.csv`, `prostate.csv`, and the three Oregon Health Insurance
  Experiment files in `OHIE_Public_Use_Files/OHIE_Data/`);
- the R data sets the scripts load with `data()`, from the CRAN mirror on
  GitHub at fixed commits: `fgl`, `mcycle` (MASS,
  `https://github.com/cran/MASS/raw/09cbdbe741b14d88191a14972e7044ed31285746/data/`),
  `basque` (Synth, `.../cran/Synth/raw/ff03e7fdac238e1d3303d48c1a077cc7f8766a99/data/`),
  `congress109`, `we8there` (textir,
  `.../cran/textir/raw/c501b53a3d7a15ebc33d4ee7fa562ebb5c6d3946/data/`);
- `airquality` from the Rdatasets archive
  (`https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/datasets/airquality.csv`);
- the GWAS p-values of `lipids.R` from the Global Lipids Genetics
  Consortium (`https://csg.sph.umich.edu/willer/public/lipids2013/jointGwasMc_LDL.txt.gz`),
  which the book's repository does not hold.

The chapter scripts write what Stata needs (designs, NumPy-drawn folds and
random draws, penalty paths) to `~/.cache/bds-data/csv/` with
`bds_data.save`; run a chapter script before its do-file. The book's R
scripts are kept unchanged in [`original/`](original/).

## Chapters

| Ch. | Topic | R scripts | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Uncertainty](ch01_uncertainty.py) | `web-browsers.R`, `lipids.R` | [ipynb](notebooks/ch01_uncertainty.ipynb) | [do](stata/ch01.do) | 5/5 ✅ |
| 2 | [Regression](ch02_regression.py) | `oj.R`, `spam.R`, `ozone.R`, `timespace.R`, `pickup.R`, `stocks.R` | [ipynb](notebooks/ch02_regression.ipynb) | [do](stata/ch02.do) | 44/44 ✅ |
| 3 | [Regularization](ch03_regularization.py) | `semiconductor.R`, `browsers.R` | [ipynb](notebooks/ch03_regularization.ipynb) | [do](stata/ch03.do) | 10 ✅ · 1 ⚠️ |
| 4 | [Classification](ch04_classification.py) | `credit.R`, `naref.R`, `roc.R` | [ipynb](notebooks/ch04_classification.ipynb) | [do](stata/ch04.do) | 5/5 ✅ |
| 5 | [Experiments](ch05_experiments.py) | `ORhealth.R`, `paidsearch.R`, `RD.R`, `endo.R` | [ipynb](notebooks/ch05_experiments.ipynb) | [do](stata/ch05.do) | 27/27 ✅ |
| 6 | [Controls](ch06_controls.py) | `oj.R`, `abortion.R`, `orthoML.R`, `ORhealth.R`, `dominicks-beer.R`, `basque.R` | [ipynb](notebooks/ch06_controls.ipynb) | [do](stata/ch06.do) | 21 ✅ · 1 🎯 |
| 7 | [Factorization](ch07_factorization.py) | `protein.R`, `rollcall_votes.R`, `nbc.R`, `gas.R`, `wine.R` | [ipynb](notebooks/ch07_factorization.ipynb) | [do](stata/ch07.do) | 18/18 ✅ |
| 8 | [Text as data](ch08_text.py) | `text.R` | [ipynb](notebooks/ch08_text.ipynb) | [do](stata/ch08.do) | 3 ✅ · 1 ⚠️ |
| 9 | [Nonparametrics](ch09_nonparametrics.py) | `calhomes.R`, `lagp.R` | [ipynb](notebooks/ch09_nonparametrics.ipynb) | [do](stata/ch09.do) | 5/5 ✅ |

Examples are named after the book's chapters and sections (`sec6_2_dml` is
the double ML estimate of section 6.2).

What the differences are, and one result compared with R (none is a
StatsPAI error):

- ⚠️ `sec3_3_web_1se`: the same 91 non-zero coefficients at the same
  penalty; the largest absolute difference is 7.1e-6, and two small
  coefficients pass 1e-4 relative (6.6e-4 and 5.1e-4). The coordinate
  descents stop at slightly different points on 1,000 standardized columns.
- 🎯 `sec6_3_hte`: a tie between two neighbouring penalties. The CV errors at
  the 82nd and 83rd penalties differ by 2.4e-8, less than the fold fits of the
  two programs, so StatsPAI picks the 82nd and Stata the 83rd. The CV error at
  the minimum agrees (`sec6_3_hte_cvm`), and at Stata's penalty the average
  effect agrees to 5.8e-5.
- ✅ `sec6_5_placebo` is compared with R's `glmnet`
  ([`r/ch06.R`](r/ch06.R)), not Stata: for Madrid, Stata's lasso stops at the
  67th of the 87 penalties in one leave-one-out training set, so its CV
  misses the minimum at the end of the path (gap −0.863; R and StatsPAI
  −1.390). The other 16 regions agree with Stata too, to 5e-5.
- ⚠️ `sec8_2_words`: in folds 2–4 Stata's lasso drops bigram columns that are
  linearly dependent within the training set; `sp.glmnet` keeps them, as R's
  glmnet does. The CV error differs by 4.5e-4.

## How the lasso is compared

Every lasso in the book is Taddy's `gamlr`, whose default choice of the
penalty is the corrected AIC (AICc), with `cv.gamlr` for cross-validation
on random folds. StatsPAI's `sp.glmnet` solves the same lasso problem
(`gamlr` with `gamma = 0`), but has no AICc selection. The scripts
therefore:

- fit the path down to `gamlr`'s `lambda.min.ratio` (0.01 unless the book
  sets `lmr`);
- draw the folds once with NumPy and save them, and fit every training set
  at exactly the full-sample penalties (`lambda_=`);
- compare the cross-validated error at the minimum, the CV-min and 1se
  penalties, and the coefficients there.

Stata repeats each fit at the same penalties with
[`stata/lampath.ado`](stata/lampath.ado) and [`stata/cvlam.ado`](stata/cvlam.ado):
`lasso linear` with `selection(none) lambda()` (its objective is glmnet's;
always-included variables and `standardize = FALSE` need the penalty
rescaled, see the ado file), and lassopack's `lassologit` for the logistic
lasso (official `lasso logit` stops when its post-selection logit fails to
converge). Where the design has exactly collinear columns (`naref` factors
with every level a dummy, phone × state, duplicate phrases) the lasso's
coefficients are not unique; there only the cross-validated error, the
chosen penalties and unique quantities (a treatment coefficient, fitted
probabilities, an average effect) are compared. The penalties chosen this
way are not the book's (AICc, other folds), so the coefficients differ
from the printed ones.

Double machine learning (`orthoML.R`) fits its nuisance regressions with
`cv.gamlr`/`gamlr` inside each fold in the book; here `sp.dml` uses the
plug-in lasso (`sp.rlasso`), which needs no penalty selection, and Stata
cross-fits with lassopack's `rlasso` on the same folds.

## Not covered

Missing in StatsPAI 1.48.0 (not built
here):

- AICc / AIC / BIC selection along a lasso path (`gamlr`'s default, used
  throughout Chapters 3, 6 and 7) and the gamma lasso (`gamma > 0`);
- sparse-matrix input for `sp.glmnet`: the hockey player model
  (`hockey.R`, 69,449 × 2,632) and the full-data heterogeneous beer
  elasticities (1.6 million × 1,000 dummies);
- the multinomial logistic lasso, distributed multinomial regression and
  multinomial inverse regression (`distrom::dmr`, `textir::srproj`);
- topic models (`maptpx::topics`) and association rules (`lastfm.R`);
- CART trees (`tree`, `cv.tree`, `prune.tree`), Breiman random forests
  (`ranger`, `randomForest`) and the causal tree (`causalTree`);
- R's `loess` (the curves of the RD figure).

Shown, not compared (no Stata counterpart, or a picture of random
draws): partial least squares (`sp.pls`), the Gaussian process of
`lagp.R` (`sp.gp_regress`, not `laGP`'s kernel), the information criteria
of the 200 one-start k-means fits of the wine data, the lassos on the
298 raw wine interactions and on the 401 gasoline wavelengths
(coordinate descent does not converge on them at a tight tolerance, in
R's `glmnet` either), the ozone bootstrap,
the simulated AR(1) series and the Beta–binomial picture (`betabayes.R`).
The first part of `text.R` reads the author's lecture slides (PDF), which
are not in the repository.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `cv.gamlr(x, y, free=j)` | `sp.glmnet(penalty_factor=[...0 at j...])` | glmnet rescales the penalty factors to sum to p; Stata's `lasso` needs its penalty multiplied by p/(p − f) |
| `cv.gamlr(..., standardize=FALSE)` | `sp.glmnet(standardize=False)` | Stata: `penaltywt(1/sd)` and a rescaled penalty (`lampath.ado`) |
| `glm(FAIL ~ ., family=binomial)` on 200 signals | `sp.logit` | in one training set of the out-of-sample loop the signals separate the outcome completely; `sp.logit` says so and that fold is not compared |
| `R2()` with `predict(type="response")` | deviance from the linear index | probabilities round to 0 or 1 (spam, semiconductors); `bdsfit.deviance_logit` keeps the log terms finite |
| `vcovCL()`, `vcovHC()` | `sp.regress(cluster=)`, `robust="hc3"` | R's `vcovHC` default is HC3, `vcovCL` is CR1 |
| `knn(train, test, cl, k)` | `sp.discrim(method="knn", priors="proportional", ties="nearest")` | `knn`'s majority vote is the posterior with the group shares as priors; a tied vote, which `knn` breaks at random, goes to the nearest tied neighbour (Stata `discrim knn, ties(nearest)`) |
| `kmeans(x, k, nstart)` | `sp.kmeans(start=rows)` | starts drawn with NumPy and saved; R's default algorithm is Hartigan–Wong, StatsPAI and Stata use Lloyd's |
