# van der Laan et al., *Targeted Learning in R* — in StatsPAI

<img src="cover.jpg" alt="Title card for Targeted Learning in R" width="180" align="right">

Mark van der Laan, Jeremy Coyle, Nima Hejazi, Ivana Malenica, Rachael
Phillips and Alan Hubbard, *Targeted Learning in R: Causal Data Science with
the tlverse Software Ecosystem* (online draft).
Free online: <https://tlverse.org/tlverse-handbook/>. The handbook's R code,
chapter by chapter, is re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.63.0): 25 of 26 results identical; the other one (🎯, one of nine
folds of the cross-validated MSE of an ARIMA(5,1,1)(0,1,1)₁₂) has no unique solution, and its log
likelihoods agree.** Full report: [`parity/PARITY.md`](parity/PARITY.md).

**What is compared.** The book's estimators are Super Learner ensembles and
TMLE (sl3, tmle3, tmle3mopttx, tmle3shift, tmle3mediate). Their folds and
learners (random forests, xgboost) are random, and Stata has no TMLE. Parity
is therefore checked on a **deterministic core**: the same folds and the
same parametric learners (OLS, logit) on both sides, with the TMLE targeting
step written out in Stata ([`stata/tmle_ate.ado`](stata/tmle_ate.ado),
[`stata/lmtp1.ado`](stata/lmtp1.ado)). The Super Learner fits are run with
scikit-learn stand-ins and printed, not compared. Examples the book does not
have are marked "added".

## Run it

```bash
pip install statspai jupytext scikit-learn
python tlv_data.py           # downloads the data once into ~/.cache/tlv-data
python ch07_tmle3.py         # or open notebooks/ch07_tmle3.ipynb
python tlfit.py              # before the do-files: writes their inputs to <cache>/stata/
```

The random parts (cross-validation folds, the simulated data of Chapter 9,
the 600-row sample of Chapter 10) are drawn with NumPy and fixed seeds in
[`tlfit.py`](tlfit.py); R's random numbers cannot be reproduced, so these
numbers match Stata but not the book. The do-files in [`stata/`](stata/) read
the same rows from `<cache>/stata/` (`$TLV_CACHE` overrides the cache).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [The WASH Benefits data](ch03_data.py) | [ipynb](notebooks/ch03_data.ipynb) | [do](stata/ch03.do) | 2/2 ✅ |
| 5 | [Cross-validation (origami)](ch05_origami.py) | [ipynb](notebooks/ch05_origami.ipynb) | [do](stata/ch05.do) | 7 ✅ · 1 🎯 |
| 6 | [Super Learning (sl3)](ch06_sl3.py) | [ipynb](notebooks/ch06_sl3.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [TMLE for the ATE (tmle3)](ch07_tmle3.py) | [ipynb](notebooks/ch07_tmle3.ipynb) | [do](stata/ch07.do) | 5/5 ✅ |
| 8 | [Optimal individualized treatment rules (tmle3mopttx)](ch08_mopttx.py) | [ipynb](notebooks/ch08_mopttx.ipynb) | [do](stata/ch08.do) | 1/1 ✅ |
| 9 | [Stochastic shift interventions (tmle3shift)](ch09_shift.py) | [ipynb](notebooks/ch09_shift.ipynb) | [do](stata/ch09.do) | 3/3 ✅ |
| 10 | [Causal mediation (tmle3mediate)](ch10_mediation.py) | [ipynb](notebooks/ch10_mediation.ipynb) | [do](stata/ch10.do) | 1/1 ✅ |
| 11 | [Survival (draft chapter)](ch11_survival.py) | [ipynb](notebooks/ch11_survival.ipynb) | [do](stata/ch11.do) | 1/1 ✅ |

Chapters 1, 2 and 4 have no computation (Chapter 4's only code draws a DAG).

What each chapter checks:

- **3**: `skim`-style summaries of every numeric column (n, missing, mean,
  sd, quartiles with Stata's percentile rule) and the factor counts.
- **5**: rolling-origin and rolling-window fold indices; `lm(whz ~ .)` on 500
  rows; its resubstitution and 10-fold CV MSE on fixed folds; the rolling-origin
  CV of two seasonal ARIMA models of `AirPassengers`.
- **6**: `process_missing` (medians, missing counts, `delta_` indicators); the
  GLM on the sl3 task and its 10-fold CV risk with standard error; the
  Cardiovascular Health Study logit of the exercises. The Super Learner
  (mean, OLS, ridge, lasso, random forest, gradient boosting) runs on the same
  folds and is printed.
- **7**: TMLE of the ATE of Nutrition + WSH against Control with OLS Q̄ and
  logit g; `sp.aipw` against `teffects aipw`; the seven treatment-specific
  means and their contrast; the exercise on `cpp` (binary outcome).
- **8** (added): a logit blip, the rule "treat when the blip is positive" and
  its augmented-IPW value with `sp.policy_value`.
- **9**: E[Y(A + 0.5)] and E[Y(A + δ)], δ ∈ {−1, 0, 1}, by `sp.lmtp` with
  logistic nuisance models, and the least-squares MSM slope.
- **10** (added): natural direct and indirect effects through `aged` by the
  linear-model formulas, delta-method standard errors.
- **11**: Kaplan–Meier survival of each arm at t = 1…10 with Greenwood
  standard errors.

The one row that is not compared as it is:

- 🎯 `ex5_5_m2_f1`: fold 1 of the ARIMA(5,1,1)(0,1,1)₁₂ has 23 observations
  for 8 parameters, and its likelihood has no maximum inside the stationary
  region. It rises towards the edge, where R's `arima` from many starts
  gives forecast MSEs between 137 and 169 at log likelihoods within 6e-4 of
  each other. `sp.arima` stops on the edge (log likelihood 58.010157, MSE
  192.6), Stata, which does not impose stationarity, just outside it
  (58.010129, 184.3). The log likelihoods are compared (`ex5_5_m2_ll` ✅),
  the MSE of this fold and the mean over the folds are not.

The likelihood has several local maxima on the other windows too, and
Stata's `arima` from its own start stops at a lower one in seven of the nine
folds. The do-file therefore also starts it from 20 random points
([`arimams.ado`](stata/arimams.ado)), and `sp.arima(boundary="adopt")`
accepts a maximum with an MA root on the unit circle, as Stata does. Folds
2–9 then agree (`ex5_5_m2` ✅).

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `tmle3(tmle_ATE(...), ...)` with Super Learners | `sp.tmle(d, y, a, W, Q=[Q̄₀, Q̄₁], g1W=g)` with OLS / logit fits | the deterministic core; `sp.tmle` scales Y to [0, 1], bounds g to [0.025, 0.975], as `tmle_ate.ado` does |
| `tmle_TSM_all()` (7 arms, multinomial g) | `sp.tmle(..., estimand="EY1")` on each arm's indicator, binary logit g per arm; the contrast from the two influence functions | `sp.tmle` takes a 0/1 treatment only |
| `process_missing()`, `make_sl3_Task()` | `tlfit.process_missing`, `tlfit.dummies` | median / mode imputation and `delta_` indicators, factors coded as R does (first sorted level is the base) |
| `Lrnr_glmnet`, `Lrnr_ranger`, `Lrnr_xgboost` | scikit-learn `LassoCV`, `RandomForestRegressor`, `HistGradientBoostingRegressor` in `sp.super_learner` | xgboost is not installed; the SL is printed only |
| `folds_rolling_origin()`, `folds_rolling_window()` | NumPy index arithmetic (`rolling` in `ch05_origami.py`) | `sp.kfold_split` makes only V-fold splits |
| `arima()` (CSS-ML) | `sp.arima(...)`; Stata `arima ..., technique(nr)` with tight tolerances | exact ML on both sides |
| `tmle_shift()` with `haldensify` | `sp.lmtp(..., shift=lambda a: a + δ)` with its default logistic learners | same parameter, density ratio by classification instead of a HAL density |
| `tmle_NIE()`, `tmle_NDE()` | `sp.mediation_decompose(..., inference="analytical")` | no efficient mediation estimator; a linear-model decomposition is added instead |
| `sp.lmtp(outcome_learner=LogisticRegression())` | leave `outcome_learner` unset | StatsPAI 1.47.0 used a classifier's labels as probabilities; 1.48.0 uses the positive-class probability, so a classifier now works too |
| Stata `logit` with a perfect predictor | `replace g = 0 if missing(g)` before the TMLE | Stata drops the 18 rows; R and `sp.logit` keep them with g ≈ 0, bounded to 0.025 |

## Not covered

No StatsPAI counterpart (listed in the notes on StatsPAI):

- **Ch. 5**: the leave-one-out, Monte Carlo and bootstrap fold displays
  (random index sets with nothing to estimate). The random-forest CV runs with
  scikit-learn and is printed only.
- **Ch. 6**: variable importance (`importance()`), screeners and learner
  pipelines. The ensemble (NNLS) and the discrete Super Learner
  (`sp.super_learner(meta="nnls" | "discrete")`) are fitted, and their
  weights, CV risks and counterfactual means printed only: Stata has no
  Super Learner.
- **Ch. 7**: the Super Learner TMLE is printed only; the manual
  `Targeted_Likelihood` steps give the same numbers as the spec-based fit.
- **Ch. 8**: every tmle3mopttx fit (the blip rule with its Super Learners,
  the resource constraint, the categorical rules, variable importance).
- **Ch. 9**: the HAL conditional density and the influence-function weighted
  MSM; the WASH Benefits shift of `momage` (`eval = FALSE` in the book).
- **Ch. 10**: `tmle_NIE`, `tmle_NDE` (three mediators, lasso learners) and
  the population intervention effects (`eval = FALSE` in the book).
- **Ch. 11**: the survival TMLE (`tmle_survival`).

Plots are not reproduced.

## Data

```python
from tlv_data import read
df = read("washb_data")
```

The handbook reads its data from several places. [`tlv_data.py`](tlv_data.py)
downloads each file at a pinned commit; the R package data (sl3,
tmle3mopttx) are taken at the commits in the handbook's `renv.lock` and read
with `rdata` (no R needed). Total download: about 2.4 MB.

| Data set | Source | Used in | Rows × cols |
|---|---|---|---|
| `washb_data` | [tlverse/tlverse-data](https://github.com/tlverse/tlverse-data) | WASH Benefits Bangladesh trial, Ch. 3, 5–7, 9, 10 | 4,695 × 28 |
| `AirPassengers` | R's `datasets`, via [Rdatasets](https://github.com/vincentarelbundock/Rdatasets) | Ch. 5, time-series cross-validation | 144 × 2 |
| `chspred` | [benkeser/sllecture](https://github.com/benkeser/sllecture) | Ch. 6 exercises (Cardiovascular Health Study) | 4,590 × 28 |
| `cpp` | R package sl3 1.4.5 | Ch. 7 exercise (Collaborative Perinatal Project) | 1,912 × 33 |
| `data_bin` | R package tmle3mopttx 1.0.0 | Ch. 8, simulated, binary treatment | 1,000 × 5 |
| `data_cat_realistic` | R package tmle3mopttx 1.0.0 | Ch. 8, simulated, categorical treatment | 1,000 × 6 |
| `veteran` | [tlverse/deming2019-workshop](https://github.com/tlverse/deming2019-workshop) | draft survival chapter, not in the online book | 137 × 9 |
| `NHEFS` | the handbook's `data/` folder | no chapter reads it | 1,629 × 64 |

## Original code

[`original/`](original/), 26 files: the handbook's R Markdown source (one
`.Rmd` per chapter) and `R_code/`, the R code of each chapter extracted from
it, from [tlverse/tlverse-handbook](https://github.com/tlverse/tlverse-handbook)
at commit `2931693`. `11-tmle3survival.Rmd` is a draft that the online book
leaves out. CC BY 4.0.

## Gaps

- The book's estimators are Super Learner ensembles and TMLE. Stata has no
  TMLE in its base commands, and the ensembles' cross-validation splits are
  random; the port therefore compares a deterministic core (fixed folds,
  OLS / logit learners, TMLE written out in Stata) and prints the ensembles.
  Community commands (`eltmle`, `pystacked`) are not used: `eltmle` runs R's
  SuperLearner and `pystacked` calls scikit-learn, so neither is an
  independent check.
- `data_cat_realistic` (Chapter 8's categorical treatment) and `NHEFS` are
  downloaded but not used: no StatsPAI estimator covers the categorical
  rules, and no chapter reads `NHEFS`.
