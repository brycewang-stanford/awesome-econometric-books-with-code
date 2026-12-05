# Adams, *Learning Microeconometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Learning Microeconometrics with R" width="180" align="right">

Christopher P. Adams,
[*Learning Microeconometrics with R*](https://www.routledge.com/Learning-Microeconometrics-with-R/Adams/p/book/9780367255381)
(Chapman & Hall/CRC, 2021; the author's online version and code are at
[github.com/christopherpadams/learningmicrometrics](https://github.com/christopherpadams/learningmicrometrics)).
The book writes most of its estimators by hand in base R — `lm`, `glm`
and `optim` on the author's own likelihoods and moment functions — and
applies them to the NLSM, NLSY97, Boston HMDA, NHTS, Card–Krueger,
timber-auction and twins data. Here the R code of every chapter that
produces an estimate is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (or, for the
book's own algorithms, NumPy) and checked against Stata 18, one number at a
time.

**Parity with Stata: 136 of 138 results identical, 2 within 2e-4.** The two
⚠️ are Stata stopping short — `heckman` at its default convergence tolerance
(Chapter 5) and `synth`'s quadratic programme on a nearly flat set of donor
weights (Chapter 10); in both the minimum is the same. Compared:
coefficients and standard errors of OLS, probit, logit, conditional logit,
Tobit, Heckman ML, 2SLS and two-way fixed effects; Manski bounds;
difference-in-differences tables; synthetic-control fits; and the book's
hand-written estimators (dual-path regression, sealed-bid and English
auction estimators, mixed-strategy equilibria, grid Bayesian and
empirical-Bayes posteriors), their bootstrap distributions and summaries.
Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-adams-learning-microeconometrics-r-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-adams-learning-microeconometrics-r-done.md).

## Run it

```bash
pip install statspai jupytext
python adm_data.py          # downloads the data once (about 100 MB, 84 MB of it the NHTS zip)
python ch05_selection.py    # or open notebooks/ch05_selection.ipynb
```

**Where the data come from.** No R is needed. `nls.csv` and
`UpdatedStateLevelData-2010.dta` come from the author's repository; the
other files (`hmda_aer.csv`, `NLSY97_min.csv`, `NLSY97_gender_book.csv`,
`NLSY97Panel.csv`, `cardkrueger.csv`, `auctions.csv`, `pubtwins.dta`,
`bat_ave.csv`) from the data folder of the book's Python companion
([amc-econ/learning_microeconometrics_with_python](https://github.com/amc-econ/learning_microeconometrics_with_python)),
`minimum wage.csv` from [iangow/lmwr](https://github.com/iangow/lmwr), and
the 2017 NHTS household file from [nhts.ornl.gov](https://nhts.ornl.gov) — each at a fixed commit or
release. [`adm_data.py`](adm_data.py) downloads them into
`~/.cache/adams-data` (or `$ADAMS_CACHE`); the do-files in
[`stata/`](stata/) read the same cache. Scripts with simulations write their
draws to `<cache>/sim/`, and the do-files read those draws, so both programs
use the same random numbers; run a chapter script before its do-file. The
book's R code, extracted from the author's HTML, is in
[`original/`](original/).

## Chapters

Numbered as in the printed book (the Introduction is chapter 0, the two
appendices 12 and 13).

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 0 | [Introduction](ch00_introduction.py) | the intern's minimum-wage regression | [ipynb](notebooks/ch00_introduction.ipynb) | [do](stata/ch00.do) | 2/2 ✅ |
| 1 | [Ordinary least squares](ch01_ols.py) | OLS by algebra, matrices and `lm`, sampling distribution, bootstrap, returns to schooling | [ipynb](notebooks/ch01_ols.ipynb) | [do](stata/ch01.do) | 9/9 ✅ |
| 2 | [Multiple regression](ch02_multiple_regression.py) | long and short regression, multicollinearity, Card's NLSM, dual-path estimator, Boston HMDA with bootstrap | [ipynb](notebooks/ch02_multiple_regression.ipynb) | [do](stata/ch02.do) | 18/18 ✅ |
| 3 | [Bounds estimation](ch03_bounds.py) | potential outcomes, Kolmogorov bounds (drawn), Manski natural, IV and monotone bounds, right-to-carry laws | [ipynb](notebooks/ch03_bounds.ipynb) | [do](stata/ch03.do) | 10/10 ✅ |
| 4 | [Estimating demand](ch04_demand.py) | revealed demand, LPM, ML for OLS, probit, McFadden probit/logit, multinomial logit, NHTS demand for rail | [ipynb](notebooks/ch04_demand.ipynb) | [do](stata/ch04.do) | 14/14 ✅ |
| 5 | [Estimating selection models](ch05_selection.py) | Tobit, NLSY97 minimum wages, Heckman ML, gender wage gap, returns to college | [ipynb](notebooks/ch05_selection.ipynb) | [do](stata/ch05.do) | 36/37 ✅ · 1 ⚠️ |
| 6 | [Demand estimation with IV](ch06_demand_iv.py) | Hotelling simulation, Wald and 2SLS estimates, demand shifters | [ipynb](notebooks/ch06_demand_iv.ipynb) | [do](stata/ch06.do) | 7/7 ✅ |
| 7 | [Estimating games](ch07_games.py) | third and fourth down equilibrium simulation, the OLS moment | [ipynb](notebooks/ch07_games.ipynb) | [do](stata/ch07.do) | 3/3 ✅ |
| 8 | [Estimating auction models](ch08_auctions.py) | GPV sealed-bid and Athey–Haile English estimators, timber auctions, collusion | [ipynb](notebooks/ch08_auctions.ipynb) | [do](stata/ch08.do) | 10/10 ✅ |
| 9 | [Panel data](ch09_panel.py) | first differences, DiD, Card–Krueger, fixed effects, NLSY97 federal minimum wage | [ipynb](notebooks/ch09_panel.ipynb) | [do](stata/ch09.do) | 12/12 ✅ |
| 10 | [Synthetic controls](ch10_synthetic_controls.py) | factor-model simulation, OLS weights, the wide-data problem, Abadie's estimator | [ipynb](notebooks/ch10_synthetic_controls.ipynb) | [do](stata/ch10.do) | 3/4 ✅ · 1 ⚠️ |
| 11 | [Mixture models](ch11_mixture_models.py) | twins and returns to schooling | [ipynb](notebooks/ch11_mixture_models.ipynb) | [do](stata/ch11.do) | 2/2 ✅ |
| 12 | [Appendix A: measuring uncertainty](ch12_uncertainty.py) | sampling, bootstrap, grid Bayes, empirical Bayes, the Sultan of the Small Sample Size | [ipynb](notebooks/ch12_uncertainty.ipynb) | [do](stata/ch12.do) | 8/8 ✅ |
| 13 | [Appendix B: statistical programming in R](ch13_r_primer.py) | summary statistics and regression on simulated data | [ipynb](notebooks/ch13_r_primer.ipynb) | [do](stata/ch13.do) | 2/2 ✅ |

**How the numbers compare with the book's.** All simulations are drawn
once with NumPy (R's generator cannot be reproduced), so simulated numbers
differ from the printed ones by sampling noise; the data examples follow the
book's code. Where the book's code differs from a standard estimator, the
standard one is compared and the chapter says so:

- The book's Heckman likelihood (`f_heckman`) fixes the outcome error's
  standard deviation at 1 and keeps ρ in (0, 1); `sp.heckman(method="ml")`
  and Stata's `heckman` estimate σ and ρ. For the returns to college the
  book passes only the selected rows to `f_heckman`, so the selection
  equation is not identified; the scripts use the whole sample
  (Chapter 5).
- The book's `lm_iv` reports bootstrap means and standard deviations; the
  scripts report the 2SLS estimates and their analytic standard errors
  (Chapter 6).
- The book's "multinomial logit" `f_logit` has generic coefficients — a
  conditional logit, `sp.clogit` on one row per person and alternative
  (Chapter 4).
- `glm(y ~ x)` without a family is a linear probability model
  (`sp.regress`, Chapter 5).
- In Chapter 9 the book subtracts the coefficient vector of a year-dummy
  regression (intercept, then contrasts) rather than its fitted values; the
  scripts do what the code does.

Not covered, with the reason in each chapter:

- Data that are not public: Dominick's cereal scanner data (Chapter 6),
  the NFL play-by-play file `NFLQ1.csv` (Chapter 7) and the Ashraf–Karlan–Yin
  savings experiment (Chapter 3).
- Estimators that `optim` (Nelder–Mead) cannot identify as written, so their
  answers are wherever the optimiser stops: `f_2mom`, `f_ols_gmm`,
  `f_iv_gmm` and the third-down `p3_fun` have fewer moments than parameters
  (Chapter 7); the multinomial probit simulator `f_biprobit` (Chapter 4).
- The author's own random-start algorithms with no StatsPAI or Stata
  counterpart: the LASSO and convex factor model of Chapter 10 and its
  NLSY97 applications, and the kmeans/kernel-density mixture estimator of
  Chapter 11 (so the twins regressions `lm3`, `lm4` and the Card–Krueger
  mixture are not reproduced).
- The probit of Appendix B: with these draws the data are completely
  separated, Stata refuses to fit it, and `sp.probit` returns the
  optimiser's stopping point with a warning. It is shown, not compared.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `lm(y ~ treat + as.factor(t))` | `sp.regress("y ~ treat + C(t)")`, Stata `i.t treat` | StatsPAI lists `C()` dummies before the other regressors |
| `optim(..., fn = f_heckman)` | `sp.heckman(..., method="ml")`; outcome and `select:` terms split with a helper | the default `method` is two-step |
| `optim(..., fn = f_tobit)` | `sp.tobit(df, formula=..., ll=0)` | `sigma` is reported in `model_info`, compared separately |
| `optim(..., fn = f_sc)` | `sp.synth(..., method="classic")` | without covariates every pre-period outcome is a predictor with equal weights (`v_method = "equal"`); Stata's `synth` standardises predictors, so the do-file sets `customV` to their variances |
| `optim(..., fn = f_logit)` | `sp.clogit` on long data, the outside good a row of zeros | no generic-coefficient multinomial logit on wide data |
| `quantile(x, type = 7)` | `numpy.quantile` | Stata reference: the Mata function `rq7` in [`adm_setup.do`](stata/adm_setup.do) |
| `x & y`, `x \| y` with `NA` | explicit three-valued logic | R's `FALSE & NA` is `FALSE`; a plain comparison with NaN in pandas is `False` |
