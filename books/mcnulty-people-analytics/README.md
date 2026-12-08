# McNulty, *Handbook of Regression Modeling in People Analytics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Handbook of Regression Modeling in People Analytics" width="180" align="right">

Keith McNulty, *Handbook of Regression Modeling in People Analytics: With
Examples in R and Python* (2nd ed., Chapman & Hall/CRC).
Free online: <https://peopleanalytics-regression-book.org/>.
The book's R examples, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 99 results; 75 identical, 5 within 1e-2, 13 MCMC
posteriors within Monte Carlo error, 6 differ (each one explained: 4 are
StatsPAI problems — the zero-inflated negative binomial stops at a lower
local maximum, and 1.47.0's Brant test, fixed on StatsPAI's main branch —
and 2 are Stata MCMC chains that do not mix).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-mcnulty-people-analytics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-mcnulty-people-analytics-done.md).

## Run it

```bash
pip install statspai jupytext
python hrpa_data.py               # downloads the data once; writes CSV copies for Stata
python ch05_binomial_logistic.py  # or open notebooks/ch05_binomial_logistic.ipynb
```

The data go to `~/.cache/hrpa-data` (or `$HRPA_CACHE`). `python hrpa_data.py`
also writes CSV copies of the data and of the subsamples of the Bayesian
chapters to `<cache>/csv`, which the Stata reference runs in [`stata/`](stata/)
read (`cd stata; stata-mp -b do ch05.do`). [`mpfit.py`](mpfit.py) holds the
small helpers shared by the chapters (several numbers as one example, the
pseudo-R² measures).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [The basics: summary statistics](ch02_basics.py) | [ipynb](notebooks/ch02_basics.ipynb) | [do](stata/ch02.do) | 2/2 ✅ |
| 3 | [Statistics foundations: tests and correlation](ch03_statistics.py) | [ipynb](notebooks/ch03_statistics.ipynb) | [do](stata/ch03.do) | 6/6 ✅ |
| 4 | [Linear regression](ch04_linear_regression.py) | [ipynb](notebooks/ch04_linear_regression.ipynb) | [do](stata/ch04.do) | 12/12 ✅ |
| 5 | [Binomial logistic regression](ch05_binomial_logistic.py) | [ipynb](notebooks/ch05_binomial_logistic.ipynb) | [do](stata/ch05.do) | 7/7 ✅ |
| 6 | [Multinomial logistic regression](ch06_multinomial.py) | [ipynb](notebooks/ch06_multinomial.ipynb) | [do](stata/ch06.do) | 8/8 ✅ |
| 7 | [Proportional odds logistic regression](ch07_ordinal.py) | [ipynb](notebooks/ch07_ordinal.ipynb) | [do](stata/ch07.do) | 7 ✅ · 1 ❌ |
| 8 | [Count outcomes: Poisson, negative binomial, zero-inflated](ch08_count.py) | [ipynb](notebooks/ch08_count.ipynb) | [do](stata/ch08.do) | 8 ✅ · 3 ❌ |
| 9 | [Explicit and latent hierarchy: mixed models, CFA and SEM](ch09_hierarchical.py) | [ipynb](notebooks/ch09_hierarchical.ipynb) | [do](stata/ch09.do) | 6 ✅ · 4 ⚠️ |
| 10 | [Survival analysis](ch10_survival.py) | [ipynb](notebooks/ch10_survival.ipynb) | [do](stata/ch10.do) | 4/4 ✅ |
| 11 | [Power analysis](ch11_power.py) | [ipynb](notebooks/ch11_power.ipynb) | [do](stata/ch11.do) | 4 ✅ · 1 ⚠️ |
| 12 | [Bayesian inference](ch12_bayesian_inference.py) | [ipynb](notebooks/ch12_bayesian_inference.ipynb) | [do](stata/ch12.do) | 1/1 ✅ |
| 13 | [Bayesian linear regression](ch13_bayesian_linear.py) | [ipynb](notebooks/ch13_bayesian_linear.ipynb) | [do](stata/ch13.do) | 2 ✅ · 5 🎲 |
| 14 | [Other Bayesian regression models](ch14_other_bayesian.py) | [ipynb](notebooks/ch14_other_bayesian.ipynb) | [do](stata/ch14.do) | 5 ✅ · 5 🎲 · 2 ❌ |
| 15 | [Causal inference](ch15_causal_inference.py) | [ipynb](notebooks/ch15_causal_inference.ipynb) | [do](stata/ch15.do) | 3 ✅ · 3 🎲 |

Chapters 1 (the importance of regression in people analytics) and 16
(further learning) have no estimation and are not covered.

What the differences are:

- ❌ `ex8_7`, `ex8_7_inflate`, `ex8_7_alpha`: **StatsPAI difference** —
  `sp.zinb` stops at a lower local maximum of the zero-inflated negative
  binomial likelihood (−2811.6132 against Stata's −2811.3288); the
  inflation equation differs completely, the count equation in the third
  digit. Stata, started from StatsPAI's estimates, stays there, so both
  points are maxima.
- ❌ `ex7_5`: **StatsPAI difference** — 1.47.0's `brant_test` after
  `sp.ologit` is not Brant's test (omnibus χ² 5.30 against 14.16 from
  Stata's and R's `brant`); StatsPAI's changelog records the fix on its
  main branch, not yet released.
- ❌ `ex14_3`, `ex14_7_var`: **Stata's MCMC chains** — `bayes: ologit`
  mixes poorly even in blocks with 50,000 draws (efficiency 0.002), and
  `bayes: melogit`'s random-intercept variance stays near 0.04 although
  the ML estimate is 3.25. StatsPAI's posteriors sit next to the ML fits;
  the other parameters of both models agree within Monte Carlo error.
- ⚠️ `ex9_4`, `ex9_5`, `ex9_6`: by definition — StatsPAI's RMSEA, like
  lavaan's, divides by N, Stata's by N − 1 (a factor of 1.000237); χ²,
  CFI, TLI and SRMR agree.
- ⚠️ `ex9_6_paths`: the eight structural coefficients agree to about 3e-7
  in absolute terms; the relative gap of 1.2e-4 is on the near-zero `Eco`
  path (0.0018), at the optimisers' tolerance.
- ⚠️ `ex11_5`: **StatsPAI difference** — `sp.power_ols` uses a normal
  approximation; WebPower and Stata use the exact noncentral F (2e-4 apart).
- 🎲 the Bayesian models (chapters 13–15): posterior means within three
  Monte Carlo standard errors of Stata's; the maximum-likelihood fits on the
  same samples (added, ✅) anchor them, and so does the conjugate normal
  model, whose posterior is exact (✅).

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `relevel(product, ref = "A")`; `multinom(...)` | `sp.mlogit(..., base=0)` | `base` is the position of the reference outcome among the sorted outcomes |
| `polr(...)$zeta` | the `/cut1`, `/cut2` terms of `sp.ologit` | same sign convention as `polr` and Stata |
| `DescTools::PseudoR2(..., c("McFadden", "CoxSnell", "Nagelkerke", "Tjur"))` | `mpfit.pseudo_r2` from `.diagnostics` | StatsPAI reports McFadden's only |
| `glm(..., family = "quasipoisson")` | `sp.glm(..., family="poisson", scale="x2")` | |
| `zeroinfl(y ~ x \| z)` | `sp.zip_model` / `sp.zinb(..., inflate=[...])` | 1.47.0 takes column names only, not `C()` |
| `survfit(Surv(month, left) ~ g)` | `sp.kaplan_meier(..., conf_type="log")` | R's intervals are on the log scale, StatsPAI's and Stata's default on log–log |
| `coxph(...)` | `sp.cox("month + left ~ ...")` | Efron ties, as `coxph`; Stata needs `efron` |
| `cox.zph(m)` | `.ph_test()` (R's score test); `.ph_test(method="approx")` | Stata's `estat phtest` is the older approximation, which is what is compared |
| `lavaan::cfa`, `lavaan::sem` | `sp.path_analysis(model, data)` in lavaan syntax | the fit measures are in `.fit`, the parameter table in `.params` |
| `wp.t(d = 0.5, p = 0.8, type = "paired")` | `sp.power_ttest(delta=0.5, power=0.8, type="paired")` | `params["n_exact"]` is WebPower's real-valued n |
| `dagitty::adjustmentSets(dag)` | `sp.dag(...).adjustment_sets("Test", "Hire")` | |
| `brm(..., family = cumulative())` | `sp.bayes_regress(..., model="ologit", cut_prior_var=1e4)` | StatsPAI's cut-point prior is on −cut1 and log(cut2 − cut1); the do-file writes the same prior with `logdensity()` |
| `brm(...)` default priors, samples from `set.seed(123)` | N(0, 10,000) priors; NumPy subsamples (`hrpa_data.draws`) | R's sampler cannot be reproduced in Python; the posteriors differ from the book's printed ones |

Not covered (no StatsPAI counterpart, listed in the notes on StatsPAI):
the Cox–Snell, Nagelkerke and Tjur pseudo-R² as StatsPAI output (computed
by hand instead); the Lipsitz and Pulkstenis–Robinson tests of ordinal
models; `AER::dispersiontest` (on StatsPAI's main branch, unreleased) and
`check_zeroinflation`; profile-likelihood confidence intervals (Wald
intervals are compared); the power of a correlation test (`wp.correlation`)
and of a logistic regression (`wp.logistic`); the Bayes-factor tests of
Chapter 12 (`ttestBF`, `correlationBF`, `contingencyTableBF`); the Bayesian
multinomial (`categorical()`), adjacent-category (`acat()`) and Cox models
of Chapter 14; the shared-frailty and stratified survival models fitted
with `frailtypack::frailtyPenal` (penalised-spline baseline, in neither
StatsPAI nor Stata). Also left out: `bayes_R2`, `loo`, the bridge-sampling
Bayes factor and posterior predictive draws of Chapter 13; the R-language
tutorial of Chapter 2 beyond its summary numbers; the `mctest` overall
collinearity diagnostics; the exercises; plots.

## Data

```python
from hrpa_data import read, draws
df = read("salespeople")
sample = draws("ugtests100")   # a NumPy subsample used by the Bayesian chapters
```

The book reads its data from `https://peopleanalytics-regression-book.org/data/`,
which is the `data/` folder of the second edition's source repository,
[keithmcnulty/regression-handbook-2nd-edition](https://github.com/keithmcnulty/regression-handbook-2nd-edition).
[`hrpa_data.py`](hrpa_data.py) downloads that folder, pinned to commit
`7c01bc8`, and reads each file as the book's R code does (`read.csv`;
`read.delim` for `Galton`). Total download: about 1.3 MB. The same data sets
are also in the CRAN package
[peopleanalyticsdata](https://cran.r-project.org/package=peopleanalyticsdata) (MIT).

| Data set | Chapters (source files) that read it | Rows × cols |
|---|---|---|
| `Galton` | linear_regression | 898 × 6 |
| `salespeople` | basic_r, primer_stats, binomial_logistic_regression, bayesian_inference, other_bayesian_regression | 351 × 4 |
| `ugtests` | basic_r, linear_regression, bayesian_inference, bayesian_linear_regression | 975 × 4 |
| `charity_donation` | primer_stats, binomial_logistic_regression | 354 × 8 |
| `sociological_data` | linear_regression | 2,618 × 9 |
| `health_insurance` | multinomial_regression, other_bayesian_regression | 1,453 × 6 |
| `managers` | ordinal_regression | 571 × 13 |
| `soccer` | ordinal_regression, other_bayesian_regression | 2,291 × 7 |
| `absenteeism` | poisson_nb, other_bayesian_regression | 865 × 4 |
| `complaints` | poisson_nb | 376 × 7 |
| `employee_survey` | hierarchical_data | 2,833 × 14 |
| `politics_survey` | hierarchical_data | 2,108 × 23 |
| `speed_dating` | hierarchical_data, other_bayesian_regression | 8,378 × 11 |
| `job_retention` | survival_analysis, other_bayesian_regression | 3,770 × 7 |
| `selection` | causal_inference | 70 × 5 |
| `employee_performance`, `graduates`, `learning`, `promotion`, `recruiting` | further (exercises) | |
| `departure_dates`, `survey_responses` | in the folder; no chapter reads them | |

## Original code

[`original/`](original/), 22 files: the second edition's Quarto source, one
`.qmd` per chapter with the R and Python code of the examples in its chunks;
`_quarto-html.yml` gives the chapter order and `requirements.txt` the Python
packages. The repository has no licence file; the book's site licenses the
online version under CC BY-NC-SA 4.0.

## Gaps

- The book's Bayesian chapters use brms/Stan; Stata's `bayes:` prefix and
  StatsPAI use other samplers and priors, and R's `set.seed()` samples
  cannot be redrawn in Python, so those chapters are compared on NumPy
  subsamples, with matched priors, up to Monte Carlo error.
- `managers`, `complaints`, `charity_donation`, `sociological_data`,
  `employee_survey` and the data of the further-learning chapter are read
  only in exercises without code.
