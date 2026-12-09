# Arel-Bundock, *Model to Meaning* — in StatsPAI

<img src="cover.jpg" alt="Cover of Model to Meaning" width="180" align="right">

Vincent Arel-Bundock, *Model to Meaning: How to Interpret Statistical Models
in R and Python* (CRC Press, 2026); free online at
<https://marginaleffects.com/>. The book shows how to turn a fitted model
into quantities people care about (predictions, counterfactual
comparisons, slopes, tests of them) with the author's `marginaleffects`
package. Its examples are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI)'s
`sp.predictions`, `sp.comparisons`, `sp.slopes`, `sp.hypotheses` and their
`avg_` versions, and every number is checked against Stata 18's `margins`,
`lincom` and `nlcom`.

**Parity with Stata (StatsPAI 1.48.0): 124 of 132 results identical, 1 close (⚠️), 7 differ
(❌).** Six of the ❌ are StatsPAI problems (wrong numbers or an error in
`sp.comparisons` on a one-row grid, after `sp.oprobit` and after
`sp.melogit`); one is Stata's: its `melogit` cannot declare convergence on
the Chapter 12 model. Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python m2m_data.py            # downloads the book's data once
python ch05_predictions.py    # or open notebooks/ch05_predictions.ipynb
```

**Where the data come from.** The book loads its data with
`marginaleffects::get_dataset()`, which reads Parquet files from
<https://marginaleffects.com/data/>. The same files, each with a CSV copy,
are in the `website/data/` folder of the `vincentarelbundock/marginaleffects`
repository. [`m2m_data.py`](m2m_data.py) downloads the CSV copies from a
fixed commit into `~/.cache/m2m-data` (or `$M2M_CACHE`) and restores the
factor levels the CSV files lose:

- `https://github.com/vincentarelbundock/marginaleffects/raw/9f1e266e1138014c7c5ea2e66e47b2b1e67a9905/website/data/<name>.csv`
  for `thornton`, `affairs`, `lottery`, `factorial_01`, `interaction_01` to
  `interaction_04`, `polynomial_01`, `polynomial_02`, `ces_survey`,
  `ces_demographics`, `airbnb`, `military`;
- `https://github.com/vincentarelbundock/Rdatasets/raw/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/palmerpenguins/penguins.csv`
  (Chapter 6).

Everything is public; nothing has to be downloaded by hand. The two
simulations (Chapter 7's million logistic draws, Chapter 14's 100
observations) draw with R's random number generator, which NumPy cannot
reproduce: `m2m_data.py` draws the same processes once with NumPy, and
`python m2m_data.py` writes them to `~/.cache/m2m-data/csv/`, where the
do-files in [`stata/`](stata/) read them. Their numbers are close to the
book's, not equal; all other numbers are the book's. The book's R scripts
and the Python code printed in the online edition are kept unchanged in
[`original/`](original/).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [Hypothesis and equivalence tests](ch04_hypothesis.py) | [ipynb](notebooks/ch04_hypothesis.ipynb) | [do](stata/ch04.do) | 8/8 ✅ |
| 5 | [Predictions](ch05_predictions.py) | [ipynb](notebooks/ch05_predictions.ipynb) | [do](stata/ch05.do) | 23/23 ✅ |
| 6 | [Counterfactual comparisons](ch06_comparisons.py) | [ipynb](notebooks/ch06_comparisons.ipynb) | [do](stata/ch06.do) | 23 ✅ · 4 ❌ |
| 7 | [Slopes](ch07_slopes.py) | [ipynb](notebooks/ch07_slopes.ipynb) | [do](stata/ch07.do) | 11/11 ✅ |
| 8 | [Causal inference with G-computation](ch08_gcomputation.py) | [ipynb](notebooks/ch08_gcomputation.ipynb) | [do](stata/ch08.do) | 8/8 ✅ |
| 9 | [Experiments](ch09_experiments.py) | [ipynb](notebooks/ch09_experiments.ipynb) | [do](stata/ch09.do) | 10/10 ✅ |
| 10 | [Interactions and polynomials](ch10_interactions.py) | [ipynb](notebooks/ch10_interactions.ipynb) | [do](stata/ch10.do) | 27/27 ✅ |
| 11 | [Categorical and ordinal outcomes](ch11_categorical.py) | [ipynb](notebooks/ch11_categorical.ipynb) | [do](stata/ch11.do) | 6 ✅ · 1 ❌ |
| 12 | [Multilevel regression with poststratification](ch12_mrp.py) | [ipynb](notebooks/ch12_mrp.ipynb) | [do](stata/ch12.do) | 1 ⚠️ · 2 ❌ |
| 14 | [Uncertainty](ch14_uncertainty.py) | [ipynb](notebooks/ch14_uncertainty.ipynb) | [do](stata/ch14.do) | 8/8 ✅ |

Chapters 1–3 estimate nothing (loading the Titanic data, `datagrid()`
demonstrations on R random draws); Chapter 13 (machine learning) is not
covered. Examples are named after the book's sections (`sec6_2_1_3_iqr` is
section 6.2.1.3).

## R / Stata → StatsPAI

| Book (R `marginaleffects`) | StatsPAI | Stata reference |
|---|---|---|
| `predictions(mod, newdata = datagrid(...))` | `sp.predictions(mod, newdata=grid)` (grid built with pandas) | `margins, at(...)` |
| `avg_predictions(mod, by = "x")`, `variables = "x"` | `sp.avg_predictions(mod, by="x")`, `variables="x"` | `margins, over(x)`, `margins x` |
| `comparisons()`, `avg_comparisons(mod, variables = "x")` | `sp.comparisons`, `sp.avg_comparisons(mod, "x")` | `margins, dydx(x)` (factor), two `at()` profiles (numeric) |
| `comparison = "ratio"`, `"lnor"` | `comparison="ratio"`, `"lnoravg"` | `margins ..., post` then `nlcom` |
| `variables = list(x = 5)`, `c(0, 3)`, `"sd"`, `"iqr"`, `"minmax"` | `variables={"x": 5}`, `(0, 3)`, `"sd"`, `"iqr"`, `"minmax"` | `at(x = generate(x)) at(x = generate(x + 5))`, `lincom` |
| `slopes()`, `avg_slopes(mod, variables = "x")` | `sp.slopes`, `sp.avg_slopes(mod, "x")` | `margins, dydx(x)` |
| `hypotheses(mod, "b3 - b1 = 0")`, `hypothesis = ...` | `sp.hypotheses(mod_or_table, "b3 - b1 = 0")` | `lincom`, `nlcom` after `margins ..., post` |
| `multcomp = "holm"` | `sp.adjust_pvalues(p, method="holm")` | `test ..., mtest(holm)` |
| `vcov = ~village`, `"HC0"`, `"HC2"` | `cluster="village"`, `robust="hc0"`, `"hc2"` | `vce(cluster village)`, the HC0 sandwich in Mata, `vce(hc2)` |
| `MASS::polr(..., method = "probit")` | `sp.oprobit` | `oprobit`, `margins, predict(outcome(#k))` |
| `glmmTMB(... + (1 + gender \| state), family = binomial)` | `sp.melogit(..., x_random=["woman"], tol=1e-12, maxiter=5000)` | `melogit ... \|\| state: woman, covariance(unstructured) intmethod(laplace)` |

## What the differences are

- ❌ `sec6_2_1_3_sd`, `sec6_2_1_3_iqr`, `sec6_2_1_3_minmax`:
  `sp.comparisons` takes the standard deviation, quartiles and range of
  `newdata` (the book's one-row grid), not of the estimation sample as
  `marginaleffects` does: NaN, or 0 with standard error 0.
- ❌ `sec6_2_1_2_agecat`: `sp.comparisons(mod, "agecat", newdata=grid)`
  raises `ValueError` when the grid holds one level of the factor.
- ❌ `sec11_2_years5`: after `sp.oprobit`, `variables={"yearsmarried": 5}`
  is ignored; the +1 contrast is returned.
- ❌ `sec12_2_pred_fixed`: after `sp.melogit`, `sp.predictions` returns the
  linear predictor labelled as a probability.
- ❌ `sec12_2_melogit`: not a StatsPAI problem. `sp.melogit` reproduces
  the book's `glmmTMB` estimates and standard errors; Stata's `melogit`
  reaches the same maximum only from starting values and cannot declare
  convergence (the two state effects are almost perfectly correlated), and
  its standard errors, from a singular Hessian, are up to 1.3% smaller.
- ⚠️ `sec12_2_pred`: the predicted probabilities with the state effects
  differ in the fourth decimal, because the near-singular variance
  components differ slightly.

The book's text gives 35.3% for California and 37.2% for Alabama in
Section 12.2; StatsPAI and Stata both give 37.2% for California and 35.3%
for Alabama. The book does not print that output; its text probably swaps
the two states.

## Not covered

- `vcov = "HC3"` after a logit (neither `sp.logit` nor Stata's `logit` has
  it).
- `inferences()`: bootstrap, simulation-based and conformal intervals.
  Chapter 14 runs `sp.bootstrap`, a simulation and a split conformal
  interval in Python only (random draws differ by program); CV+ conformal
  intervals and conformal prediction sets have no StatsPAI counterpart.
- Equivalence tests (`equivalence =`); the `hypothesis = ~ ...` formulas
  (written out as `"b2 - b1 = 0"` etc.); `cross = TRUE` and
  `comparison = "lift"` (computed from predictions with `sp.hypotheses`);
  specific and sequential contrasts of a factor's levels.
- Chapter 12: `avg_comparisons()` after the mixed model (StatsPAI returns
  link-scale numbers), the Bayesian model with `brms` and the
  poststratification of its draws (12.3–12.4).
- Chapter 13: machine-learning models (`tidymodels`, `mlr3`, `xgboost`).
- Pictures (`plot_predictions`, `plot_comparisons`, `plot_slopes`) are drawn
  with matplotlib where they help; they are not compared.
