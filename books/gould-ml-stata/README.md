# Pitblado, Poi and Gould, *Maximum Likelihood Estimation with Stata* — in StatsPAI

<img src="cover.jpg" alt="Cover of Maximum Likelihood Estimation with Stata" width="180" align="right">

Jeffrey Pitblado, Brian Poi and William Gould, *Maximum Likelihood Estimation with Stata*
(5th ed., Stata Press, 2024). <https://www.stata-press.com/books/maximum-likelihood-estimation-stata/>

The book teaches how to write likelihood evaluators for Stata's `ml`. Its
evaluators define a set of models (normal regression, probit, logit,
Weibull, Cox, random-effects regression, SUR, bivariate Poisson); each
model is refitted here with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked,
one number at a time, against the book's own evaluators run in Stata 18
(and, in the do-files, against Stata's built-in command for the model).

**Parity with Stata (StatsPAI 1.48.0): 29 of 30 results identical, 1 within 1e-2, none differ.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python ml5_data.py                 # downloads the data once
python ch15_other_examples.py      # or open notebooks/ch15_other_examples.ipynb
```

The Stata reference run (`cd stata && stata-mp -b do ch02.do`, ...) adds
the book's ado-files in [`original/`](original/) to the ado-path and reads
the same cached `.dta` files.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Introduction to `ml`: normal, probit, Weibull, heteroskedastic normal](ch02_introduction_to_ml.py) | [ipynb](notebooks/ch02_introduction_to_ml.ipynb) | [do](stata/ch02.do) | 9/10 ✅ · 1 ⚠️ |
| 4–6 | [Methods lf, lf0–lf2, d0–d2: logit, robust, cluster-robust and OPG variances](ch05_methods.py) | [ipynb](notebooks/ch05_methods.ipynb) | [do](stata/ch05.do) | 8/8 ✅ |
| 11 | [Mata evaluators: bivariate Poisson](ch11_mata_evaluators.py) | [ipynb](notebooks/ch11_mata_evaluators.ipynb) | [do](stata/ch11.do) | 4/4 ✅ |
| 15 | [Other examples: Cox, random-effects regression (also heteroskedastic), SUR](ch15_other_examples.py) | [ipynb](notebooks/ch15_other_examples.ipynb) | [do](stata/ch15.do) | 8/8 ✅ |

The book prints its examples in the text and ships no chapter do-files, so
the examples are rebuilt from the evaluators and the data the book ships.
Example ids run in order within each chapter (`ex2_1`, `ex2_2`, ...); they
are not the book's numbers. The choices this port made where the files do
not say: the robust and cluster-robust fits of Chapters 4–6 (clusters:
`rep78`), the regressors of the two `donuts` equations in Chapter 11 (all
five), and the variables of the last chapter (Greene's airline cost
function; all five Grunfeld firms), and the regressor of the ln σₑ
equation of `myrereghet_d0` (`lnQ`).

How the comparisons are set up:

- `ml` reports the ML variance σ̂² = RSS/N; `sp.glm(family="gaussian",
  scale=RSS/N)` gives the same standard errors, and `sp.regress` the OLS
  ones (`regress`, also compared).
- The Weibull evaluator is the accelerated-failure-time form;
  `sp.survreg(dist="weibull")` reports the same β and log σ = −ln p.
- The do-files check that every method (lf, lf0–lf2, d0–d2) of each
  evaluator reaches the same maximum, to 1e-6, and that the Mata evaluator
  `mynormal_m` gives the normal regression of Chapter 2.
- `mysureg`'s standard errors are the observed information of the full
  likelihood and differ from the GLS variance of `sureg, isure` (by up to
  21%); its coefficients and Σ equal those of `sureg, isure`, which is
  what `sp.sureg(method="iterative")` is compared with.
- A user-written likelihood, the book's subject, is `sp.mle` (StatsPAI
  1.48.0, the counterpart of `ml model lf`/`d0` and `mlexp`): the book's
  normal, heteroskedastic normal, bivariate Poisson and heteroskedastic
  random-effects likelihoods are written in Python and maximised by it,
  with OIM, robust and (for the probit, `sp.probit(robust="opg")`) OPG
  standard errors. Stata's `hetregress` (ln σ² = 2 ln σ) is compared with
  `sp.hetregress(method="ml")`.

Not covered: the nonlinear model of `mynonlin_lf` (its data are not
among the book's files), the chapters on how `ml` works (debugging,
initial values, interactive maximisation, writing ado-files), the "bad"
evaluators that exist to show errors, and the survey-data chapter (no
survey data set among the book's files). Five of the book's d1/d2
evaluators (`mylogit_d2`, `myprobit_d1`, `mynormal_d1`, `mynormal_d2`,
`myweibull_d2`) stop with "varlist required" in Stata 18: they declare
score variables that `ml` does not pass to these methods.

## What the differences are

- `ex2_6_hetnormal` (⚠️, standard errors to 1.0e-4): the heteroskedastic
  normal model with ln σ = γ·price + γ₀. The estimates agree to 2e-8; the
  Hessian is a numerical difference on both sides (of the scores in
  `sp.mle`, of the log likelihood in `ml`'s method lf), and the standard
  error of the ln σ constant is 0.198954 against 0.198967. Without the
  scores (`gradient=`), `sp.mle` stops short of the maximum here (log
  likelihood −195.13918 against −195.13887; `price` is in the thousands
  and γ of order 1e-5) and still reports convergence.

## Data

```bash
pip install -r ../../requirements.txt
python ml5_data.py      # downloads the data once into ~/.cache/ml5-data
```

```python
from ml5_data import read
df = read("donuts")
```

Stata Press publishes the book's files as one zip file on the support page,
<https://www.stata-press.com/data/ml5.html> (`ml5.zip`, the same files as `net get ml5_data`).
[`ml5_data.py`](ml5_data.py) downloads it and keeps the three data sets, and adds Stata's
`auto` and `cancer` from <https://www.stata-press.com/data/r18/> (the `sysuse`/`webuse` data the
examples use), so that Python and Stata read the same files. Numeric columns are returned as
float64; Stata value labels are not applied unless `read(name, labels=True)`.

| Data set | Rows × columns |
|---|---|
| `donuts` | 1,753 × 7 |
| `tablef7-1` | 90 × 9 |
| `tablef13-1wide` | 20 × 16 |
| `auto` (Stata) | 74 × 12 |
| `cancer` (Stata) | 48 × 8 |

## Original code

[`original/`](original/): 86 files from `ml5.zip` — 76 ado-files (the likelihood evaluators
`mynormal*`, `myprobit*`, `myweibull*`, `mycox*`, `myrereg*`, `mysureg*`, ... and the estimation
commands built from them), 8 help files and 2 do-files.

## Gaps

Most of the book's examples use the data sets that ship with Stata (`sysuse`, `webuse`), named
only in the book's text. `ml5_data.py` downloads the two the port uses, `auto` and `cancer`,
from <https://www.stata-press.com/data/r18/>.
