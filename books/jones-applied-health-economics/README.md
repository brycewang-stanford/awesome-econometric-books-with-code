# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Health Economics" width="180" align="right">

Andrew M. Jones, Nigel Rice, Teresa Bago d'Uva and Silvia Balia, *Applied Health Economics*
(2nd ed., Routledge, 2012). <https://www.york.ac.uk/economics/hedg/software/>
The authors' Stata do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata: 151 of 168 results identical, 6 within 1e-2, 11 differ** (six of them are StatsPAI
problems, three are a mean prediction error that is zero by construction on both sides, two are
left uncomputed after a fit that does not converge; each one is explained below).** Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on
StatsPAI (in Chinese):
[`StatsPAI问题汇总-jones-applied-health-economics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-jones-applied-health-economics-done.md).

## Run it

```bash
pip install -r ../../requirements.txt
python ahe_data.py              # downloads the data once into ~/.cache/ahe-data
python ch09_panel_probit.py     # or open notebooks/ch09_panel_probit.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`do chNN.do` from that folder; they read the
same files from `~/.cache/ahe-data`, or from `$AHE_CACHE` when it is set). The book's helper
programs that the do-files call are written out in the do-files or as small `.ado` files in the
same folder (`ape_probit.ado` for `APE_probit.do`). Chapters 9 and 10 build their sample with
[`ahe_panel.py`](ahe_panel.py), the Python twin of [`stata/ah_panel_setup.do`](stata/ah_panel_setup.do).
Chapter 9 takes about ten minutes (four `sp.margins` calls on 64,000 observations).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [The dynamics of self-assessed health](ch02_health_dynamics.py) | [ipynb](notebooks/ch02_health_dynamics.ipynb) | [do](stata/ch02.do) | 12/12 ✅ |
| 3, 12 | [Health care costs: models and their evaluation](ch03_costs.py) | [ipynb](notebooks/ch03_costs.ipynb) | [do](stata/ch03.do) | 19 ✅ · 5 ⚠️ · 6 ❌ |
| 5 | [Health and lifestyles](ch05_health_lifestyles.py) | [ipynb](notebooks/ch05_health_lifestyles.ipynb) | [do](stata/ch05.do) | 35/35 ✅ |
| 6 | [Smoking and mortality: duration models](ch06_smoking_duration.py) | [ipynb](notebooks/ch06_smoking_duration.ipynb) | [do](stata/ch06.do) | 31/31 ✅ |
| 7 | [Health and retirement: discrete-time hazards](ch07_retirement.py) | [ipynb](notebooks/ch07_retirement.ipynb) | [do](stata/ch07.do) | 12/12 ✅ |
| 8 | [Health and wages: panel estimators](ch08_health_wages.py) | [ipynb](notebooks/ch08_health_wages.ipynb) | [do](stata/ch08.do) | 7 ✅ · 1 ⚠️ · 3 ❌ |
| 9 | [Static and dynamic panel probits](ch09_panel_probit.py) | [ipynb](notebooks/ch09_panel_probit.ipynb) | [do](stata/ch09.do) | 16 ✅ · 2 ❌ |
| 10 | [Non-response and attrition](ch10_attrition.py) | [ipynb](notebooks/ch10_attrition.ipynb) | [do](stata/ch10.do) | 19/19 ✅ |

Chapters 4 (SHARE anchoring vignettes) and 11 (ECHP count data) are not covered: their data are
not published with the code (see Gaps). Chapter 1 has no code.

What the differences are:

- ❌ `sec3_5_sqrtgamma`: **StatsPAI problem** — `sp.glm(family="gamma", link="sqrt")` diverges
  on these data (intercept 3e11, with an "IRLS did not converge" warning); Stata's
  `glm, link(power 0.5) f(gamma)` converges (`_cons` 61.70). Its Chapter 12 evaluation
  (`sec12_1_sqrtgamma`, `sec12_2_sqrtgamma`, ❌) is therefore not computed.
- ❌ `sec12_1_ols`, `sec12_1_poisson`, `sec12_1_logpoisson`: only the mean prediction error
  differs, and it is zero by construction (OLS with a constant, the Poisson score): 1e-12 to
  4e-6 in Stata, 1e-12 here. Every other statistic of these rows agrees to 1e-8.
- ⚠️ `sec12_1_loggamma`, `sec12_2_loggamma`, `sec12_1_lognormal`, `sec12_2_lognormal`,
  `sec12_2_nls`: Stata's `glm` and `nl` stop at their default convergence tolerance. With
  `ltolerance(1e-14) tolerance(1e-12)` Stata's `_cons` moves to `sp.glm`'s value (8.37466 for
  the gamma, 9.018719 for the Gaussian log GLM, which is also what Stata's `nl` gives); the test
  statistics computed from the predictions differ by up to 6e-4.
- ❌ `sec8_3_aux` (⚠️ `sec8_3_hausman_alt`): **StatsPAI problem** — coefficients agree, standard
  errors are up to 1.3% off: `sp.panel(method="re")` counts the deviation regressors, whose
  person means are zero, in the degrees of freedom of the between regression (σ_u 0.39478 vs
  Stata's 0.39353).
- ❌ `sec8_4_am`, `sec8_4_am_hausman`: **StatsPAI difference** — `sp.xthtaylor(method="amacurdy")`
  has Stata's variance components but coefficients up to 0.15% apart; not resolved.
- ❌ `sec9_2_clogit`, `sec9_2_clogit_bal`: **StatsPAI problem, fixed on StatsPAI's main branch** —
  `sp.clogit` 1.47.0 uses the likelihood of one choice per group, which is wrong when a person
  has several waves with a health limitation (widowed −0.633 vs Stata's −0.315). StatsPAI main
  gives Stata's numbers.

Decisions taken while porting:

- Chapter 3/12's cross-validation uses the book's 100 folds (`xtile idq = dupersid, nq(100)`),
  reproduced with Stata's `xtile` rule, so both sides fit the same training samples.
- The book's `dprobit` (obsolete) is replaced by `margins, dydx(*)` after the factor-variable
  version of each probit, as in the book's own comments.
- In the balanced panel `armed != 0 predicts failure perfectly`: Stata drops armed and its 20
  observations, and the Python side does the same before fitting.
- Results are named `sec<chapter>_<section>_…`; Chapter 12's evaluation of each cost model is
  `sec12_1_<model>` (in sample) and `sec12_2_<model>` (cross-validated).

## Not covered

- Chapter 3/12: generalized gamma regressions (`gengam2`), extended estimating equations
  (`pglm`), the two-component gamma mixture (`fmm`); the evaluation of the square-root gamma GLM,
  which `sp.glm` does not fit.
- Chapter 5: the four-equation multivariate probit (`mvprobit`) and its APEs; the `icd9` coding
  of causes of death.
- Chapter 6: parametric lifespan models (need delayed entry, which `sp.survreg` lacks) and the
  Gompertz model.
- Chapter 7: `xtcloglog, re`, `pgmhaz8` and `hshaz`.
- Chapters 9–10: the random-effects probits (`xtprobit`, nine in Chapter 9, six variable-addition
  tests in Chapter 10). `sp.panel_probit` exists, but one 24-point fit on the balanced panel took
  more than an hour without finishing (Stata: a few minutes); it takes no formula, so `margins, predict(pu0)` on the factor-variable models
  cannot be done. Their Stata commands stay in the do-files, commented out.
- Graphs (Kaplan–Meier plots, histograms, `stcurve`), `describe` and `codebook`.

## Data

```bash
pip install -r ../../requirements.txt
python ahe_data.py      # downloads the data once into ~/.cache/ahe-data
```

```python
from ahe_data import read
df = read("ch2")
```

The Health, Econometrics and Data Group (HEDG) at the University of York publishes the book's
do-files and the subsets of the British Household Panel Survey (BHPS) and the Health and
Lifestyle Survey (HALS) that it uses, at <https://www.york.ac.uk/economics/hedg/software/>.
[`ahe_data.py`](ahe_data.py) downloads the six data sets (23 MB). `read("ch2")` reads
`AHE_2ed_Ch_2.dta`. Stata value labels are not applied unless `read(name, labels=True)`.

| Data set | Chapters | Topic | Rows × columns |
|---|---|---|---|
| `ch2` | 2, 9, 10 | BHPS: dynamics of health, non-response and attrition | 82,112 × 69 |
| `ch3` | 3, 12 | health care costs, cost regressions | 3,064 × 33 |
| `ch5` | 5 | HALS: health and lifestyles | 3,655 × 56 |
| `ch6` | 6 | HALS: smoking and mortality | 4,694 × 43 |
| `ch7` | 7 | BHPS: health and retirement | 9,913 × 258 |
| `ch8` | 8 | BHPS: health and wages | 8,125 × 230 |

## Original code

[`original/`](original/): the 17 Stata do-files of the second edition — one per chapter
(`AHE_2ed_Ch_2.do` … `AHE_2ed_Ch_11.do`; `AHE_2ed_Ch_3&12.do` covers Chapters 3 and 12) and the
helper programs they call (`gop do file.do`, `hopit do file.do`, `APE_probit.do`,
`APE_mvprobit.do`, `hausman_alt.do`, `lcnb_pan do file.do`, `lchurdle_pan do file.do`).

## Gaps

- Chapter 4 (reporting heterogeneity, anchoring vignettes) uses SHARE data
  (`AHE_2ed_Ch_4a/b/c.dta`) and Chapter 11 (count data) uses the European Community Household
  Panel for Portugal (`AHE_2ed_Ch_11.dta`). Neither is published with the code: SHARE and the ECHP
  are released only to registered users.
