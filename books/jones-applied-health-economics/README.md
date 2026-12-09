# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Health Economics" width="180" align="right">

Andrew M. Jones, Nigel Rice, Teresa Bago d'Uva and Silvia Balia, *Applied Health Economics*
(2nd ed., Routledge, 2012). <https://www.york.ac.uk/economics/hedg/software/>
The authors' Stata do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata (StatsPAI 1.48.0): 176 of 209 results identical, 12 within 1e-2, 21 differ.**
Fifteen of the differences come from StatsPAI (the dynamic random-effects probits, a log-logistic
model with delayed entry, the Amemiya–MaCurdy estimator), three are a mean prediction error that is
zero by construction on both sides, two are a coefficient that neither program can identify, and one
is a set of partial effects left uncomputed after a fit that does not converge; each one is explained
below. Full report: [`parity/PARITY.md`](parity/PARITY.md).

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
Chapter 7 takes about twenty minutes (two `sp.mecloglog` fits with 12 quadrature points),
Chapters 9 and 10 close to an hour each (`sp.panel_probit` and `sp.margins` on 64,000
observations); the Stata runs of Chapters 9 and 10 take longer still.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [The dynamics of self-assessed health](ch02_health_dynamics.py) | [ipynb](notebooks/ch02_health_dynamics.ipynb) | [do](stata/ch02.do) | 12/12 ✅ |
| 3, 12 | [Health care costs: models and their evaluation](ch03_costs.py) | [ipynb](notebooks/ch03_costs.ipynb) | [do](stata/ch03.do) | 22 ✅ · 5 ⚠️ · 3 ❌ |
| 5 | [Health and lifestyles](ch05_health_lifestyles.py) | [ipynb](notebooks/ch05_health_lifestyles.ipynb) | [do](stata/ch05.do) | 35/35 ✅ |
| 6 | [Smoking and mortality: duration models](ch06_smoking_duration.py) | [ipynb](notebooks/ch06_smoking_duration.ipynb) | [do](stata/ch06.do) | 40 ✅ · 2 ❌ |
| 7 | [Health and retirement: discrete-time hazards](ch07_retirement.py) | [ipynb](notebooks/ch07_retirement.ipynb) | [do](stata/ch07.do) | 12 ✅ · 4 ⚠️ |
| 8 | [Health and wages: panel estimators](ch08_health_wages.py) | [ipynb](notebooks/ch08_health_wages.ipynb) | [do](stata/ch08.do) | 9 ✅ · 2 ❌ |
| 9 | [Static and dynamic panel probits](ch09_panel_probit.py) | [ipynb](notebooks/ch09_panel_probit.ipynb) | [do](stata/ch09.do) | 24 ✅ · 3 ⚠️ · 11 ❌ |
| 10 | [Non-response and attrition](ch10_attrition.py) | [ipynb](notebooks/ch10_attrition.ipynb) | [do](stata/ch10.do) | 22 ✅ · 3 ❌ |

Chapters 4 (SHARE anchoring vignettes) and 11 (ECHP count data) are not covered: their data are
not published with the code (see Gaps). Chapter 1 has no code.

What the differences are:

- ❌ `sec9_3_re_dyn`, `sec9_3_re_dyn_bal`, `sec9_3_re_wool`, `sec9_3_re_wool_bal` and their `_aux`
  rows, `sec9_3_re_wool_ape`; ❌ `sec10_2_ti_re_w`, `sec10_2_all_re_w`, `sec10_2_next_re_w`:
  **StatsPAI problem** — `sp.panel_probit` does not fit the dynamic random-effects probits (with the
  lagged health problem): Newton stops after 200 iterations with a warning, far from the maximum
  (log likelihood −14531.57 against Stata's −14391.14 on the unbalanced panel), and the standard
  error of the lag is NaN. So the partial effects of `sec9_3_re_wool_ape` and the three Wald tests
  of Chapter 10 cannot be computed. The static random-effects probits on the same panel agree with
  Stata.
- ❌ `sec6_8_life_llog`, `sec6_8_life_llog_aux`: **StatsPAI problem** — `sp.survreg(dist="loglogistic")`
  with delayed entry stops short of the maximum and reports convergence: its log likelihood is
  132 below its own likelihood at Stata's estimates, and `sick` runs off to −4.11 (Stata −0.096).
  The exponential, Weibull, log-normal and Gompertz lifespan models agree with Stata.
- ❌ `sec8_4_am`, `sec8_4_am_hausman`: **StatsPAI difference** — `sp.xthtaylor(method="amacurdy")`
  has Stata's variance components but coefficients 0.02% to 2% apart (15% on London, whose
  coefficient is near zero); not resolved.
- ❌ `sec9_2_clogit`, `sec9_2_clogit_bal`: `armed` is not identified in the conditional logit (the
  one person whose `armed` changes has no health limitation while in the armed forces), so each
  program stops at a different large negative value. Every other coefficient agrees to 1.2e-3,
  the standard errors to 2e-6.
- ❌ `sec12_1_ols`, `sec12_1_poisson`, `sec12_1_logpoisson`: only the mean prediction error
  differs, and it is zero by construction (OLS with a constant, the Poisson score): 1e-12 to
  4e-6 in Stata, 1e-12 here. Every other statistic of these rows agrees to 1e-8.
- ⚠️ `sec12_1_sqrtgamma`, `sec12_1_loggamma`, `sec12_2_loggamma`, `sec12_1_lognormal`,
  `sec12_2_lognormal`: Stata's `glm` stops at its default convergence tolerance. With
  `ltolerance(1e-14) tolerance(1e-12)` Stata moves to `sp.glm`'s values; the test statistics
  computed from the predictions differ by up to 6e-4.
- ⚠️ `sec7_5_xtcloglog`, `sec7_5_xtcloglog_cond` and their `_aux` rows: the quadrature rule.
  `xtcloglog, re` uses 12 mean-variance adaptive points, `sp.mecloglog(nAGQ=12)` 12 mode-curvature
  points; Stata's `mecloglog ..., intmethod(mcaghermite) intpoints(12)` gives StatsPAI's log
  likelihood to 1e-10. The coefficients differ by up to 1.5e-3 (on terms near zero).
- ⚠️ `sec9_2_re12`, `sec9_2_re12_aux`, `sec9_2_re12_ape`: with Stata's default 12 quadrature
  points, `xtprobit` and `sp.panel_probit` approximate the integral differently (log likelihood
  −17660.529 against −17660.553); differences up to 7e-4. With 24 points the static models agree.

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
  (`pglm`), the two-component gamma mixture (`fmm`): StatsPAI 1.48.0 has no generalized gamma
  regression, no EEE and no gamma components in `sp.fmm`.
- Chapter 5: the four-equation multivariate probit (`mvprobit`) and its APEs (StatsPAI 1.48.0 has
  only the two-equation `sp.biprobit`); the `icd9` coding of causes of death.
- Chapter 6: the Cox–Snell residual plots.
- Chapter 7: `pgmhaz8` and `hshaz` (discrete-time hazards with gamma and discrete-mixture
  heterogeneity: no StatsPAI counterpart).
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
