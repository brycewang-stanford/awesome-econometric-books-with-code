# Croissant, *Microeconometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Microeconometrics with R" width="180" align="right">

Yves Croissant,
[*Microeconometrics with R*](https://www.routledge.com/Microeconometrics-with-R/Croissant/p/book/9780367569921)
(Chapman & Hall/CRC, 2025). The book is written in Quarto. Its chapter
sources come from the author's repository
[`ycroissant/micsr_book`](https://github.com/ycroissant/micsr_book), pinned
at commit `7f112cc`, and are copied unchanged into
[`original/chapters/`](original/chapters/). They use `micsr`, `mlogit`,
`AER`, `countreg`, `survival`, `sandwich`, `rdrobust` and `sf`. Every
chunk that produces an estimate, a test or a number is redone here with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 291 of 295 results identical, 4
within 1e-2, none that differ.** Compared:

- OLS, constrained least squares and SUR; WLS and GLS; HC and cluster
  standard errors; Breusch–Pagan tests;
- maximum likelihood with four variance estimators, and Wald, LR, LM and
  conditional-moment tests;
- IV, GMM and 3SLS; within and first-difference estimators;
- RD (`rdrobust`, `rddensity`), DiD and matching;
- probit, logit and ordered logit; IV probit;
- tobit, heteroscedastic tobit, two-part and Heckman models; exogeneity
  tests of the control-function tobit;
- Poisson, negative binomial (NB1 and NB2), hurdle, zero-inflated and IV
  Poisson models;
- Kaplan–Meier, the log-rank test, AFT, Cox and frailty models, and
  interval regression;
- conditional and nested logit.

Full report: [`parity/PARITY.md`](parity/PARITY.md).

The four ⚠️, each explained in the report:

- **IV Poisson GMM (§12.4, two models).** `sp.ivpoisson` and
  `ivpoisson gmm, multiplicative` stop at points that differ by up to
  4e-4 (one-step) and 1.2e-3 (two-step). Rescaling the instruments does
  not move either result, and the cause is not found.
- **Hurdle model (§12.3).** In the zero part `workschl` is
  quasi-separated: its coefficient diverges, each program stops it at a
  different large value, and the other coefficients move by up to 9e-4.
- **Nested logit (§14.3).** The likelihood is flat in the dissimilarity
  parameter: `sp.nlogit` stops at λ = 0.461881 and Stata at 0.461892, so
  the Wald test of λ = 1 is 23.5736 against 23.5704.

## Run it

```bash
pip install statspai pyreadr jupytext
python mx_data.py                 # writes the datasets as .dta for Stata, and the simulated sample
python ch12_count.py              # or open notebooks/ch12_count.ipynb
```

**Where the data come from.** [`mx_data.py`](mx_data.py) downloads `.rda`
files into `~/.cache/micsr-data` (or `$MICSR_CACHE`) and reads them with
`pyreadr`. Each file comes from the author's GitHub repository of one of
four packages, at a fixed commit:

- [micsr](https://github.com/ycroissant/micsr)
- [micsr.data](https://github.com/ycroissant/micsr.data)
- [micsr.count](https://github.com/ycroissant/micsr.count)
- [necountries](https://github.com/ycroissant/necountries)

R is not needed. Factors keep R's level order, so R's reference category
is also the reference here. Run as a script, `mx_data.py` also:

- writes each dataset as a `.dta` file for the do-files in
  [`stata/`](stata/) (factors as R's integer codes, with value labels);
- draws §7.2's simulated IV sample once, with a fixed seed, into a CSV
  file.

Python and Stata read the same draws. The chapter scripts run without
Stata. The do-files also need `rdrobust` and `rddensity` from SSC, plus
the helpers in [`stata/`](stata/):

- `pterms`: exports coefficients in a chosen order;
- `epost`: posts a matrix as `e()`;
- `pcut`: exports ordered-logit cut points;
- `pnum`: exports named scalars.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Simple linear regression](ch01_simple_regression.py) | birth weight and smoking, adoptees' income, Paris rail/air traffic: moments, OLS by hand, `lm()` | [ipynb](notebooks/ch01_simple_regression.ipynb) | [do](stata/ch01.do) | 11/11 ✅ |
| 2 | [Properties of the simple estimator](ch02_simple_regression_properties.py) | standard errors, confidence intervals, t tests | [ipynb](notebooks/ch02_simple_regression_properties.ipynb) | [do](stata/ch02.do) | 13/13 ✅ |
| 3 | [Multiple regression](ch03_multiple_regression.py) | Solow growth model (Mankiw–Romer–Weil): confidence intervals, Wald/LR/score and F tests, Frisch–Waugh, system and constrained least squares | [ipynb](notebooks/ch03_multiple_regression.ipynb) | [do](stata/ch03.do) | 22/22 ✅ |
| 4 | [Interpretation of the coefficients](ch04_coefficients.py) | wine prices: units and logs, regions, interactions, Kuznets curve marginal effects | [ipynb](notebooks/ch04_coefficients.ipynb) | [do](stata/ch04.do) | 39/39 ✅ |
| 5 | [Maximum likelihood](ch05_maximum_likelihood.py) | Poisson and exponential ML, four variance estimators, Cobb–Douglas and Zellner–Revankar production functions, Wald/LR/LM/CM tests | [ipynb](notebooks/ch05_maximum_likelihood.ipynb) | [do](stata/ch05.do) | 18/18 ✅ |
| 6 | [Non-spherical disturbances](ch06_non_spherical.py) | Breusch–Pagan tests, HC and cluster standard errors, WLS, random effects (Wallace–Hussain, ML), SUR by GLS | [ipynb](notebooks/ch06_non_spherical.ipynb) | [do](stata/ch06.do) | 21/21 ✅ |
| 7 | [Endogeneity](ch07_endogeneity.py) | IV and ILS, slave trade and development (2SLS, GMM, diagnostics), watermelon 3SLS, twins fixed effects | [ipynb](notebooks/ch07_endogeneity.ipynb) | [do](stata/ch07.do) | 30/30 ✅ |
| 8 | [Treatment effects](ch08_treateff.py) | Afghan schools experiment, PACES IV, probation RD (`rdrobust`, `rddensity`), fuzzy RD, car thefts DiD, Napster, matching | [ipynb](notebooks/ch08_treateff.ipynb) | [do](stata/ch08.do) | 25/25 ✅ |
| 9 | [Spatial data](ch09_spatial.py) | Louisiana county growth, Solow model with restrictions | [ipynb](notebooks/ch09_spatial.ipynb) | [do](stata/ch09.do) | 6/6 ✅ |
| 10 | [Binomial models](ch10_binomial.py) | LPM, probit, logit; deviance; four variance estimators; conditional moment tests; IV probit (min χ², ML, two-step); ordered logit | [ipynb](notebooks/ch10_binomial.ipynb) | [do](stata/ch10.do) | 24/24 ✅ |
| 11 | [Censored and truncated models](ch11_tobit.py) | charitable giving (tobit, two-step, conditional moment tests), food and portfolio shares (heteroscedastic tobit), trade-protection control function and exogeneity tests, Heckman | [ipynb](notebooks/ch11_tobit.ipynb) | [do](stata/ch11.do) | 23/23 ✅ |
| 12 | [Count data](ch12_count.py) | nine Poisson fits and dispersion, quasi-Poisson, NB1/NB2, hurdle, ZIP/ZINB, IV Poisson (GMM) | [ipynb](notebooks/ch12_count.ipynb) | [do](stata/ch12.do) | 34 ✅ · 3 ⚠️ |
| 13 | [Duration models](ch13_duration.py) | Kaplan–Meier and log-rank, exponential/Weibull/log-normal/log-logistic AFT, Cox, gamma frailty, Kakadu interval regression | [ipynb](notebooks/ch13_duration.ipynb) | [do](stata/ch13.do) | 17/17 ✅ |
| 14 | [Random utility models](ch14_rum.py) | Toronto–Montreal mode choice (multinomial logit, surplus, value of time), telephone nested logit, Dutch railways willingness to pay | [ipynb](notebooks/ch14_rum.ipynb) | [do](stata/ch14.do) | 8 ✅ · 1 ⚠️ |

## How the numbers compare with the book's

The R functions and Stata sometimes make different choices, so the scripts
say which one they use. The main cases:

- **`poly(x, 2)`** (§6, §7) is replaced by the raw square. The fit, the
  other coefficients and the tests are unchanged.
- **Control-function tobit (§11.3).** The book corrects the standard
  errors for the first step; the second-step tobit is compared with its
  usual standard errors.
- **Hurdle model (§12.3).** `workschl` is quasi-separated (`workschl > 0`
  always makes a trip), so Stata's `cloglog` drops it unless `asis` is
  given. Both sides keep the same terms.
- **Simulations** use the shared draws described above, not R's.

Not covered:

- **Simulations** (Chapters 1, 2, 5, 7 and 11):
  - the sampling-distribution figures;
  - the Monte Carlo of §7.2;
  - the Vuong test example of §5.
- **No StatsPAI 1.48.0 counterpart:**
  - `cmtest` after the duration models and `cmtest(test = "reset")` after
    the probit (`sp.cmtest` takes probit and tobit fits, without a RESET
    form);
  - the heteroscedastic logit (§14.2);
  - the Weibull interval regression (§13.6; Stata has `stintreg`).
- **No Stata counterpart:** the SCLS trimmed estimator of §11.2
  (`sp.tobit(method="scls")` has it).
- **Another implementation would not give the same numbers:**
  - `MatchIt` and `tidysynth` (the Basque synthetic control, §8);
  - the mixed logit models (§14.4), whose results depend on the
    simulation draws.
- **No data in the book's packages:** the `recall` data of §13.5.
- **Other parts left out:**
  - geometry, maps and Moran tests (§9);
  - nine of the eighteen overview Poisson fits (§12.1), the log-normal
    mixing model and `escount` (non-integer counts);
  - the Vietnam-draft Wald arithmetic (§7.3.3);
  - graphs and tables.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `micsr::binomreg`, `ordreg` | `sp.probit`, `sp.logit`, `sp.ologit` | |
| `micsr::tobit1`, `AER::tobit` | `sp.tobit` | |
| `endogtest(model = "tobit")`, `waldtest()` | `sp.test` after `sp.tobit` | `endogtest` uses the expected information, `sp.test` and Stata `test` the observed one |
| heteroscedastic tobit (`crch`) | `sp.intreg(het=)` | the two-limit tobit is an interval regression with open bounds at 0 and 1 (Stata `intreg, het()`) |
| `glm(family = poisson / quasipoisson)`, `MASS::glm.nb` | `sp.poisson`, `sp.nbreg` | |
| `countreg::hurdle`, `zeroinfl` | `sp.cloglog` + `sp.hurdle`, `sp.zip_model`, `sp.zinb` | `sp.cloglog` does not drop a quasi-separated regressor |
| `micsr::expreg(method = "iv"/"gmm")` | `sp.ivpoisson(errors = "multiplicative")` | |
| `survival::survfit`, `survdiff` | `sp.kaplan_meier`, `sp.logrank_test` | identical to `sts test` |
| `survreg`, `coxph`, `weibreg(mixing = TRUE)` | `sp.survreg`, `sp.cox`, `sp.survreg(frailty = "gamma")` | |
| `mlogit` (conditional / multinomial) | `sp.clogit` on long data | constants and interactions with individual variables are built by hand |
| `mlogit(nests = )` | `sp.nlogit` | its N is the number of choice situations |
| `plm(model = "random", random.method = "walhus")` | `sp.panel(method="re", random_method="walhus")` | Stata has no Wallace–Hussain option: the do-file quasi-demeans the data by hand |
| `pglm(family = gaussian)` (ML random effects) | `sp.mixed(method="ml")` | identical to `xtreg, mle` |
| `micsr::cmtest()` after probit and tobit | `sp.cmtest` | Stata has no command: the do-files compute the tests in Mata ([`mx_cmtest.do`](stata/mx_cmtest.do)); identical (and to `micsr` to 1e-10) |
| `vcovCL(type = "HC0")` | `sp.regress(cluster = )` × (G−1)/G·(N−K)/(N−1) | no CR0 option |
