# Rabe-Hesketh & Skrondal, *Multilevel and Longitudinal Modeling Using Stata* (4th edition) — in StatsPAI

<img src="cover-vol2.jpg" alt="Cover of Multilevel and Longitudinal Modeling Using Stata, Volume II" width="140" align="right">
<img src="cover.jpg" alt="Cover of Multilevel and Longitudinal Modeling Using Stata, Volume I" width="140" align="right">

Sophia Rabe-Hesketh and Anders Skrondal, *Multilevel and Longitudinal
Modeling Using Stata*, 4th edition, two volumes (Stata Press, 2022).

- Volume I covers continuous responses: variance components, random-intercept and random-coefficient models, fixed versus random effects, marginal models, growth curves, and higher-level and crossed random effects.
- Volume II covers categorical responses, counts and survival.

Here the book is worked through with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI), chapter by
chapter, and every number is checked against Stata 18.

**Parity with Stata: 240 of 267 results identical, 19 within 1e-2, 8 differ (each one explained in the report).** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

Where the 27 differences come from:

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| StatsPAI's `nAGQ` is Stata's `intmethod(mcaghermite)`; the book uses the default `mvaghermite`. Against `mcaghermite` StatsPAI's log likelihood is slightly higher, because Stata keeps the adaptive nodes fixed within each Newton step | 11 ⚠️ · 2 ❌ | 10.6–10.9, 11.6 |
| Flat likelihoods: the log likelihoods agree, the estimates differ in the 4th–5th digit (Laplace fit, crossed and three-level variance components, a near-zero logit coefficient) | 6 ⚠️ | 8.13, 9.3, 9.7, 10.5, 10.10 |
| The ordinal random-coefficient model (Laplace): same log likelihood, a non-concave surface near the optimum | 1 ❌ | 11.7 |
| StatsPAI problem: `sp.mecloglog`'s Hessian is not positive definite at the optimum, so its standard errors fall back to the conditional information (the estimates and log likelihood agree) | 2 ❌ | 14.7 |
| StatsPAI problem: `sp.lrtest(..., boundary=False)` against a model without random effects counts 2 degrees of freedom, Stata 1 (same statistic) | 1 ❌ | 2.6 |
| Quasi-separation in `mlogit` (no job changes in year 1) | 1 ⚠️ · 1 ❌ | 14.2 |
| N by convention: `xtreg, be` reports the births, StatsPAI the mothers (estimates identical) | 1 ❌ | 3.7 |
| A numerical-Hessian SE of a variance (1.8e-4) | 1 ⚠️ | 13.5 |

## Run it

```bash
pip install statspai jupytext
python rh_data.py                        # downloads the 25 data sets once
python ch03_random_intercept_covariates.py   # or open notebooks/ch03_random_intercept_covariates.ipynb
```

**Where the examples come from.** Stata Press publishes the authors'
do-files for all 16 chapters, kept unchanged in [`original/`](original/)
(`python tools/fetch_original.py rabe-hesketh-skrondal-multilevel`). The
reference runs in [`stata/`](stata/) follow them command by command and
export the numbers. Departures from the book's commands, each stated at
the top of the chapter script:

- Random-coefficient `meologit` / `mepoisson` models use `intmethod(laplace)` on both sides. The ordinal one starts from the random-intercept estimates with `difficult`; without them Stata stalls in a non-concave region.
- `mecloglog` (14.7) is fitted with a constant in place of the first interval dummy, because `sp.mecloglog` always adds one.
- StatsPAI's `nAGQ` is Stata's mode-curvature rule, `intmethod(mcaghermite)`; the book's `melogit` / `meologit` use the default `mvaghermite`. The random-intercept fits of 10.6 and 11.6 are compared with both.
- With `dfmethod(kroger)` the coefficients are compared with Stata's unadjusted `e(V)`, and the Kenward–Roger degrees of freedom (and, in Chapter 9, the adjusted standard errors in `e(V_df)`) separately.

**Where the data come from.** [`rh_data.py`](rh_data.py) downloads the
data sets from <https://www.stata-press.com/data/mlmus4/>, checks the
SHA-256 of each file and caches them in `~/.cache/mlmus4` (or
`$MLMUS4_CACHE`). The reference runs read the same cache.

[`rhfit.py`](rhfit.py) puts the StatsPAI results in the order of the Stata
exports (`fx` for coefficients, `vc` / `mevar` for variance components,
`scalars` for tests and log likelihoods).

| Stata | StatsPAI |
|---|---|
| `mixed y x \|\| g:, mle` / `reml` | `sp.mixed(df, "y", ["x"], "g", method="ml")` / `method="reml"` |
| `mixed y x \|\| g: z, cov(un)` | `sp.mixed(..., x_random=["z"])` |
| `mixed y \|\| school: \|\| class:` | `sp.mixed(df, "y", [], ["school", "class_id"])` |
| `mixed ... \|\| school: \|\| id: t, cov(un)` | `sp.mixed(..., ["school", "id"], x_random={"id": ["t"]}, cov_type={"id": "unstructured"})` |
| `mixed y \|\| _all: R.a \|\| b:` (crossed) | `sp.mixed(df, "y", [], ["a", "b"], crossed=True)` |
| `mixed ..., residuals(ar 1, t(year))` / `exchangeable` / `unstructured` | `sp.mixed(..., residuals="ar1", residuals_time="year")` |
| `mixed ..., mle vce(robust)` / `reml dfmethod(kroger)` | `sp.mixed(..., method="ml", vce="robust")` / `method="reml", dfmethod="kroger"` |
| `xtreg y x, mle` / `re` / `fe` / `be` | `sp.panel(df, "y ~ x", entity=, time=, method="mle"/"re"/"fe"/"be")` |
| `xtreg y x, mle vce(robust)` | `sp.panel(..., method="mle", robust="robust")` |
| `hausman fe re` | `sp.hausman(fe, re)` |
| `xthtaylor`, `xtivreg`, `xtabond` | `sp.xthtaylor`, `sp.xtivreg`, `sp.xtabond` |
| `xtgee ..., vce(robust)` | `sp.gee(..., dof_correction=False, ssc="stata")` |
| `xtlogit ..., intpoints(30)` | `sp.panel_logit(..., method="re", n_quadrature=30)` |
| `xtpcse` | `sp.xtpcse` |
| `melogit` / `meologit` / `mepoisson` / `menbreg` | `sp.melogit` / `sp.meologit` / `sp.mepoisson` / `sp.menbreg` (`nAGQ=` = `intpoints()`) |
| `mecloglog` / `meoprobit` | `sp.mecloglog` / `sp.meoprobit` |
| `estat icc`, `lrtest` | `sp.icc`, `sp.lrtest` |
| `clogit`, `mlogit`, `ologit`, `cloglog` | `sp.clogit`, `sp.mlogit`, `sp.ologit`, `sp.cloglog` |
| `xtpoisson, fe` | `sp.poisson("y ~ x + C(id)")` (the book's `poisson ... i.id`; `sp.fepois(vcov="iid")` inflates the SEs) |
| `stcox`, `streg, dist(lognormal)`, `stcox, shared()` | `sp.cox(..., ties="breslow")`, `sp.survreg(dist="lognormal")`, `sp.cox_frailty` |
| `streg ..., dist(lognormal) shared(subj) frailty(gamma)` | `sp.survreg(..., dist="lognormal", frailty="gamma", shared="subj")` |

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Review of linear regression](ch01_linear_regression.py) | [ipynb](notebooks/ch01_linear_regression.ipynb) | [do](stata/ch01.do) | 27/27 ✅ |
| 2 | [Variance-components models](ch02_variance_components.py) | [ipynb](notebooks/ch02_variance_components.ipynb) | [do](stata/ch02.do) | 20 ✅ · 1 ❌ |
| 3 | [Random-intercept models with covariates](ch03_random_intercept_covariates.py) | [ipynb](notebooks/ch03_random_intercept_covariates.ipynb) | [do](stata/ch03.do) | 23 ✅ · 1 ❌ |
| 4 | [Random-coefficient models](ch04_random_coefficient.py) | [ipynb](notebooks/ch04_random_coefficient.ipynb) | [do](stata/ch04.do) | 16/16 ✅ |
| 5 | [Subject-specific effects and dynamic models](ch05_subject_specific_effects.py) | [ipynb](notebooks/ch05_subject_specific_effects.ipynb) | [do](stata/ch05.do) | 21/21 ✅ |
| 6 | [Marginal models](ch06_marginal_models.py) | [ipynb](notebooks/ch06_marginal_models.ipynb) | [do](stata/ch06.do) | 25/25 ✅ |
| 7 | [Growth-curve models](ch07_growth_curves.py) | [ipynb](notebooks/ch07_growth_curves.ipynb) | [do](stata/ch07.do) | 16/16 ✅ |
| 8 | [Higher-level models with nested random effects](ch08_three_level.py) | [ipynb](notebooks/ch08_three_level.ipynb) | [do](stata/ch08.do) | 17 ✅ · 1 ⚠️ |
| 9 | [Crossed random effects](ch09_crossed.py) | [ipynb](notebooks/ch09_crossed.ipynb) | [do](stata/ch09.do) | 9 ✅ · 2 ⚠️ |
| 10 | [Dichotomous or binary responses](ch10_binary_responses.py) | [ipynb](notebooks/ch10_binary_responses.ipynb) | [do](stata/ch10.do) | 11 ✅ · 9 ⚠️ |
| 11 | [Ordinal responses](ch11_ordinal_responses.py) | [ipynb](notebooks/ch11_ordinal_responses.ipynb) | [do](stata/ch11.do) | 12 ✅ · 5 ⚠️ · 3 ❌ |
| 12 | [Nominal responses and discrete choice](ch12_nominal_responses.py) | [ipynb](notebooks/ch12_nominal_responses.ipynb) | [do](stata/ch12.do) | 8/8 ✅ |
| 13 | [Counts](ch13_counts.py) | [ipynb](notebooks/ch13_counts.ipynb) | [do](stata/ch13.do) | 16 ✅ · 1 ⚠️ |
| 14 | [Discrete-time survival](ch14_discrete_time_survival.py) | [ipynb](notebooks/ch14_discrete_time_survival.ipynb) | [do](stata/ch14.do) | 6 ✅ · 1 ⚠️ · 3 ❌ |
| 15 | [Continuous-time survival](ch15_continuous_time_survival.py) | [ipynb](notebooks/ch15_continuous_time_survival.ipynb) | [do](stata/ch15.do) | 13/13 ✅ |
| 16 | Higher-level and crossed models for categorical responses | — | — | not ported |

What is not reproduced, and why:

- **Chapter 16 (higher-level and crossed random-effects GLMMs):** not yet ported. `sp.meglm` fits nested levels by the Laplace approximation only (the book uses 15-point quadrature), and crossed random effects in a logit model (16.8) have no StatsPAI counterpart.
- **Residual structures and robust standard errors that `sp.mixed` lacks:** the `ma 1`, `banded` and `toeplitz` residual structures (6.3), and robust standard errors together with a residual structure (6.6, 7.5.1). The model comparison table of 6.5 is not ported.
- **Gender-specific random-effect covariance matrices** (7.5.2), which `sp.mixed` cannot specify; **the reading growth curves** (7.7), not yet ported.
- **Adaptive quadrature with random slopes** (11.7, 13.6): StatsPAI 1.48.0 can fit it, but those fits are compared with the Laplace approximation only, not yet with quadrature. **`mepoisson, vce(robust)`**: `sp.mepoisson` has no sandwich estimator.
- **`gllamm` models** (10, 11.11–11.12, 13.11) and the **mixed logit** of 12.5–12.6 (`cmxtmixlogit`; `sp.mixlogit` uses its own simulation draws, so it could only be compared approximately).
- **Chapter 15:** `mestreg` (log-normal shared frailty and random coefficients, 15.10.2–15.10.3; `sp.survreg`'s shared frailty is gamma or inverse-Gaussian), `stintreg`, and the Cox and `mepoisson` models on split risk-set data.
- **The missing-data simulation** (5.9), **empirical Bayes predictions, predicted probabilities and graphs.**
