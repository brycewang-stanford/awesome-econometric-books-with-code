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

**Parity with Stata: 171 of 194 results identical, 15 within 1e-2, 8 differ (each one explained in the report).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-rabe-hesketh-skrondal-multilevel-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-rabe-hesketh-skrondal-multilevel-done.md).

## Run it

```bash
pip install statspai jupytext
python rh_data.py                        # downloads the 24 data sets used here once
python ch03_random_intercept_covariates.py   # or open notebooks/ch03_random_intercept_covariates.ipynb
```

**Where the examples come from.** Stata Press publishes the authors'
do-files for all 16 chapters, kept unchanged in [`original/`](original/)
(`python tools/fetch_original.py rabe-hesketh-skrondal-multilevel`). The
reference runs in [`stata/`](stata/) follow them command by command and
export the numbers. Departures from the book's commands, each stated at
the top of the chapter script, are of four kinds:

- `vce(robust)` after `mixed` and `xtreg, mle` is dropped on both sides, because StatsPAI has no sandwich estimator for them.
- `dfmethod(kroger)` is dropped.
- Random-coefficient `meologit` / `mepoisson` models use `intmethod(laplace)` on both sides. The ordinal one starts from the random-intercept estimates with `difficult`; without them Stata stalls in a non-concave region.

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
| `xtreg y x, mle` / `re` / `fe` / `be` | `sp.panel(df, "y ~ x", entity=, time=, method="mle"/"re"/"fe"/"be")` |
| `hausman fe re` | `sp.hausman(fe, re)` |
| `xthtaylor`, `xtivreg`, `xtabond` | `sp.xthtaylor`, `sp.xtivreg`, `sp.xtabond` |
| `xtgee` | `sp.gee(..., dof_correction=False)` |
| `xtpcse` | `sp.xtpcse` |
| `melogit` / `meologit` / `mepoisson` / `menbreg` | `sp.melogit` / `sp.meologit` / `sp.mepoisson` / `sp.menbreg` (`nAGQ=` = `intpoints()`) |
| `estat icc`, `lrtest` | `sp.icc`, `sp.lrtest` |
| `clogit`, `mlogit`, `ologit`, `cloglog` | `sp.clogit`, `sp.mlogit`, `sp.ologit`, `sp.cloglog` |
| `xtpoisson, fe` | `sp.poisson("y ~ x + C(id)")` (the book's `poisson ... i.id`; `sp.fepois(vcov="iid")` inflates the SEs) |
| `stcox`, `streg, dist(lognormal)`, `stcox, shared()` | `sp.cox(..., ties="breslow")`, `sp.survreg(dist="lognormal")`, `sp.cox_frailty` |

## Chapters

CHAPTER_TABLE

What is not reproduced, and why:

- **Chapter 9 (crossed random effects) and Chapter 16 (higher-level and crossed GLMMs):** `sp.mixed` and `sp.melogit` fit nested models only, and `sp.melogit` accepts a single grouping variable.
- **Residual covariance structures** (`mixed ..., residuals(...)`): these cover Chapter 6.3–6.5, heteroskedastic level-1 residuals (7.5) and the reading growth model (7.7). `sp.mixed` has no such option.
- **Random slopes in three-level models** (8.13): `sp.mixed` fits three-level models with random intercepts only.
- **`vce(robust)` after `mixed` and `xtreg, mle`; `dfmethod(kroger)`.**
- **`mecloglog`** (14.7), **`meoprobit` and the `gllamm` models** (11.9–11.12, 13.11), **`cmxtmixlogit`** (12.5–12.6), and **`mestreg`**, **log-normal shared frailty** and **`stintreg`** (Chapter 15).
- **The missing-data simulation** (5.9), **empirical Bayes predictions, predicted probabilities and graphs.**
