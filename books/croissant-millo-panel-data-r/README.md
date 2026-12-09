# Croissant & Millo, *Panel Data Econometrics with R* — in StatsPAI

<img src="cover.jpg" alt="Cover of Panel Data Econometrics with R" width="180" align="right">

Yves Croissant and Giovanni Millo,
[*Panel Data Econometrics with R*](https://www.wiley.com/en-us/Panel+Data+Econometrics+with+R-p-9781118949160)
(Wiley, 2018). The book's R code, one file per chapter from Wiley's
companion site, is copied unchanged into [`original/Codes/`](original/Codes/);
the `\examples` section of the help page of each dataset in the authors' R
package [pder](https://cran.r-project.org/package=pder) repeats it
([`original/man/`](original/man/)). That code uses `plm`, `pglm`, `splm`,
`survival`, `lmtest`, `sandwich` and `msm`. Here every example that
produces an estimate, a test or a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 134 of 138 results identical,
and 4 that differ, each explained in the report.** None of the four is a
wrong number from StatsPAI. Compared: coefficients, standard errors, N,
variance components (Swamy–Arora, Amemiya, Nerlove, one-way and
two-way), F, χ² and overidentification tests, `nlcom` results, fixed
effects, random-effects logit/probit/tobit, conditional logit,
fixed-effects negative binomial, Hausman–Taylor and EC2SLS, difference
and system GMM (also the book's own difference GMM) with their AR(2) and
Hansen tests, Swamy, mean-group and CCE estimators, CD tests, panel unit
root and CIPS tests, and a pooled spatial-error model. Full report:
[`parity/PARITY.md`](parity/PARITY.md).

The four ❌:

- **Example 2-1, between estimator:** the N. `sp.panel(method="be")`
  reports the 188 firms (as R's `plm`) and Stata the 6,580 rows; the
  coefficients and standard errors are identical.
- **Example 6-3, Amemiya–MaCurdy:** StatsPAI reproduces `plm` and the book
  to every digit; Stata's `xthtaylor, amacurdy` gives other numbers.
- **Example 9-7, pooled CCE standard errors:** the coefficients are
  identical. On this unbalanced panel `sp.xtmg`'s default follows `plm`,
  and Stata's `xtdcce2` scales the variance differently;
  `cce_scaling="unit"` gives `xtdcce2`'s scaling, and matches.
- **Example 9-9, CIPS of the pooled CCE residuals:** these residuals
  average to zero in every period, so four regressors of each CADF
  regression are rounding noise. Stata drops them (−2.862); `sp.cips`
  keeps them, as R does, and the statistic is set by the noise (−2.618;
  the book: −2.234).

## Run it

```bash
pip install statspai pyreadr jupytext
python cm_data.py                 # downloads the 18 datasets once (about 1 MB) and draws the simulation data
python ch07_dynamic_models.py     # or open notebooks/ch07_dynamic_models.ipynb
```

**Where the data come from.** [`cm_data.py`](cm_data.py) downloads the
`.rda` files of pder 1.0-2 from a fixed commit of the CRAN mirror
[`cran/pder`](https://github.com/cran/pder) into `~/.cache/pder-data` (or
`$PDER_CACHE`), and reads them with `pyreadr`. Run as a script, it also:

- writes every dataset as a `.dta` file for the do-files in
  [`stata/`](stata/) (factors as R's integer codes, with value labels);
- writes the spatial weights matrices `usaw49` and `etw` as CSV files;
- draws once, with a fixed seed, the random numbers of Example 9-7's
  spurious-regression experiments into a CSV file.

Python and Stata read the same draws, so their results match exactly; they
differ from the book's, which come from R's generator. The chapter scripts
run without Stata. The do-files also need `xtabond2`, `ivreg2`, `xtoverid`,
`xtmg`, `xtdcce2` and `pescadf` from SSC.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Introduction](ch01_introduction.py) | 1-2, 1-5, 1-6 (Tileries: within and pooled, `linearHypothesis` with HC3 and clustered standard errors) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 8/8 ✅ |
| 2 | [The error components model](ch02_error_components.py) | 2-1 to 2-8 (TobinQ: pooled, within, between, fixed effects, LSDV; Swamy–Arora, Amemiya and Nerlove random effects, one-way and two-way; ForeignTrade, TurkishBanks, TexasElectr, DemocracyIncome25) | [ipynb](notebooks/ch02_error_components.ipynb) | [do](stata/ch02.do) | 27 ✅ · 1 ❌ |
| 3 | [Advanced error components models](ch03_advanced_error_components.py) | 3-1 (unbalanced Tileries: one-way and two-way within, LSDV, random effects) | [ipynb](notebooks/ch03_advanced_error_components.ipynb) | [do](stata/ch03.do) | 7/7 ✅ |
| 4 | [Tests on error components models](ch04_tests.py) | 4-10, 4-11 (CD tests on unit-by-unit and two-way residuals, regional correlation table) | [ipynb](notebooks/ch04_tests.ipynb) | [do](stata/ch04.do) | 6/6 ✅ |
| 5 | [Robust inference and estimation for non-spherical errors](ch05_robust_inference.py) | 5-10 (Wooldridge's auxiliary-regression Hausman test, `xtoverid`) | [ipynb](notebooks/ch05_robust_inference.ipynb) | [do](stata/ch05.do) | 4/4 ✅ |
| 6 | [Endogeneity](ch06_endogeneity.py) | 6-1 to 6-3 (SeatBelt IV with fixed effects, ForeignTrade within and EC2SLS IV with long-run elasticities, Hausman–Taylor and Amemiya–MaCurdy) | [ipynb](notebooks/ch06_endogeneity.ipynb) | [do](stata/ch06.do) | 15 ✅ · 1 ❌ |
| 7 | [Estimation of a dynamic model](ch07_dynamic_models.py) | 7-2 to 7-10 (Anderson–Hsiao, one- and two-step difference GMM, also as the book writes it, system GMM, Windmeijer and conventional standard errors, AR(2) and Hansen tests, instrument proliferation) | [ipynb](notebooks/ch07_dynamic_models.ipynb) | [do](stata/ch07.do) | 16/16 ✅ |
| 8 | [Panel models for limited dependent variables](ch08_binomial_count.py) | 8-1, 8-3, 8-5, 8-6 (logit/probit with random effects, conditional logit, random-effects tobit, fixed-effects negative binomial) | [ipynb](notebooks/ch08_binomial_count.ipynb) | [do](stata/ch08.do) | 17/17 ✅ |
| 9 | [Panel time series](ch09_heterogeneity.py) | 9-1 to 9-9 (Swamy, mean group, `pooltest`, CCE mean group and pooled, spurious-regression simulation, LLC/Maddala–Wu/IPS, CD of ADF residuals, CIPS) | [ipynb](notebooks/ch09_heterogeneity.ipynb) | [do](stata/ch09.do) | 30 ✅ · 2 ❌ |
| 10 | [Spatial panels](ch10_spatial.py) | 10-2, 10-14 (local CD tests, pooled OLS and spatial-error model) | [ipynb](notebooks/ch10_spatial.ipynb) | [do](stata/ch10.do) | 4/4 ✅ |

## How the numbers compare with the book's

`plm` and Stata do several things differently, so the scripts say which
one they use. The main cases:

- **Random effects on unbalanced panels.** `plm`'s Swamy–Arora variance
  components differ from those of Stata's `xtreg, re` (and its `sa`
  option). StatsPAI follows Stata's default, which is what is compared
  (Example 2-6).
- **GMM (Chapter 7).** `pgmm` instruments lagged income with one IV-style
  column and takes the lags from the whole panel before keeping
  `sample == 1`. The main GMM models are simpler (a GMM-style instrument
  for income, on the `sample == 1` rows), and Stata runs the same models.
  The book's difference GMM is also fitted, with `sp.xtabond(iv_instruments=,
  instrumented=, sample=)`: Stata's `xtabond2 ... if sample == 1,
  iv(L2.income)` drops the equations whose instrument is unobserved, and
  that version is compared; `pgmm` sets such an instrument to zero
  (`iv_missing="zero"`), which gives the book's 0.505 and −0.090 and is
  printed only. In system GMM the do-file names its period dummies;
  `sp.xtabond(time_dummy_rule="xtdpd")` uses the same set.
- **Swamy (Examples 9-1, 9-2).** `plm` estimates Swamy's Δ as the
  covariance of the unit coefficients minus the mean OLS covariance;
  Stata's `xtrc` uses the first term only and refuses panels with a
  collinear unit. Both versions are computed: `xtrc` checks the
  first-term version, and this book's `stata/swamy.ado` checks `plm`'s.
- **Unit-root tests (Example 9-8).** Stata's conventions are compared; the
  `plm` ones are printed (LLC −1.257 and IPS 0.766, as in the book).
- **CIPS of the pooled CCE residuals (Example 9-9).** Their period means
  are zero up to rounding, so the four mean regressors are noise. StatsPAI
  and Stata drop them (−2.862); R keeps them, and the book prints −2.234.
- **Two-way random effects (Example 2-8).** Stata has no such estimator:
  the do-file computes `plm`'s variance components by hand and runs OLS on
  the quasi-demeaned data ([`retwoway.ado`](stata/retwoway.ado)), as
  [`revariant.ado`](stata/revariant.ado) does for the one-way Amemiya and
  Nerlove models.
- **The pooled spatial-error model (Example 10-14)** stacks the five
  periods, with weights I₅ ⊗ `etw`. Stata's `spregress, ml` uses the
  observed information, so `sp.sem(vce="oim")` is compared; splm and the
  book use the expected information (`sp.sem`'s default, printed).
- **Simulations** use the shared draws described above, not R's.

Not covered:

- **No StatsPAI 1.48.0 or Stata counterpart:**
  - two-way random effects on the unbalanced Tileries panel (Example
    3-1): `sp.panel(effect="twoways")` takes balanced panels only;
  - Example 3-2's three-equation random-effects system with
    cross-equation restrictions;
  - `pggls` (Example 5-15): `sp.pggls` takes balanced panels only, and
    `RDSpillovers` is unbalanced;
  - EC2SLS with the instruments split by type (Example 6-2's `r1b`) and
    EC3SLS (Example 6-4);
  - Honoré's fixed-effects tobit (Example 8-4);
  - `rwtest` (Example 10-2);
  - the `spreml` models with serially correlated errors (Examples 10-14,
    10-17).
- Graphs and `texreg` tables.

## Where the StatsPAI code needed care

| R | StatsPAI | Why |
|---|---|---|
| `plm(model = "within" / "random" / "between" / "pooling")` | `sp.panel(method="fe" / "re" / "be" / "pooled")` | |
| `fixef(within, type = )` | `PanelResults.fixef(type="level")` | |
| `plm(random.method = "amemiya" / "nerlove")`, `effect = "twoways"` | `sp.panel(method="re", random_method=, effect=)` | without `random_method`, Stata's `xtreg, re` components |
| `plm(effect = "twoways")` | `sp.feols("y ~ x \| id + t", fixef_rm="none")` | `fixef_rm="none"` keeps singletons, as `plm` |
| `pcdtest`, `cortab` | `sp.pcdtest`, `sp.cortab` | |
| `plm(... \| ..., inst.method = "baltagi")` | `sp.xtivreg(..., ec2sls=True)` | |
| `pht(inst.method = "am")` | `sp.xthtaylor(method="amacurdy")` | Stata's `xthtaylor, amacurdy`; `plm`'s instrument set differs (see Example 6-3) |
| `pgmm` | `sp.xtabond(time_dummies=True, endogenous=, endogenous_lags=)`; the book's model with `iv_instruments=, instrumented=, sample=` | see above |
| `pglm(family = binomial, model = "random")` | `sp.panel_logit/probit(method="re", n_quadrature=20)` | |
| `survival::clogit` | `sp.clogit` | |
| `pldv(model = "random")` | `sp.xttobit(ll=0)` | |
| `pglm(family = negbin, model = "within")` | `sp.xtnbreg(model="fe", x=[...])` | |
| `pvcm`, `pmg`, `pcce`, `cipstest` | `sp.xtrc(delta="swamy")`, `sp.xtmg`, `sp.cips` | `delta="xtrc"` is Stata's `xtrc`; `cce_scaling="unit"` is `xtdcce2`'s |
| `purtest` | `sp.panel_unitroot(convention="stata" / "plm")` | |
| `spreml(errors = "sem")` | `sp.sem(np.kron(np.eye(T), W), ..., vce="oim")` | |
