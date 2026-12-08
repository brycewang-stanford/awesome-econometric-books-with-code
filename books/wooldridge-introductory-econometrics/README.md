# Wooldridge, *Introductory Econometrics: A Modern Approach* — in StatsPAI

<img src="cover.jpg" alt="Cover of Introductory Econometrics: A Modern Approach" width="180" align="right">

Jeffrey M. Wooldridge, *Introductory Econometrics: A Modern Approach*, 7th ed.
(Cengage, 2020). Every data example in Chapters 2–18 is re-estimated with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against
Stata 18, one number at a time. Coverage was cross-checked against three
independent lists of the book's examples: Heiss's *Using Python for
Introductory Econometrics*, the SHAZAM example scripts and a chapter-by-chapter
Stata replication. Examples that only quote published estimates (7.7, 7.9) or
are purely algebraic have no data and are not included.

**Parity with Stata: 369 / 369 results identical** (coefficients, standard
errors, N and test statistics, relative difference ≤ 1e-4, mostly ≤ 1e-10).
Needs StatsPAI 1.47.0 or later. Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-wooldridge-introductory-econometrics-done.md).

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai wooldridge jupytext
python ch02_simple_regression.py            # or open notebooks/ch02_simple_regression.ipynb
```

Each chapter is a plain Python script in
[jupytext](https://jupytext.readthedocs.io) percent format (open it in VS Code
or Jupyter as a notebook). Executed notebooks with all output are in
[`notebooks/`](notebooks/). Data come from the
[`wooldridge`](https://pypi.org/project/wooldridge/) package. Where a file in
that package differs from the textbook's own data file (401k, jtrain, mlb1,
rdchem, vote1, meap93, lawsch85), the script reads the textbook's file, the
one Stata's `bcuse` loads.

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 2 | [The simple regression model](ch02_simple_regression.py) | 2.3–2.12, 2.14, §2.6 regression through the origin | [ipynb](notebooks/ch02_simple_regression.ipynb) | [do](stata/ch02.do) | 10/10 ✅ |
| 3 | [Multiple regression: estimation](ch03_multiple_regression.py) | 3.1–3.7, Frisch–Waugh, omitted-variable bias, VIF | [ipynb](notebooks/ch03_multiple_regression.ipynb) | [do](stata/ch03.do) | 12/12 ✅ |
| 4 | [Multiple regression: inference](ch04_inference.py) | 4.1–4.10, `lincom`, F tests, R² form of F | [ipynb](notebooks/ch04_inference.ipynb) | [do](stata/ch04.do) | 32/32 ✅ |
| 5 | [OLS asymptotics](ch05_ols_asymptotics.py) | 5.2, 5.3 LM test, CLT simulation | [ipynb](notebooks/ch05_ols_asymptotics.ipynb) | [do](stata/ch05.do) | 6/6 ✅ |
| 6 | [Further issues](ch06_further_issues.py) | 6.1–6.8: beta coefficients, quadratics, interactions, prediction intervals, predicting *y* from log *y* | [ipynb](notebooks/ch06_further_issues.ipynb) | [do](stata/ch06.do) | 29/29 ✅ |
| 7 | [Qualitative information](ch07_dummy_variables.py) | 7.1–7.6, 7.8, 7.10–7.12, Chow test, LPM, program evaluation | [ipynb](notebooks/ch07_dummy_variables.ipynb) | [do](stata/ch07.do) | 26/26 ✅ |
| 8 | [Heteroskedasticity](ch08_heteroskedasticity.py) | 8.1–8.9: robust SEs, robust F and LM, Breusch–Pagan, White, WLS, FGLS | [ipynb](notebooks/ch08_heteroskedasticity.ipynb) | [do](stata/ch08.do) | 28/28 ✅ |
| 9 | [Specification and data issues](ch09_specification.py) | 9.1–9.4, 9.8–9.10: RESET, nonnested tests, proxy variables, missing data, outliers, LAD | [ipynb](notebooks/ch09_specification.ipynb) | [do](stata/ch09.do) | 25/25 ✅ |
| 10 | [Time series regression](ch10_time_series.py) | 10.1–10.11: FDL, long-run propensity, trends, seasonality | [ipynb](notebooks/ch10_time_series.ipynb) | [do](stata/ch10.do) | 20/20 ✅ |
| 11 | [Further time series issues](ch11_time_series_further.py) | 11.4–11.8, random-walk simulation, dynamic completeness | [ipynb](notebooks/ch11_time_series_further.ipynb) | [do](stata/ch11.do) | 12/12 ✅ |
| 12 | [Serial correlation](ch12_serial_correlation.py) | 12.1–12.9: Durbin, Breusch–Godfrey, Prais–Winsten, Cochrane–Orcutt, Newey–West, ARCH | [ipynb](notebooks/ch12_serial_correlation.ipynb) | [do](stata/ch12.do) | 23/23 ✅ |
| 13 | [Pooled cross sections, simple panel methods](ch13_pooled_panel.py) | 13.1–13.9: DiD, first differences, clustered SEs | [ipynb](notebooks/ch13_pooled_panel.ipynb) | [do](stata/ch13.do) | 23/23 ✅ |
| 14 | [Advanced panel methods](ch14_panel_methods.py) | 14.1–14.4: FE, unbalanced panels, RE, Hausman, correlated RE (Mundlak), clustering | [ipynb](notebooks/ch14_panel_methods.ipynb) | [do](stata/ch14.do) | 16/16 ✅ |
| 15 | [IV and 2SLS](ch15_iv_2sls.py) | 15.1–15.10: first stages, endogeneity and overidentification tests, panel IV | [ipynb](notebooks/ch15_iv_2sls.ipynb) | [do](stata/ch15.do) | 26/26 ✅ |
| 16 | [Simultaneous equations](ch16_simultaneous_equations.py) | 16.5–16.8: 2SLS, 3SLS, the permanent income hypothesis, serial correlation after 2SLS | [ipynb](notebooks/ch16_simultaneous_equations.ipynb) | [do](stata/ch16.do) | 14/14 ✅ |
| 17 | [Limited dependent variables](ch17_limited_dependent.py) | 17.1–17.5: logit, probit, APE/PEA, Tobit, Poisson/QMLE, censored regression, Heckit, truncated regression | [ipynb](notebooks/ch17_limited_dependent.ipynb) | [do](stata/ch17.do) | 36/36 ✅ |
| 18 | [Advanced time series](ch18_advanced_time_series.py) | 18.1–18.10: distributed lags, Dickey–Fuller, Engle–Granger, ECM, one- and two-step forecasts, VAR | [ipynb](notebooks/ch18_advanced_time_series.ipynb) | [do](stata/ch18.do) | 31/31 ✅ |

## From Stata to StatsPAI

The commands this book uses, and the StatsPAI call that reproduces each one.

| Stata | StatsPAI |
|---|---|
| `regress y x1 x2` | `sp.regress("y ~ x1 + x2", data=df)` |
| `regress ..., robust` | `sp.regress(..., robust="hc1")` |
| `regress ..., vce(cluster id)` | `sp.regress(..., cluster="id")` |
| `regress ... [aw=w]` | `sp.regress(..., weights="w")` |
| `regress ..., beta` | `sp.estat(r, "beta")` |
| `test x1 x2` / `test x1 = x2` | `sp.test(r, ["x1=0", "x2=0"])` / `sp.test(r, "x1=x2")` |
| `lincom x1 - x2` | `r.lincom("x1 - x2")` |
| `predict yhat` / `predict u, resid` | `r.fitted_values()` / `r.residuals()` |
| `estat hettest, rhs iid` | `sp.estat(r, "hettest")` |
| `estat imtest, white` (special form) | `sp.estat(r, "white", variables="fitted")` |
| `estat ovtest` | `sp.estat(r, "reset", powers=4)` (Wooldridge's RESET: `powers=3`) |
| `estat bgodfrey` / `estat durbinalt` / `estat archlm` | `sp.estat(r, "bgodfrey" / "durbinalt" / "archlm", lags=…)` |
| `newey y x, lag(2)` | `sp.regress(..., robust="hac", hac_lags=2, hac_small=True)` |
| `prais y x` / `prais y x, corc` | `sp.prais(..., time="t")` / `sp.prais(..., method="corc")` |
| `qreg y x` | `sp.qreg(df, formula="y ~ x", quantile=0.5)` |
| `xtreg y x, fe` / `xtreg y x, re` | `sp.panel(df, "y ~ x", entity="id", time="t", method="fe" / "re")` |
| `hausman fe re` | `sp.hausman(fe, re)` |
| `ivregress 2sls y x (d = z)` | `sp.ivreg("y ~ x + (d ~ z)", data=df)` |
| `estat endogenous` / `estat overid` / `estat firststage` | `sp.estat(iv, "endogenous" / "overid" / "firststage")` |
| `reg3` | `sp.three_sls(...)` |
| `logit` / `probit` / `margins, dydx(*)` | `sp.logit(...)` / `sp.probit(...)` / `sp.margins(r, df)` |
| `tobit y x, ll(0)` | `sp.tobit(df, formula="y ~ x", ll=0)` |
| `poisson y x` | `sp.poisson("y ~ x", data=df)` |
| `intreg` / `truncreg` | `sp.intreg(...)` / `sp.truncreg(...)` |
| `heckman y x, select(s = z) twostep` | `sp.heckman(df, y="y", x=[...], select="s", z=[...])` |
| `dfuller y, lags(1)` | `sp.unitroot(df, "y", test="adf", lags=1)` |
| `var y1 y2` / `vargranger` | `sp.var(...)` / `sp.estat(v, "vargranger")` |
| `esttab` / `outreg2` | `sp.regtable(r1, r2, ...)` |

## How the check works

[`stata/chNN.do`](stata/) runs the same examples in Stata 18 and exports
every estimate with the helpers in [`tools/stata`](../../tools/stata) to
[`parity/stata_results/`](parity/stata_results/).
[`tools/compare.py`](../../tools/compare.py) runs each chapter script,
collects every result named after an example (`ex8_4`, `ex17_1_ape_educ`, …)
and compares it with the Stata number. The Stata output is committed, so CI
re-checks every StatsPAI release without Stata.

```bash
python tools/compare.py books/wooldridge-introductory-econometrics   # from the repo root
```

## Data notes

Two textbook data notes, neither a StatsPAI issue: Stata's `bcuse phillips`
serves the 1948–1996 file, while the 7th edition (and the `wooldridge`
package) runs to 2003, so [`stata/ch18.do`](stata/ch18.do) appends the
missing years. Several `.dta` files store logs as `float`, so the do-files
recompute them in double precision.
