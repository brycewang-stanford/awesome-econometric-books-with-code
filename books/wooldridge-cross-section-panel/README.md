# Wooldridge, *Econometric Analysis of Cross Section and Panel Data* — in StatsPAI

<img src="cover.jpg" alt="Cover of Econometric Analysis of Cross Section and Panel Data" width="180" align="right">

Jeffrey M. Wooldridge, *Econometric Analysis of Cross Section and Panel Data*
(MIT Press; 2nd ed. 2010). The worked examples are re-estimated with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The code being replicated is UCLA
OARC's
[Stata textbook examples](https://stats.oarc.ucla.edu/stata/examples/eacspd/)
and the data are Stata Press's
[eacsap](https://www.stata.com/texts/eacsap/) files.

**Edition.** UCLA's code and Stata Press's data belong to the **first edition
(2002)**, so the example and page numbers below are the first edition's. The
2nd edition reorganizes the later chapters; this folder does not claim its
numbering. Chapters for which UCLA publishes no code (theory chapters, and the
GMM, M-estimation and maximum-likelihood chapters) are not covered.

**Parity with Stata: 121 of 122 results identical, 1 differs** (a constant
that is zero by construction). Compared: coefficients, standard errors, N,
F, χ², LM, Sargan/Hansen and Hausman statistics, log likelihoods and shares
of correctly predicted outcomes. Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-wooldridge-cross-section-panel-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-wooldridge-cross-section-panel-done.md).

| Cause | ⚠️ / ❌ | Where |
|---|:-:|---|
| The constant of a regression of residuals on their lag is zero up to rounding (8e-10 in Stata, 4e-17 in StatsPAI), so their relative difference means nothing; slope and standard errors identical | 1 ❌ | Example 10.6, serial-correlation regression |

The original code the chapters follow is in [`original/`](original/), copied
unchanged; its [`README.md`](original/README.md) names the sources and the
licence, and each chapter script links the files it follows.

## Run it

```bash
pip install statspai jupytext
python wcs_data.py              # downloads the 39 datasets once (a 2.4 MB zip)
python ch10_panel_basic.py      # or open notebooks/ch10_panel_basic.ipynb
```

[`wcs_data.py`](wcs_data.py) downloads `eacsap.zip` into `~/.cache/wcs-data`
(or `$WCS_CACHE`). The do-files in [`stata/`](stata/) read the same cache;
Chapters 6 and 9 need `ivreg2` (`ssc install ivreg2`, `ssc install ranktest`).

## Chapters

| Ch. | Topic | Examples | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 4 | [OLS](ch04_ols.py) | 4.1, 4.3–4.5 (LM tests, proxy variables, interactions) | [ipynb](notebooks/ch04_ols.ipynb) | [do](stata/ch04.do) | 13/13 ✅ |
| 5 | [Instrumental variables](ch05_iv.py) | 5.3–5.5 | [ipynb](notebooks/ch05_iv.ipynb) | [do](stata/ch05.do) | 7/7 ✅ |
| 6 | [Additional single-equation topics](ch06_single_equation.py) | 6.1–6.5 (control function, Sargan/Hansen, RESET, DiD) | [ipynb](notebooks/ch06_single_equation.ipynb) | [do](stata/ch06.do) | 12/12 ✅ |
| 7 | [Systems by OLS and GLS](ch07_systems.py) | 7.3, 7.7–7.9 (SUR, panel GLS, serial correlation) | [ipynb](notebooks/ch07_systems.ipynb) | [do](stata/ch07.do) | 7/7 ✅ |
| 9 | [Simultaneous equations](ch09_simultaneous.py) | 9.5, 9.6 | [ipynb](notebooks/ch09_simultaneous.ipynb) | [do](stata/ch09.do) | 11/11 ✅ |
| 10 | [Unobserved effects panel models](ch10_panel_basic.py) | 10.4–10.6 (RE, FE, FD, robust errors, Hausman) | [ipynb](notebooks/ch10_panel_basic.ipynb) | [do](stata/ch10.do) | 13 ✅ · 1 ❌ |
| 11 | [More panel topics](ch11_panel_more.py) | 11.3 (first-difference IV) | [ipynb](notebooks/ch11_panel_more.ipynb) | [do](stata/ch11.do) | 3/3 ✅ |
| 15 | [Discrete response](ch15_discrete.py) | 15.1–15.5 (LPM, logit, probit, mlogit, ordered probit) | [ipynb](notebooks/ch15_discrete.ipynb) | [do](stata/ch15.do) | 19/19 ✅ |
| 16 | [Corner solutions](ch16_corner.py) | 16.3 (Tobit) | [ipynb](notebooks/ch16_corner.ipynb) | [do](stata/ch16.do) | 9/9 ✅ |
| 17 | [Sample selection](ch17_selection.py) | 17.6, 17.7 (Heckit, endogenous regressor) | [ipynb](notebooks/ch17_selection.ipynb) | [do](stata/ch17.do) | 8/8 ✅ |
| 18 | [Average treatment effects](ch18_treatment.py) | 18.2, 18.3 | [ipynb](notebooks/ch18_treatment.ipynb) | [do](stata/ch18.do) | 10/10 ✅ |
| 19 | [Count data](ch19_count.py) | 19.1, 19.2 (Poisson QMLE) | [ipynb](notebooks/ch19_count.ipynb) | [do](stata/ch19.do) | 6/6 ✅ |
| 20 | [Duration analysis](ch20_duration.py) | 20.5 (Weibull) | [ipynb](notebooks/ch20_duration.ipynb) | [do](stata/ch20.do) | 3/3 ✅ |

The robust fits, Hausman test and σ_u/σ_e of Chapter 10 continue the book's
Examples 10.4–10.5 (UCLA's Stata 8 code could not compute the robust standard
errors the book reports).

Not covered: UCLA's `fitstat` model-fit table (Example 16.3, a community
command), its graphs, and the examples of chapters without published code.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `ivreg y x1 (x2 = z)` | `sp.iv("y ~ x1 + (x2 ~ z)", small=True)` | StatsPAI lists the instrumented variable after the exogenous ones; the do-files repost Stata's `e(b)` in that order (`stata/endoglast.ado`) |
| `ivreg2 ..., [robust]` | `sp.iv(..., small=False, [robust="hc1"])` | `ivreg2` reports large-sample statistics |
| `xtreg, be` with period dummies | leave the dummies out | `sp.panel(method="be")` stops with a rank error where Stata omits them |
| `xtreg, re` sigma_u, sigma_e | `r.model_info["sigma_u"]`, `["sigma_e"]` (StatsPAI 1.47.0 or later) | not printed by `summary()` |
| `sureg` | `sp.sureg`, constant moved last | `params_all` lists each equation's constant first |
| `streg ..., dist(weibull) nohr` | `sp.survreg` then `sp.nlcom` with −b/σ | StatsPAI reports the accelerated-failure-time form |
