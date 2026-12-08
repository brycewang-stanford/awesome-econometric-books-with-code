# Greene, *Econometric Analysis* — in StatsPAI

<img src="cover.jpg" alt="Cover of Econometric Analysis" width="180" align="right">

William H. Greene, *Econometric Analysis* (8th ed., Pearson, 2018).
Book page: <https://pages.stern.nyu.edu/~wgreene/Text/Frame1.htm>

Greene publishes his data tables but no code (his own computations use
NLOGIT). The examples of Chapters 1–11, 13, 14 and 16–21 are rebuilt
from those tables with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time. Chapters 1, 2, 3 and
5 follow Solomon Negash's R replications in [`original/`](original/); the
other chapters' specifications are written from the book's examples.
The ids (`sec4_3`, …) number the examples of this port, not Greene's.

**Parity with Stata: 174 of 182 results identical, 4 within 1e-2, 2 differ (one a StatsPAI standard-error problem, one only the observation count), 2 Bayesian results within Monte Carlo error.** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-greene-econometric-analysis-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-greene-econometric-analysis-done.md).

## Run it

```bash
pip install -r ../../requirements.txt
python gr_data.py                    # downloads the data once, writes CSV copies for Stata
python ch04_estimating_regression.py # or open notebooks/ch04_estimating_regression.ipynb
```

The scripts download what they need on first use. The Stata reference
runs in [`stata/`](stata/) (`cd stata && ./runall.sh`, or one do-file in
Stata) read the CSV copies that `python gr_data.py` writes; run
`ch04_estimating_regression.py` before `stata/ch04.do`, because the
bootstrap draws of `sec4_3` are drawn in Python and saved for Stata.
`stata/ch21.do` needs `kpss` from SSC.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Econometrics: the Keynesian consumption function](ch01_econometrics.py) | [ipynb](notebooks/ch01_econometrics.ipynb) | [do](stata/ch01.do) | 2/2 ✅ |
| 2 | [The linear regression model](ch02_linear_regression.py) | [ipynb](notebooks/ch02_linear_regression.ipynb) | [do](stata/ch02.do) | 7/7 ✅ |
| 3 | [Least squares regression](ch03_least_squares.py) | [ipynb](notebooks/ch03_least_squares.ipynb) | [do](stata/ch03.do) | 9/9 ✅ |
| 4 | [Estimating the regression model by least squares](ch04_estimating_regression.py) | [ipynb](notebooks/ch04_estimating_regression.ipynb) | [do](stata/ch04.do) | 10/10 ✅ |
| 5 | [Hypothesis tests and model selection](ch05_hypothesis_tests.py) | [ipynb](notebooks/ch05_hypothesis_tests.ipynb) | [do](stata/ch05.do) | 15/15 ✅ |
| 6 | [Functional form, dummy variables and structural change](ch06_functional_form.py) | [ipynb](notebooks/ch06_functional_form.ipynb) | [do](stata/ch06.do) | 19/19 ✅ |
| 7 | [Nonlinear, semiparametric and nonparametric regression](ch07_nonlinear_regression.py) | [ipynb](notebooks/ch07_nonlinear_regression.ipynb) | [do](stata/ch07.do) | 13/13 ✅ |
| 8 | [Endogeneity and instrumental variables](ch08_endogeneity_iv.py) | [ipynb](notebooks/ch08_endogeneity_iv.ipynb) | [do](stata/ch08.do) | 9/9 ✅ |
| 9 | [The generalized regression model and heteroscedasticity](ch09_heteroscedasticity.py) | [ipynb](notebooks/ch09_heteroscedasticity.ipynb) | [do](stata/ch09.do) | 12/12 ✅ |
| 10 | [Systems of regression equations](ch10_systems.py) | [ipynb](notebooks/ch10_systems.ipynb) | [do](stata/ch10.do) | 10/10 ✅ |
| 11 | [Models for panel data](ch11_panel_data.py) | [ipynb](notebooks/ch11_panel_data.ipynb) | [do](stata/ch11.do) | 13 ✅ · 1 ❌ |
| 13 | [The generalized method of moments](ch13_gmm.py) | [ipynb](notebooks/ch13_gmm.ipynb) | [do](stata/ch13.do) | 5/5 ✅ |
| 14 | [Maximum likelihood estimation](ch14_mle.py) | [ipynb](notebooks/ch14_mle.ipynb) | [do](stata/ch14.do) | 10/10 ✅ |
| 16 | [Bayesian estimation and inference](ch16_bayesian.py) | [ipynb](notebooks/ch16_bayesian.ipynb) | [do](stata/ch16.do) | 1 ✅ · 2 🎲 |
| 17 | [Binary outcomes and discrete choices](ch17_binary_choice.py) | [ipynb](notebooks/ch17_binary_choice.ipynb) | [do](stata/ch17.do) | 7 ✅ · 2 ⚠️ |
| 18 | [Multinomial choices and event counts](ch18_multinomial_counts.py) | [ipynb](notebooks/ch18_multinomial_counts.ipynb) | [do](stata/ch18.do) | 9 ✅ · 1 ⚠️ |
| 19 | [Limited dependent variables: truncation, censoring, selection, durations](ch19_limited_dependent.py) | [ipynb](notebooks/ch19_limited_dependent.ipynb) | [do](stata/ch19.do) | 10 ✅ · 1 ⚠️ · 1 ❌ |
| 20 | [Serial correlation](ch20_serial_correlation.py) | [ipynb](notebooks/ch20_serial_correlation.ipynb) | [do](stata/ch20.do) | 7/7 ✅ |
| 21 | [Nonstationary data](ch21_nonstationary.py) | [ipynb](notebooks/ch21_nonstationary.ipynb) | [do](stata/ch21.do) | 6/6 ✅ |

Chapters 12 (estimation frameworks) and 15 (simulation-based estimation)
have no script: Chapter 12 has no data example of its own, and the
comparable parts of Chapter 15 are elsewhere (the bootstrap is `sec4_3`,
the quadrature random effects probit `sec17_3_reprobit`).

What the differences are:

- ❌ `sec19_4`: **StatsPAI difference** — the panel stochastic cost
  frontier (Swiss railroads, time-invariant half-normal inefficiency):
  estimates and log likelihood match, but `sp.xtfrontier`'s standard errors
  are 0.73–1.14 times Stata's. An independent finite-difference Hessian of
  the same likelihood reproduces Stata's; StatsPAI's Richardson Hessian uses
  too large a step.
- ❌ `sec11_1_be`: estimates and standard errors match; the between
  estimator's `nobs` is 595 (person means), Stata's `e(N)` 4,165.
- ⚠️ `sec19_3_ml`: **StatsPAI difference** — Heckman ML standard errors up
  to 0.2% off (fixed on StatsPAI main, not yet released).
- ⚠️ `sec17_3_reprobit`: random effects probit, estimates within 3e-6 and
  standard errors within 1.1e-4 of Stata's (an earlier run of the same
  script matched to 1e-8; `sp.panel_probit` stops at slightly different
  points from run to run).
- ⚠️ `sec17_3_felogit`, `sec18_6_zinb`: same estimates; the standard error
  of the income term (HHNINC, in marks, coefficients of order 1e-5–1e-4)
  differs by 3e-4.
- 🎲 `sec16_1`, `sec16_2`: Bayesian posterior means (Gibbs sampling in
  StatsPAI, Gibbs and Metropolis–Hastings in Stata) within three Monte
  Carlo standard errors.

Conventions converted in the scripts or do-files (each one documented where
it is used): IV standard errors with n − K (Stata `small`;
`sp.iv(..., small=False)` gives Stata's default); `sp.fepois(vcov="iid")`'s
fixest small-sample factor taken out to match `xtpoisson, fe`; Stata's
difference GMM run with `noconstant` (StatsPAI cannot fit the constant);
Tobit σ², truncated-regression σ, Weibull ln p, bivariate-probit atanh ρ
and frontier ln σ² converted to Stata's parameters; `estat hettest`'s
variables and version set explicitly; the FLY nest's τ fixed at 1 in
`nlogit` and Stata's convergence tolerance tightened (its default stops
short of the maximum StatsPAI finds); Stata's `regress` drops two terms of
NIST's Filippelli polynomial, so the reference there is a QR solution in
Mata (StatsPAI matches NIST's certified values).

Not covered: the translog cost-share system (Table F10.2; `sp.sureg` has
no cross-equation constraints); the mixed logit of the California
utilities (Table F18.4; simulated likelihood with different draws); the
baseball attendance data (F6.5), the Redbook affairs survey (F17.2) and the
Appendix C table (C.1), whose examples cannot be specified without the
book; NLOGIT-only random-parameter and latent-class models; figures.

## Data

```bash
pip install -r ../../requirements.txt
python gr_data.py      # downloads the data once into ~/.cache/greene-data
```

```python
from gr_data import read, names
df = read("F4.1")      # Monet paintings
names()                # every table: "F1.1", ..., "F21.1", "C.1"
```

Greene serves the data tables of the 7th and 8th editions as CSV files on
his page <https://pages.stern.nyu.edu/~wgreene/Text/Edition7/tablelist8new.htm>,
which also defines every variable. [`gr_data.py`](gr_data.py) downloads them
into `~/.cache/greene-data` (or `$GREENE_CACHE`), 3.7 MB in all. For four
tables the page links to other sites, and the module follows those links:
F3.2 and F7.1 come from the Journal of Applied Econometrics data archive
(Koop and Tobias 2004; Riphahn, Wambach and Million 2003), and F9.2 and
F10.1 come from Wiley's companion page for Baltagi's *Econometric Analysis
of Panel Data*. None of these sources is versioned, so nothing can be pinned.

`read` keeps Greene's (upper-case) variable names. Two tables are
assembled the way Greene's page describes them:

- F3.2: the time-varying file with the time-invariant columns merged on the
  person id.
- F7.1: the JAE file plus Greene's two added columns, `NUMOBS` (rows per
  person) and `NEWHSAT` (`HSAT` with its 40 values between 6 and 7 set to 7).

Two files hold extra rows that Greene's notes tell you to drop. F4.4 keeps
35 holding companies after the 123 firms of Christensen and Greene. F6.2
keeps aggregates after the 145 firms. `read` returns these rows unchanged.

| Table | Contents | Rows × cols |
|---|---|--:|
| F1.1 | Consumption and Income, 10 Yearly Observations, 2000-2009 | 10 × 3 |
| F2.1 | Consumption and Income, 11 Yearly Observations, 1940-1950 | 11 × 4 |
| F2.2 | The U.S. Gasoline Market, 52 Yearly Observations, 1953-2004 | 52 × 11 |
| F3.1 | U.S. Investment Data, 15 Yearly Observations, 2000-2014 | 15 × 8 |
| F3.2 | Koop and Tobias (2004) labor market Experience Data (JAE archive) | 17,919 × 10 |
| F4.1 | Data on Sales of Monet Paintings (430 observations) | 430 × 6 |
| F4.2 | The Longley Data, 15 Yearly Observations, 1947-1962 | 16 × 5 |
| F4.3 | Movie Buzz Data (62 Observations) | 62 × 13 |
| F4.4 | Cost Function, 158 1970 Cross Section Firm Level Observations | 158 × 10 |
| F4.5 | Filipelli Test Data (NIST) | 82 × 2 |
| F5.1 | Labor Supply Data From Mroz (1987), 753 Observations | 753 × 19 |
| F5.2 | Macroeconomics Data Set, Quarterly, 1950I to 2000IV, 204 Quarterly Observations | 204 × 14 |
| F5.3 | Production Data For SIC 33: Primary Metals, 27 Statewide Observations | 27 × 4 |
| F6.1 | Cost Data for U.S. Airlines, 90 Observations On 6 Firms For 15 Years, 1970-1984 | 90 × 6 |
| F6.2 | Cost Function Data, 145 U.S. Electricity Producers, 1955 Data; Nerlove | 159 × 10 |
| F6.3 | World Health Organization panel: health care attainment, 1993-1997 | 840 × 16 |
| F6.4 | Solow's technological change data, 41 yearly observations, 1909-1949 | 41 × 4 |
| F6.5 | Yearly Data on Baseball Attendance | 468 × 7 |
| F7.1 | German Health Care Data, Unbalanced Panel, 7,293 Individuals, 27,326 Observations (JAE archive) | 27,326 × 27 |
| F7.2 | Statewide Data on Transportation Equipment Manufacturing, 25 Observations | 25 × 5 |
| F7.3 | Expenditure and Default Data, 13,444 observations | 13,444 × 14 |
| F8.1 | Cornwell and Rupert, Labor Market Data, 595 Individuals, 7 years | 4,165 × 12 |
| F9.1 | Income and Expenditure Data. 100 Cross Section Observations | 100 × 7 |
| F9.2 | Baltagi and Griffin OECD gasoline consumption data. 18 OECD countries, 19 years (Wiley, Baltagi) | 342 × 6 |
| F10.1 | Munnell Productivity Data, 48 Continental U.S. States, 17 years, 1970 to 1986 (Wiley, Baltagi) | 816 × 11 |
| F10.2 | Manufacturing Costs, U.S. Economy, 25 Yearly Observations, 1947-1971 | 25 × 10 |
| F10.3 | Kleins Model I , 22 Yearly Observations, 1920 to 1941 | 22 × 10 |
| F10.4 | Grunfeld Investment Data, 200 Yearly Observations On 10 Firms For 1935-1954 | 200 × 5 |
| F13.1 | Dahlberg and Johanssen - Municipal Expenditure Data, Data From 265 Municipalities for 9 Years, 1979-1987, 2385 Observations | 2,385 × 5 |
| F14.1 | Program Effectiveness, 32 Cross Section Observations | 32 × 5 |
| F14.2 | Spanish Dairy Farm Production Data Balanced Panel 247 farms, 6 years (1993-1998), 1482 Observations | 1,482 × 29 |
| F17.1 | Burnett Analysis of Liberal Arts College Gender Economics Courses, 132 Observations | 132 × 11 |
| F17.2 | Fair, Redbook Survey on Extramarital Affairs, 6,366 Observations | 6,366 × 14 |
| F18.1 | Fair's (1977) Extramarital Affairs Data, 601 Cross Section observations | 601 × 15 |
| F18.2 | Data Used to Study Travel Mode Choice, 840 Observations On 4 Modes For 210 Individuals | 840 × 7 |
| F18.3 | Ship Accidents, 40 Observations On 5 Types In 4 Vintages And 2 Service Periods | 40 × 14 |
| F18.4 | Choice Data on Stated Choice Experiment for California Utilities. 361 individuals, unbalanced panel data, 8 to 12 choice situations (most are 12), 4 alternatives in each choice task. Total 17,232 observations | 17,232 × 10 |
| F19.1 | Panel Data on Costs for Swiss Railroads, 50 firms, 605 observations, unbalanced panel | 605 × 21 |
| F19.2 | Strike Duration Data, 63 Observations In 9 years, 1968-1976 | 62 × 2 |
| F19.3 | LaLonde (1986) Earnings Data, 2,490 Control Observations and 185 Treatment Observations | 2,675 × 15 |
| F20.1 | Bollerslev and Ghysels Exchange Rate Data, 1,974 daily observations | 1,974 × 1 |
| F21.1 | Money, Output, And Price Deflator Data, 136 Quarterly Observations, 1950-1983 | 136 × 4 |
| C.1 | Observations on Income and Education, 20 Observations | 20 × 3 |

## Original code

Greene's own computations use NLOGIT, and he publishes no code.
[`original/`](original/) holds Solomon Negash's R replications of the
examples of Chapters 1, 2, 3 and 5. Each file is one web page from
<https://solomonegash.com/econometrics/greene8/>, with the printed output
kept as `##` comment lines. They are the only four of his 20 chapter pages
that still exist; the rest return 404.

## Gaps

- F15.1 (Bertschek and Lechner, binary choice panel of 1,270 firms) is
  proprietary and not published.
- The R code covers Chapters 1, 2, 3 and 5 only. No code exists for the
  other chapters.
