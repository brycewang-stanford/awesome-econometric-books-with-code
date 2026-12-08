# Baltagi, *Econometric Analysis of Panel Data* — in StatsPAI

<img src="cover.jpg" alt="Cover of Econometric Analysis of Panel Data" width="180" align="right">

Badi H. Baltagi, *Econometric Analysis of Panel Data* (6th ed., Springer,
2021). Book page: <https://link.springer.com/book/10.1007/978-3-030-53953-5>.
Baltagi publishes data but no code; the examples follow Solomon Negash's
Stata companion to the 6th edition, re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 89 results compared, 69 identical, 2 within 1e-2,
18 differ (each one explained). 8 of the 18 are StatsPAI 1.47.0 problems
that StatsPAI's main branch has already fixed (`sp.panel_fgls`,
`sp.xtivreg`, the random-effects probit); the other 10 are the refused
two-step GMM (4), the Sargan divisor (2), the between estimator's N (3) and
`sp.fepois`'s small-sample factor (1).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-baltagi-panel-data-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-baltagi-panel-data-done.md).

## Run it

```bash
pip install statspai jupytext rdata wooldridge
python bal_data.py             # downloads the data once, writes CSV copies for Stata
python ch02_one_way.py         # or open notebooks/ch02_one_way.ipynb
```

The do-files in [`stata/`](stata/) read the CSV copies that
`python bal_data.py` writes into `~/.cache/baltagi-data/csv` (or
`$BALTAGI_CACHE/csv`); they need `xtabond2` and `xtserial` from SSC.
[`bal_fit.py`](bal_fit.py) puts StatsPAI results that keep part of their
output in `model_info` (variance components, test statistics) in the shape
of the Stata export.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [One-way error components (Tables 2.1, 2.5–2.10)](ch02_one_way.py) | [ipynb](notebooks/ch02_one_way.ipynb) | [do](stata/ch02.do) | 27 ✅ · 3 ❌ |
| 3 | [Two-way error components (Table 3.1)](ch03_two_way.py) | [ipynb](notebooks/ch03_two_way.ipynb) | [do](stata/ch03.do) | 5/5 ✅ |
| 4 | [Tests of hypotheses (Chow, Breusch–Pagan, Hausman; Tables 4.1–4.5)](ch04_tests.py) | [ipynb](notebooks/ch04_tests.ipynb) | [do](stata/ch04.do) | 5/5 ✅ |
| 5 | [Heteroskedasticity and serial correlation (Tables 5.1–5.9)](ch05_hetero_serial.py) | [ipynb](notebooks/ch05_hetero_serial.ipynb) | [do](stata/ch05.do) | 7 ✅ · 4 ❌ |
| 7 | [Simultaneous equations, Hausman–Taylor (Tables 7.1–7.7)](ch07_simultaneous.py) | [ipynb](notebooks/ch07_simultaneous.ipynb) | [do](stata/ch07.do) | 5 ✅ · 3 ❌ |
| 8 | [Dynamic panels: difference and system GMM (Tables 8.2–8.3)](ch08_dynamic.py) | [ipynb](notebooks/ch08_dynamic.ipynb) | [do](stata/ch08.do) | 2 ✅ · 6 ❌ |
| 9 | [Unbalanced and nested panels (Tables 9.1–9.6)](ch09_unbalanced.py) | [ipynb](notebooks/ch09_unbalanced.ipynb) | [do](stata/ch09.do) | 11 ✅ · 1 ⚠️ |
| 10 | [Count panel data (Tables 10.1–10.4)](ch10_count.py) | [ipynb](notebooks/ch10_count.ipynb) | [do](stata/ch10.do) | 5 ✅ · 1 ❌ |
| 11 | [Random effects probit (Table 11.3)](ch11_binary.py) | [ipynb](notebooks/ch11_binary.ipynb) | [do](stata/ch11.do) | 2 ✅ · 1 ⚠️ · 1 ❌ |

Chapter 6 (seemingly unrelated regressions) has no code in Negash's
companion; Chapters 12 (nonstationary panels) and 13 (spatial panels) have
no data there. They are not covered.

What the differences are:

- ❌ `ex5_5`, `ex5_6`, `ex5_7`, `ex5_7_corr` (FGLS, Tables 5.5–5.7): **StatsPAI
  1.47.0 difference** — `sp.panel_fgls` swaps Stata's `corr(ar1)` and
  `corr(psar1)`, estimates the variances from the untransformed residuals
  and ignores `panels="correlated"`. Fixed on StatsPAI's main branch, where
  all five fits match `xtgls`.
- ❌ `ex7_1_be2sls`, `ex7_2`, `ex7_3` (between 2SLS, EC2SLS and G2SLS of the
  crime equation): **StatsPAI 1.47.0 difference** — `sp.xtivreg` refuses
  the model because the year dummies have the same panel means in every
  county, where Stata drops them from the between regression. Fixed on the
  main branch (all three match).
- ❌ `ex11_3` and ⚠️ `ex11_3_ll` (random effects probit): **StatsPAI 1.47.0
  difference** — `sp.panel_probit` integrates by plain Gauss–Hermite
  quadrature, Stata by adaptive quadrature; with 12 points the plain rule
  is 0.6 log-likelihood units off. Against Stata's plain quadrature
  (`ex11_3_gh`) the numbers are identical; the main branch integrates
  adaptively and matches Stata's default.
- ❌ `ex8_2`, `ex8_3` and their tests (two-step GMM, the book's Tables 8.2
  and 8.3): **StatsPAI difference** — with 53 (55) instruments for 46
  states the two-step weight matrix is singular; `xtabond2` warns and uses a
  generalized inverse, `sp.xtabond(twostep=True)` refuses. The one-step
  robust estimates and the Arellano–Bond tests match.
- ❌ `ex8_2_onestep_tests`, `ex8_3_onestep_tests`: the AR(1) and AR(2) tests
  match; the Sargan statistic differs by the factor 1288 / (1288 − K):
  StatsPAI estimates the error variance with the divisor N − K,
  `xtabond2` with N.
- ❌ `ex10_1_fepois`: `sp.fepois(vcov="iid")` has Stata's estimates, but its
  standard errors carry fixest's (n − 1)/(n − K) factor with the 324 firm
  effects counted (1.122 times Stata's). The Poisson with firm dummies
  (`ex10_1`) reproduces `xtpoisson, fe` exactly.
- ❌ `ex2_1_be`, `ex2_5_be`, `ex2_6_be`: estimates and standard errors
  match; `sp.panel(method="be")` reports as N the number of panels, Stata
  the number of observations.
- ⚠️ `ex9_6_var` (REML variance of the region effect, 9 regions): the
  restricted likelihood is flat in that direction; the two restricted log
  likelihoods agree to 2e-8.

Not covered (each listed in the chapter it belongs to):

- **no StatsPAI counterpart:** the Wallace–Hussain, Amemiya and Nerlove
  variance components and their iterated versions (Tables 2.1–2.10, 9.1),
  `xtreg, sa` on an unbalanced panel (Table 9.3), two-way random effects
  (Table 3.1), the LM tests other than Breusch–Pagan (King–Wu, SLM, GHM,
  the two-way and the robust ALM tests of Sosa-Escudero and Bera; Tables
  4.2 and 5.3), the Keane–Runkle estimator (Tables 8.4–8.5), Poisson with
  gamma random effects (Table 10.3);
- **data not among the book's files:** Nickell et al.'s OECD unemployment
  panel (Table 5.8), Brückner's aid and growth data (Table 7.4), the
  democracy panel (Tables 8.6–8.7), Fernández-Val's labour force
  participation extract (Tables 11.1–11.2).

## Data

```bash
pip install -r ../../requirements.txt
python bal_data.py     # downloads the data once into ~/.cache/baltagi-data
```

```python
from bal_data import read, names
df = read("grunfeld")  # Grunfeld investment data, 10 firms, 1935–1954
```

Springer publishes the book's six data sets in one zip,
<https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5>.
The files are Word (`.doc`) and Excel 97 (`.xls`), and the site answers
scripts with a browser check, so the module does not use the zip (it
downloads fine in a browser). The R package
[plm](https://cran.r-project.org/package=plm) (GPL ≥ 2) ships the same six
data sets with Baltagi's variable names. [`bal_data.py`](bal_data.py) reads
them from plm's CRAN mirror on GitHub at release 2.6-7 (`data/*.rda`, read
with `rdata`), 128 KB in all. plm's `Gasoline` and `Produc` are identical
to the copies on Wiley's page for the book's 3rd edition.

| Data set | Used in Negash's log | Contents | Rows × cols |
|---|---|---|--:|
| `grunfeld` | Ch. 2–5 | Grunfeld investment, 10 US firms, 1935–1954 | 200 × 5 |
| `gasoline` | Ch. 2 | Baltagi–Griffin gasoline demand, 18 OECD countries, 1960–1978 | 342 × 6 |
| `produc` | Ch. 2 | Munnell public capital, 48 US states, 1970–1986 | 816 × 11 |
| `wages` | Ch. 7 | Cornwell–Rupert PSID earnings, 595 individuals, 1976–1982 | 4,165 × 12 |
| `cigar` | Ch. 8 | Cigarette demand, 46 US states, 1963–1992 | 1,380 × 9 |
| `hedonic` | Ch. 9 | Harrison–Rubinfeld Boston housing, 506 census tracts | 506 × 15 |

plm's `Wages` has no person or year column. Its rows are 595 people × 7
years, person by person, as in the book's file.

Four of Negash's tables use data that are not among the six; open copies
of three of them are read as well:

| Data set | Used for | Source | Rows × cols |
|---|---|---|--:|
| `crime` | Tables 7.1–7.3 | Cornwell–Trumbull crime panel, Wooldridge's `crime4` (`wooldridge` package; Negash's `cornwell.raw`) | 630 × 59 |
| `wagepan` | Table 11.3 | Vella–Verbeek union panel, Wooldridge's `wagepan` (`wooldridge` package; the source of Negash's `jmw-data/union`) | 4,360 × 44 |
| `patents` | Tables 10.1–10.4 | Hall–Griliches–Hausman patents and R&D, `racd09data.dta` in Cameron and Trivedi's [zip](https://cameron.econ.ucdavis.edu/racd2/racd2_june072013.zip) (0.9 MB; Negash's `patentdata.asc`) | 1,730 × 23 |

The nested public capital file of Tables 9.5–9.6 (Negash's
`productivity.dta`) is Munnell's `produc` in logs, with highway, water and
other (utility) public capital apart; it reproduces Negash's estimates.
The functions at the end of `bal_data.py` (`grunfeld()`, `wages()`,
`cigarettes()`, `productivity()`, `union()`, ...) build the variables the
chapters use, and `python bal_data.py` writes them as CSV for the Stata
runs.

## Original code

Baltagi publishes no code. [`original/`](original/) holds Solomon Negash's
Stata companion to the 6th edition, from
<https://solomonegash.com/econometrics/baltagi/baltagi_panel_data_stata_code.html>.
It is a single Stata log of commands and output, covering tables of
Chapters 2–5 and 7–11.

## Gaps

- Several tables use data that are not among Springer's six data sets, and
  Negash reads them from local copies he does not publish. Open copies of
  the crime data, the union panel, the patents data and the nested public
  capital file are used here (see *Data*). Still missing: Nickell et al.'s
  OECD unemployment panel (Table 5.8), Brückner's foreign aid and growth
  data (Table 7.4), the democracy panel of Tables 8.6–8.7 and
  Fernández-Val's labour force participation extract (Tables 11.1–11.2,
  on openICPSR behind a login).
- Negash's log has nothing for Chapter 6, and it marks Chapters 12
  (nonstationary panels) and 13 (spatial panels) "Data Not Available".
