# Cameron and Trivedi, *Regression Analysis of Count Data* — in StatsPAI

<img src="cover.jpg" alt="Cover of Regression Analysis of Count Data" width="180" align="right">

A. Colin Cameron and Pravin K. Trivedi, *Regression Analysis of Count Data* (2nd ed., Econometric
Society Monograph 53, Cambridge University Press, 2013).
<https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html>

The authors' Stata programs, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata: 306 of 311 results identical, 3 within 1e-2, 1 differs, 1 within Monte Carlo error (each difference explained; the ❌ is a StatsPAI 1.48.0 standard-error problem that StatsPAI main already fixes).** Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext
python racd_data.py                 # downloads the book's data once
python ch03_poisson_negbin.py       # or open notebooks/ch03_poisson_negbin.ipynb
```

The scripts of Chapters 3, 6, 8, 12 and 13 draw simulated data (and Chapter 12 the random
numbers of its sampler) with NumPy and write them to the data cache; run a script before its
do-file in [`stata/`](stata/) (`cd stata; stata-mp -b do ch12.do`). Book-local Stata helpers
(`pnz`, `pnzx`, `pall`, `psum`, `pmeans`, `pxtsum`, ...) are in the same folder, and the
Python-side counterparts in [`racdfit.py`](racdfit.py).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Introduction: four count variables](ch01_introduction.py) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 6/6 ✅ |
| 3 | [Basic count regression: doctor visits](ch03_poisson_negbin.py) | [ipynb](notebooks/ch03_poisson_negbin.ipynb) | [do](stata/ch03.do) | 52/52 ✅ |
| 4 | [Generalized count regression: patents](ch04_generalized_models.py) | [ipynb](notebooks/ch04_generalized_models.ipynb) | [do](stata/ch04.do) | 13/13 ✅ |
| 5 | [Model evaluation and testing: takeover bids](ch05_model_evaluation.py) | [ipynb](notebooks/ch05_model_evaluation.ipynb) | [do](stata/ch05.do) | 27/27 ✅ |
| 6 | [Empirical illustrations: visits, trips, fertility, simulations](ch06_empirical_illustrations.py) | [ipynb](notebooks/ch06_empirical_illustrations.ipynb) | [do](stata/ch06.do) | 56 ✅ · 2 ⚠️ · 1 ❌ |
| 7 | [Time series: strikes and stock trades](ch07_time_series.py) | [ipynb](notebooks/ch07_time_series.ipynb) | [do](stata/ch07.do) | 36/36 ✅ |
| 8 | [Multivariate counts: copulas, emergency and hospital visits](ch08_multivariate.py) | [ipynb](notebooks/ch08_multivariate.ipynb) | [do](stata/ch08.do) | 17/17 ✅ |
| 9 | [Longitudinal data: patents and R&D](ch09_panel.py) | [ipynb](notebooks/ch09_panel.ipynb) | [do](stata/ch09.do) | 45 ✅ · 1 ⚠️ |
| 10 | [Endogeneity and selection: doctor visits and insurance](ch10_endogeneity.py) | [ipynb](notebooks/ch10_endogeneity.ipynb) | [do](stata/ch10.do) | 20/20 ✅ |
| 11 | [Flexible methods: patents in 1979](ch11_flexible_models.py) | [ipynb](notebooks/ch11_flexible_models.ipynb) | [do](stata/ch11.do) | 15/15 ✅ |
| 12 | [Bayesian methods: Metropolis–Hastings](ch12_bayesian.py) | [ipynb](notebooks/ch12_bayesian.ipynb) | [do](stata/ch12.do) | 7 ✅ · 1 🎲 |
| 13 | [Measurement errors: a simulation](ch13_measurement_error.py) | [ipynb](notebooks/ch13_measurement_error.ipynb) | [do](stata/ch13.do) | 12/12 ✅ |

Chapter 2 (model specification and estimation) has no program.

What the differences are (StatsPAI 1.48.0):

- ❌ `sec6_5_hnb_ztnb`: **StatsPAI 1.48.0 problem** — in the intercept-only hurdle negative
  binomial of the Swiss fertility data the positive counts are underdispersed and ln(α) runs
  off to −∞; `sp.hurdle`'s NB likelihood loses precision there and the standard error of the
  count constant is .019469 against Stata's .017950. StatsPAI 1.47.0 gave .017949, and
  StatsPAI main (a numerically stable NB likelihood, not yet released) gives it again.
- ⚠️ `sec6_4_zinb`: flat likelihood — four inflation coefficients run off to infinity (left out)
  and the two programs stop at different points along them (estimates up to 5e-4 apart,
  standard errors 7e-4); the log likelihoods agree.
- ⚠️ `sec6_4_hurdle_ztnb`: convention — Stata's `tnbreg` on the 242 positives scales the
  sandwich by 242/241, `sp.hurdle` by 659/658 (0.13%).
- ⚠️ `sec9_5_pren`: the 12-point quadratures of `sp.mepoisson` and `xtpoisson, re normal`
  differ slightly (log likelihoods 1.4e-4 apart; one small coefficient 1.2e-4).
- 🎲 `sec12_4_bayes`: StatsPAI's Bayesian Poisson against Stata's `bayes: poisson` under the
  same prior, posterior means within Monte Carlo error.

Where Stata needed help (not StatsPAI problems): from its default start values Stata 18's
`fmm` stops at a lower local maximum of the trips mixture (−938.81; the authors and StatsPAI
reach −938.66, and the do-file restarts Stata there); `gmm` with numerical derivatives gives
robust standard errors 5% off in the two-regressor model of Table 10.2 (the do-file supplies
analytic derivatives, which `ivpoisson` confirms); and `gmm`'s default tolerance stops early
in the two-step runs of Chapters 9 and 10 (tightened). In the zero-inflated models some
inflation coefficients diverge on both sides and are left out; in Chapter 6 `logit` drops
`FC3`, which predicts a trip perfectly, and the port compares the other coefficients.

Not covered (no StatsPAI counterpart in StatsPAI 1.48.0 unless noted; listed in the notes on
StatsPAI): every finite mixture of negative binomials (Chapters 4, 6 and 11; `sp.fmm` has
Poisson, Gaussian and logit components); the models the authors fit with `ml` and hand-written
likelihoods (NB1 and NB2 binary hurdle parts, the bivariate negative binomial, NB2-P1 and the
Poisson polynomials PP1–PP3); the NB1 hurdle and zero-truncated NB1 (`sp.tnbreg` is NB2);
GLM leverages, Anscombe and standardized residuals (the leverages are computed by hand);
`nlsur`; `xtgee` with a fixed negative binomial α; `mtreatreg`; `rcal`, `qvf` and `cme`
(SIMEX is run with `sp.simex` for illustration but not compared: Stata's `simex` is not
installed). Also left out: bootstrap and jackknife standard errors (different random draws;
the Poisson–gamma random-effects models of Chapter 9 are compared with Stata's default
standard errors instead), the Monte Carlo of Table 6.18, `countfit`, tabulations and graphs.

Added with StatsPAI 1.48.0: `vce(opg)` for `poisson`, `glm` and `nbreg`, `margins, eyex(*)`
and the NB2 QGPMLE `glm, family(nbinomial a)` (Chapter 3); the intercept-only ordered probit
(Chapter 6); the Poisson–gamma random-effects model `xtpoisson, re` with its correlated and
dynamic versions (`sp.xtpoisson`, Chapter 9).

## Data

```bash
pip install -r ../../requirements.txt
python racd_data.py      # downloads the data once into ~/.cache/racd-data
```

```python
from racd_data import read
df = read("racd03data")
```

The authors publish the programs, output and data of every chapter as one zip file,
`racd2_june072013.zip`, on <https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html>.
[`racd_data.py`](racd_data.py) downloads it and keeps the 12 Stata data sets. Stata value labels
are not applied unless `read(name, labels=True)`.

| Data set | Chapters | Source | Rows × columns |
|---|---|---|---|
| `racd01asthmadata` | 1 | asthma | 1,461 × 24 |
| `racd03data` | 1, 3, 8 | doctor visits, Cameron and Trivedi (1986) | 5,190 × 20 |
| `racd05data` | 5 | takeover bids, Jaggia and Thosar (1993) | 126 × 14 |
| `racd06data1healthcare` | 6.1, 6.3, 8 | Deb and Trivedi (1997) | 4,406 × 22 |
| `racd06data2rectrips` | 1, 6.1, 6.4 | recreational trips, Sellar, Stoll and Chavas (1985) | 659 × 8 |
| `racd06data3fertilityswiss` | 6.1, 6.5 | fertility, Switzerland | 1,878 × 31 |
| `racd06data4fertilitybritish` | 1, 6.1, 6.5 | fertility, Britain | 6,782 × 29 |
| `racd07data1strikes` | 7 | strikes, Kennan (1985) | 108 × 3 |
| `racd07data2stocktrades` | 7 | stock trades, Jung, Liesenfeld and Richard (2011) | 2,925 × 10 |
| `racd09data` | 4, 9, 11 | patents, Hall, Griliches and Hausman (1986) | 1,730 × 23 |
| `racd10data` | 10 | Deb and Trivedi (2006) | 3,677 × 21 |
| `simresults` | 6.6 | saved simulation results | 2,000 × 11 |

Chapters 12 and 13 generate their data.

## Original code

[`original/`](original/): 27 files — the Stata do-files for Chapters 1–13 (`racd01.do` …
`racd13.do`, `racd06p0`–`p4`, `racd11p2`) and the R programs for Chapters 3–7 and 9–11. The
authors note that Stata was used for most of the book; the R programs are short, except those of
Chapter 3 and Chapter 11 (nonparametric and semiparametric methods). Some do-files need
user-written commands (`fmm`, `countfit`, `mtreatreg`, `rcal`, `simex`, `qvf`, `cme`).

## Gaps

None known in the data.
