# Long & Freese, *Regression Models for Categorical Dependent Variables Using Stata* (3rd edition) — in StatsPAI

<img src="cover.jpg" alt="Cover of Regression Models for Categorical Dependent Variables Using Stata" width="180" align="right">

J. Scott Long and Jeremy Freese, *Regression Models for Categorical
Dependent Variables Using Stata*, 3rd edition (Stata Press, 2014). The
authors' do-files (`spost13_do`) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI), chapter by
chapter, and checked against Stata 18 with SPost13, one number at a time.

**Parity with Stata: 388 of 405 results identical, 7 within 1e-2, 10 differ (each one explained: 3 are StatsPAI bugs, 6 come from StatsPAI refusing zero survey weights or a two-category `ologit` or not reporting a covariance, 1 is perfect prediction).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-long-freese-categorical-dependent-variables-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-long-freese-categorical-dependent-variables-done.md).

## Run it

```bash
pip install statspai jupytext
python lf_data.py                  # downloads the book's 14 data sets once
python ch07_ordinal.py             # or open notebooks/ch07_ordinal.ipynb
```

**Where the data come from.** The SPost web site at Indiana University is
gone. Its 2019 snapshot in the Internet Archive still serves the
`spex_data` and `spost13_do` packages. [`lf_data.py`](lf_data.py)
downloads the data from it into `~/.cache/spost13` (or `$SPOST13_CACHE`),
checks the SHA-256 of each file, and widens Stata's byte and int columns to
int64: `age ** 2` overflows silently in `int8`. The reference runs in
[`stata/`](stata/) read the same cache. The authors' do-files are kept
unchanged in [`original/`](original/).

**SPost in Python.** SPost's `mtable`, `mgen` and `mchange` are front ends
to `margins`, and `fitstat` and `listcoef` are computed from the estimates.
After `logit` and `probit` the scripts use `sp.margins`, `sp.margins_at`,
`sp.predictions`, `sp.avg_comparisons` and `sp.hypotheses`. After `ologit`,
`mlogit` and the count models these are not available or fail (see the
notes), so [`lffit.py`](lffit.py) computes the predicted probabilities and
changes from the StatsPAI estimates and their covariance matrix. Its
classes `Ordinal`, `Multinomial` and `Count` use delta-method standard
errors, as `margins` does. The Stata runs export `mchange`'s `r(table)`
and the `margins` behind each `mtable` / `mgen`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Introduction to Stata, and the tutorial](ch02_stata_basics.py) | [ipynb](notebooks/ch02_stata_basics.ipynb) | [do](stata/ch02.do) | 25/25 ✅ |
| 3 | [Estimation, testing and fit](ch03_estimation_testing.py) | [ipynb](notebooks/ch03_estimation_testing.ipynb) | [do](stata/ch03.do) | 51 ✅ · 3 ❌ |
| 4 | [Methods of interpretation](ch04_interpretation.py) | [ipynb](notebooks/ch04_interpretation.ipynb) | [do](stata/ch04.do) | 60/60 ✅ |
| 5 | [Binary outcomes: estimation, testing and fit](ch05_binary_estimation.py) | [ipynb](notebooks/ch05_binary_estimation.ipynb) | [do](stata/ch05.do) | 30/30 ✅ |
| 6 | [Binary outcomes: interpretation](ch06_binary_interpretation.py) | [ipynb](notebooks/ch06_binary_interpretation.ipynb) | [do](stata/ch06.do) | 55/55 ✅ |
| 7 | [Ordinal outcomes](ch07_ordinal.py) | [ipynb](notebooks/ch07_ordinal.ipynb) | [do](stata/ch07.do) | 55 ✅ · 4 ⚠️ · 5 ❌ |
| 8 | [Nominal outcomes](ch08_nominal.py) | [ipynb](notebooks/ch08_nominal.ipynb) | [do](stata/ch08.do) | 55 ✅ · 2 ⚠️ · 1 ❌ |
| 9 | [Count outcomes](ch09_count.py) | [ipynb](notebooks/ch09_count.ipynb) | [do](stata/ch09.do) | 57 ✅ · 1 ⚠️ · 1 ❌ |

Chapter 1 has no code. The tutorial (`tutorial.do`) is at the end of
Chapter 2, whose results are numbered by the steps of the do-file
(`sec2_1_…` to `sec2_5_…`).

What the differences are:

- `sec3_1_svy`, `_wt`, `_clwt`: the coefficients and standard errors are
  identical; only N differs. `sp.svydesign` refuses zero sampling weights,
  so the design is declared on the 16,862 respondents with positive
  weight. Stata keeps the zero-weight rows in `e(sample)` (18,375).
- `sec7_2_ologit`, `_cut`: `sp.ologit` refuses a two-category outcome;
  Stata's `ologit` fits it and reproduces the logit.
- `sec7_3_college`: perfect prediction. The indicator's coefficient has no
  finite MLE (StatsPAI 34.9, Stata 35.5); the other seven agree to 1e-6.
- `sec7_6_brant`, `_all`: **StatsPAI bug** — `result.brant_test` ignores
  the covariance between the binary logits (income 647.8 against 125.6).
  Brant's test computed by hand from three `sp.logit` fits reproduces Stata.
- `sec7_9_income_marg`, `sec7_9_income` (⚠️): `sp.margins` after `ologit`
  gives standard errors up to 6e-4 off; the delta method on the same
  covariance matrix gives Stata's.
- `sec7_14_gologit`, `sec7_14_ideal12` (⚠️): `sp.gologit`'s standard errors
  for the badly scaled `agesq` are 2.7e-3 off; with `agesq/100` they match.
- `sec8_10_mprobit_party` (❌), `_ll` (⚠️): **StatsPAI bug** — with five
  alternatives `sp.mprobit` maximizes a Halton-simulated likelihood. Its
  exact log likelihood at Stata's estimates is higher (−1962.0988 against
  −1962.1004).
- `sec8_10_asmprobit_ind` (⚠️): Stata's `asmprobit` uses a 150-point
  simulated likelihood; StatsPAI uses quadrature. The log likelihoods
  agree to 2e-5.
- `sec9_4_nb_pr0_mentor`: `sp.nbreg` reports no covariance between the
  coefficients and ln α, so the standard errors of Pr(0) are 2% off.
- `sec9_7_zip` (⚠️): an inflation coefficient of 0.00127 (z = 0.01)
  differs by 2e-6 in absolute terms.

Not ported: `mlogtest, lrcombine` and the constrained `mlogit` (no
constraints in `sp.mlogit`), the IIA tests `mlogtest, hausman` and
`smhsiao`, `slogit`, `rologit` and the unstructured `asmprobit` (no
StatsPAI estimator, or not attempted), `estat mfx` after `asclogit`,
`countfit`, and the `seqlogit` example that the authors left commented
out. Not compared: graphs (redrawn with matplotlib), `list`, `codebook`
and label commands.
