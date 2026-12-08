# Hardin and Hilbe, *Generalized Linear Models and Extensions* — in StatsPAI

<img src="cover.jpg" alt="Cover of Generalized Linear Models and Extensions" width="180" align="right">

James W. Hardin and Joseph M. Hilbe, *Generalized Linear Models and Extensions* (4th ed.,
Stata Press, 2018). <https://www.stata-press.com/books/generalized-linear-models-and-extensions/>
The authors' do-files, chapter by chapter, are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked against Stata 18, one
number at a time.

**Parity with Stata: 156 of 171 results identical, 5 within 1e-2, 7 differ (each one a StatsPAI
problem, explained below), 3 Bayesian posterior means within Monte Carlo error.** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-hardin-hilbe-glm-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-hardin-hilbe-glm-done.md).

## Run it

```bash
pip install -r ../../requirements.txt
python glm4_data.py               # downloads the data once; writes the simulated data sets
python ch12_poisson.py            # or open notebooks/ch12_poisson.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`do chNN.do` from that folder; Chapter 16
needs `gologit2` from SSC). The book's simulated data are drawn in Python by
[`hhsim.py`](hhsim.py), with the book's designs and coefficients and fixed NumPy seeds, and the
Stata runs read the same numbers from CSV: the fitted values differ from the book's printed ones
by sampling noise, but StatsPAI and Stata see identical data.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [GLMs](ch02_glms.py) | [ipynb](notebooks/ch02_glms.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 4 | [Analysis of fit](ch04_analysis_of_fit.py) | [ipynb](notebooks/ch04_analysis_of_fit.ipynb) | [do](stata/ch04.do) | 11/11 ✅ |
| 5 | [The Gaussian family](ch05_gaussian.py) | [ipynb](notebooks/ch05_gaussian.ipynb) | [do](stata/ch05.do) | 5 ✅ · 1 ⚠️ |
| 6 | [The gamma family](ch06_gamma.py) | [ipynb](notebooks/ch06_gamma.ipynb) | [do](stata/ch06.do) | 6 ✅ · 2 ❌ |
| 7 | [The inverse Gaussian family](ch07_inverse_gaussian.py) | [ipynb](notebooks/ch07_inverse_gaussian.ipynb) | [do](stata/ch07.do) | 3 ✅ · 2 ❌ |
| 9 | [The binomial–logit family](ch09_binomial_logit.py) | [ipynb](notebooks/ch09_binomial_logit.ipynb) | [do](stata/ch09.do) | 11 ✅ · 1 ⚠️ |
| 10 | [The general binomial family](ch10_general_binomial.py) | [ipynb](notebooks/ch10_general_binomial.ipynb) | [do](stata/ch10.do) | 8/8 ✅ |
| 11 | [The problem of overdispersion](ch11_overdispersion.py) | [ipynb](notebooks/ch11_overdispersion.ipynb) | [do](stata/ch11.do) | 9/9 ✅ |
| 12 | [The Poisson family](ch12_poisson.py) | [ipynb](notebooks/ch12_poisson.ipynb) | [do](stata/ch12.do) | 13/13 ✅ |
| 13 | [The negative binomial family](ch13_negative_binomial.py) | [ipynb](notebooks/ch13_negative_binomial.ipynb) | [do](stata/ch13.do) | 5 ✅ · 1 ⚠️ · 1 ❌ |
| 14 | [Other count-data models](ch14_other_count_models.py) | [ipynb](notebooks/ch14_other_count_models.ipynb) | [do](stata/ch14.do) | 27 ✅ · 2 ❌ |
| 15 | [Unordered-response family](ch15_unordered.py) | [ipynb](notebooks/ch15_unordered.ipynb) | [do](stata/ch15.do) | 17/17 ✅ |
| 16 | [The ordered-response family](ch16_ordered.py) | [ipynb](notebooks/ch16_ordered.ipynb) | [do](stata/ch16.do) | 12 ✅ · 2 ⚠️ |
| 17 | [Extending the likelihood (quasi-likelihood)](ch17_quasi_likelihood.py) | [ipynb](notebooks/ch17_quasi_likelihood.ipynb) | [do](stata/ch17.do) | 4/4 ✅ |
| 18 | [Clustered data](ch18_clustered.py) | [ipynb](notebooks/ch18_clustered.ipynb) | [do](stata/ch18.do) | 9/9 ✅ |
| 19 | [Bivariate and multivariate models](ch19_bivariate.py) | [ipynb](notebooks/ch19_bivariate.ipynb) | [do](stata/ch19.do) | 2/2 ✅ |
| 20 | [Bayesian GLMs](ch20_bayesian.py) | [ipynb](notebooks/ch20_bayesian.ipynb) | [do](stata/ch20.do) | 3 ✅ · 3 🎲 |
| 22 | [Data synthesis](ch22_data_synthesis.py) | [ipynb](notebooks/ch22_data_synthesis.ipynb) | [do](stata/ch22.do) | 7/7 ✅ |

Chapters 1, 3 (estimation algorithms), 8 (the binomial family, introduction) and 21
(user-written programs) have no examples in the do-files and are not covered.

What the differences are:

- ❌ `ex7_5`, `ex7_6_canonical`: **StatsPAI difference** — `sp.glm(family="inverse_gaussian")`
  uses the link 1/μ as its default; the canonical link is 1/μ² (Stata, R), and `link="power"`
  takes no exponent, so the canonical-link model cannot be fitted.
- ❌ `ex6_2_irls`, `ex6_3`: **StatsPAI difference** — with frequency weights StatsPAI 1.47.0 counts
  the 123 rows, not the 8,942 claims, in N and in the dispersion's degrees of freedom; standard
  errors 9.1 times Stata's. Fixed on StatsPAI main.
- ❌ `ex13_4_glm`, ⚠️ `ex13_4_sim`: **StatsPAI difference** — the negative binomial GLM stops short
  of the maximum (α agrees; coefficients up to 1.5% off, log likelihood lower than Stata's).
- ❌ `ex14_13_nbreg`, `ex14_13_nbreg_alpha`: **StatsPAI difference** — `sp.nbreg` fails with
  "SVD did not converge" on very overdispersed simulated counts; Stata's `nbreg` converges.
- ⚠️ `ex16_7_gologit`, `ex16_7_ppo`: coefficients match; StatsPAI 1.47.0's `sp.gologit` standard
  errors are up to 0.2% off with price (in dollars) among the regressors. Fixed on StatsPAI main.
- ⚠️ `ex5_9_lognormal`, `ex9_6_linear`: coefficients, standard errors and deviance match;
  StatsPAI's Gaussian log likelihood uses deviance/(N − k), Stata's deviance/N.
- 🎲 `ex20_*`: StatsPAI's and Stata's samplers draw different numbers; posterior means agree
  within three Monte Carlo standard errors of their difference.

Not covered (no StatsPAI counterpart; listed in the notes on StatsPAI): the log-log link is
fitted as the complementary log-log model of 1 − y; fixed-α and canonical-link negative binomial
GLMs; Tweedie and user-defined variance functions (`binsq`); linear constraints in `glm`;
zero-truncated NB, generalized Poisson, `gnbreg`, NB-P, Famoye, Waring, PIG, censored and heaped
count models, `qcount`, NB finite mixtures; `oglm` links, `ocratio`, the Brant test; the gamma
random-effects and population-averaged (with exposure) Poisson panel models; `gsem`; `simex`;
the bivariate count models of Chapter 19 (only the univariate Poisson starting fits are
compared); Cauchy priors and user-written likelihood evaluators in Chapter 20; Stata's
`rejectsample` and `drawnorm`-based draws; Monte Carlo AIC comparisons; plots. Each chapter
script lists its own uncovered examples.

## Where the StatsPAI code needed care

| Stata | StatsPAI | Why |
|---|---|---|
| `glm ..., irls` | `sp.glm(..., information="expected")` | IRLS reports expected-information (EIM) standard errors |
| `glm ..., link(loglog)` | `sp.glm` of 1 − y with `link="cloglog"`, coefficients negated | no log-log link |
| `tpoisson y x if y>0` | count part of `sp.hurdle("y ~ x", data=d)` | the hurdle likelihood separates |
| `xtpoisson, fe exposure()` | Poisson GLM with `C(ship)` dummies | same estimates; `sp.fepois` needs pyfixest |
| `xtpoisson, re normal` | `sp.mepoisson(..., nAGQ=12)`, variance → log variance | Stata reports `/lnsig2u` |
| `mlogit y x` with two outcomes | `sp.logit` | `sp.mlogit` needs three outcomes |
| `mlogit ..., base(4)` | `sp.mlogit(..., base=3)` | `base` is a position among the sorted outcomes |
| `mprobit y x` | `sp.mprobit` on long data, `correlation="independent", stddev="homoskedastic"` | `sp.mprobit` is `cmmprobit`-style |
| `glm ..., family(gamma)` log likelihood | not compared | Stata's gamma and inverse Gaussian `e(ll)` is the φ = 1 kernel |
| Stata `glm` defaults | `tolerance(1e-12) ltolerance(1e-14)` (`ltolerance(1e-12)` with `irls`) | Stata's default stopping rule stops short |

## Data

```bash
pip install -r ../../requirements.txt
python glm4_data.py      # downloads the data once into ~/.cache/glm4-data (or $GLM4_CACHE)
```

```python
from glm4_data import read
df = read("medpar")
```

Stata Press publishes the book's data sets and do-files as one zip file on the support page,
<https://www.stata-press.com/data/glmext4.html> (`glme4.zip`, the files of `net get glme4`).
[`glm4_data.py`](glm4_data.py) downloads it and keeps the 19 data sets and `beta.txt` (read as a
tab-separated table). The do-files also load four of Stata's own example data sets (`auto`,
`cancer`, `oxygen`, `ships`); they come from Stata Press's copy for Stata 18,
<https://www.stata-press.com/data/r18/>. Stata value labels are not applied unless
`read(name, labels=True)`.

| Data set | Rows × columns |
|---|---|
| `accident` | 90 × 3 |
| `azdrg112` | 1,798 × 9 |
| `beta` | 315 × 14 |
| `claims` | 128 × 8 |
| `corrcounts` | 1,000 × 16 |
| `doll` | 10 × 9 |
| `edreligion` | 601 × 5 |
| `eec` | 16 × 11 |
| `heart` | 5,153 × 11 |
| `heart01` | 5,388 × 12 |
| `lbw` | 189 × 14 |
| `medpar` | 1,495 × 10 |
| `medpar1` | 3,676 × 3 |
| `medparc` | 1,495 × 12 |
| `rwm1984` | 3,874 × 15 |
| `rwm5panel` | 8,000 × 17 |
| `tbl19-2` | 840 × 7 |
| `titanic_altered` | 12 × 8 |
| `titanicgrp` | 12 × 5 |
| `warsaw` | 25 × 3 |
| `auto` | 74 × 12 |
| `cancer` | 48 × 8 |
| `oxygen` | 12 × 4 |
| `ships` | 40 × 9 |

## Original code

[`original/`](original/): the 18 do-files of `glme4.zip`, one per topic (`glm.do`, `logit.do`,
`poisson.do`, `negbin.do`, `ordered.do`, `bayes.do`, ...), and `rcal.c`.

## Gaps

None known. Data sets that the do-files create on the fly (`kmax`, `sim_data`) are generated, not
downloaded.
