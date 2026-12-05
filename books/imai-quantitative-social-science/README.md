# Imai, *Quantitative Social Science: An Introduction* — in StatsPAI

<img src="cover.jpg" alt="Cover of Quantitative Social Science" width="180" align="right">

Kosuke Imai, *Quantitative Social Science: An Introduction* (Princeton
University Press, 2017; a Stata edition with Lori D. Bougher, 2021). The
book's R code and data are in the author's repository
[github.com/kosukeimai/qss](https://github.com/kosukeimai/qss) (GPL),
used here at commit `3d6144d`. Here the R code of every chapter that
produces a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: 182 of 183 results identical, 1 within 1e-3.** The ⚠️
is a sample size from `sp.power_two_proportions`, which rounds the total
up where Stata rounds each group up (1,163 against 1,164; Chapter 7).
Compared: means, proportions and tables, R's `summary()` and quantiles,
t tests (Student, Welch, one-sample), z and proportion tests, Fisher's
exact test, power and sample size, regression coefficients and standard
errors (classical and clustered), predictions and their intervals,
`lincom`, correlations, k-means centers, leave-one-out cross-validation,
network centralities, and every simulation (on shared draws). Full
report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-imai-quantitative-social-science-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-imai-quantitative-social-science-done.md).

## Run it

```bash
pip install statspai jupytext scikit-learn
python qss_data.py              # downloads the data once (about 55 MB)
python ch04_prediction.py       # or open notebooks/ch04_prediction.ipynb
```

**Where the data come from.** No R is needed. [`qss_data.py`](qss_data.py)
downloads the CSV files (and the 85 *Federalist Papers*) from the book's
repository at the fixed commit into `~/.cache/qss-data` (or `$QSS_CACHE`)
and reads them as R's `read.csv()` does (`"NA"` is missing in text and
number columns alike). The do-files in [`stata/`](stata/) read the same
cache with [`qssimport.ado`](stata/qssimport.ado), which applies the same
rule. Scripts with simulations write their draws to `<cache>/sim/`, and
the do-files read those draws, so both programs use the same random
numbers; run a chapter script before its do-file. The book's R sources are
in [`original/`](original/).

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Introduction](ch01_introduction.py) | arithmetic, vectors, functions, world population data | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 9/9 ✅ |
| 2 | [Causality](ch02_causality.py) | résumé experiment, social pressure, minimum wage: difference in means, before–after, difference-in-differences | [ipynb](notebooks/ch02_causality.ipynb) | [do](stata/ch02.do) | 27/27 ✅ |
| 3 | [Measurement](ch03_measurement.py) | Afghanistan survey, missing data, list experiment, polarization in Congress, Gini correlation, k-means | [ipynb](notebooks/ch03_measurement.ipynb) | [do](stata/ch03.do) | 21/21 ✅ |
| 4 | [Prediction](ch04_prediction.py) | poll predictions, facial competence, regression towards the mean, Florida, women politicians, heterogeneous effects, RD for British MPs | [ipynb](notebooks/ch04_prediction.ipynb) | [do](stata/ch04.do) | 38/38 ✅ |
| 5 | [Discovery](ch05_discovery.py) | *Federalist Papers* authorship and cross-validation, Florentine and Twitter networks: degree, closeness, betweenness, PageRank | [ipynb](notebooks/ch05_discovery.ipynb) | [do](stata/ch05.do) | 17/17 ✅ |
| 6 | [Probability](ch06_probability.py) | birthday problem, Florida voters, Monty Hall, race from surname and residence (Bayes), distributions, electoral-college simulation, LLN, CLT | [ipynb](notebooks/ch06_probability.ipynb) | [do](stata/ch06.do) | 32/32 ✅ |
| 7 | [Uncertainty](ch07_uncertainty.py) | sampling distributions, standard errors and CIs by simulation, polls, STAR, tea tasting and Fisher's test, z / t / proportion tests, power, regression inference | [ipynb](notebooks/ch07_uncertainty.ipynb) | [do](stata/ch07.do) | 38/39 ✅ · 1 ⚠️ |

**How the numbers compare with the book's.** The scripts follow the book's
R code, and the Python results reproduce the book's printed numbers except
for simulations (see below). Where R's defaults have no direct counterpart,
the chapter says so:

- R's `summary()` and `quantile()` use type-7 quantiles:
  `sp.sumstats(percentile_method="linear")` here, and the book-local
  [`pq7.ado`](stata/pq7.ado) / [`psumr.ado`](stata/psumr.ado) in Stata
  (whose `summarize, detail` uses another rule).
- R's `prop.test()` applies a continuity correction by default; StatsPAI's
  `sp.prtest` (like Stata's `prtest`) does not. The uncorrected test is
  compared with `sp.prtest` and its Wilson interval with `sp.ci`; the
  corrected statistic and interval are computed by R's formulas in both
  programs (Chapter 7).
- igraph's `closeness()` is 1 / (sum of distances to the nodes reached);
  `sp.closeness_centrality` applies the Wasserman–Faust correction. The
  book's undirected betweenness of the Twitter network counts a mutual
  follow twice. Stata has no network commands: the do-file computes the
  same quantities in Mata, and Chapter 5 shows how they relate to the
  book's.
- k-means in R starts from random centers; both programs here start from
  the first *k* observations (scikit-learn, as StatsPAI has no k-means;
  Stata `cluster kmeans, start(firstk)`).
- **Simulations.** R's `sample()`, `rnorm()`, `rbinom()` cannot be
  reproduced in Python or Stata. Each simulation draws once in Python with
  a fixed seed and Stata reads the same draws, so the simulated numbers
  agree exactly but differ from the book's printed ones by sampling noise.
- **Left out**, with reasons in the chapters: the Chapter 5 text-mining
  steps that need a stemmer and random starts (tf-idf, k-means of essays,
  word clouds) and the maps of Section 5.3, which compute nothing; the
  *Federalist* word frequencies are made in Python (they reproduce the
  book's table to every printed digit) and read by Stata.
