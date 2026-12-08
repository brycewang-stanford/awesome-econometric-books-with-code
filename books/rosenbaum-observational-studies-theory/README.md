# Rosenbaum, *An Introduction to the Theory of Observational Studies* — in StatsPAI

<img src="cover.jpg" alt="Cover of An Introduction to the Theory of Observational Studies" width="180" align="right">

Paul R. Rosenbaum, *An Introduction to the Theory of Observational Studies*
(Springer Series in Statistics, 2025).
<https://link.springer.com/book/10.1007/978-3-031-90494-3>

The author's R examples (the help pages of his packages iTOS 1.0.3,
weightedRank 0.7.2 and tightenBlock 0.1.8) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. Stata has no command for these
sensitivity analyses: the reference is a Mata port of the author's R
functions, [`stata/itos_setup.do`](stata/itos_setup.do), checked against R
itself.

**Parity with Stata: 43 of 47 examples identical, 4 differ (all four the
conditional test `wgtRankC`: in blocks with ties at the extremes
StatsPAI follows the author's other function, `gwgtRankC`).** Full report: [`parity/PARITY.md`](parity/PARITY.md); notes
on StatsPAI (in Chinese):
[`StatsPAI问题汇总-rosenbaum-observational-studies-theory-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-rosenbaum-observational-studies-theory-done.md).

## Run it

```bash
pip install statspai jupytext rdata
python itos_data.py                  # downloads the data once, writes CSV copies
python ch08_weighted_rank.py         # or open notebooks/ch08_weighted_rank.ipynb
```

The do-files in [`stata/`](stata/) read the CSV copies (run
`python itos_data.py` first); `stata/ch04.do` also reads the matched sample
that `ch04_elementary_match.py` writes to the cache (`derived/match43.csv`),
so run that script before it.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 4 | [An elementary match (Section 4.3, Table 4.3)](ch04_elementary_match.py) | [ipynb](notebooks/ch04_elementary_match.ipynb) | [do](stata/ch04.do) | 3/3 ✅ |
| 5 | [Two distances: pairing and balancing (Section 5.4)](ch05_two_criteria_matching.py) | [ipynb](notebooks/ch05_two_criteria_matching.ipynb) | [do](stata/ch05.do) | 5/5 ✅ |
| 6 | [Is the matched sample balanced? (`evalBal`)](ch06_balance.py) | [ipynb](notebooks/ch06_balance.ipynb) | [do](stata/ch06.do) | 4/4 ✅ |
| 8 | [Weighted rank statistics (Table 8.1)](ch08_weighted_rank.py) | [ipynb](notebooks/ch08_weighted_rank.ipynb) | [do](stata/ch08.do) | 15 ✅ · 4 ❌ |
| 12 | [An unaffected outcome; tightening blocks](ch12_negative_control.py) | [ipynb](notebooks/ch12_negative_control.ipynb) | [do](stata/ch12.do) | 1/1 ✅ |
| 13 | [Two control groups, evidence factors (Tables 13.2–13.3)](ch13_evidence_factors.py) | [ipynb](notebooks/ch13_evidence_factors.ipynb) | [do](stata/ch13.do) | 15/15 ✅ |

The help pages name the book's Section 4.3, Section 5.4, Table 8.1,
Chapter 12 and Tables 13.2–13.3. They do not say where the balance check
(`evalBal`), `noether` or `tighten` appear in the book; those examples are
placed in chapters 6, 8 and 12 and the numbers there are this port's
choice.

Each example is a set of named numbers (p-values, deviates, statistics,
expectations, variances, counts, cells of a distance matrix). StatsPAI
reports the weighted rank statistic, its expectation and its variance as
sums over blocks; the author's R functions report means (divided by the
number of blocks I, the variance by I²). The do-files write StatsPAI's
scale; the p-values and deviates do not depend on it.

What the differences are:

- ❌ `ex8_5_c665`, `ex8_5_c624`, `ex8_5_c528`, `ex8_5_c49`: **StatsPAI
  difference (a convention)** — `sp.weighted_rank(..., conditional=True)`
  against `wgtRankC`, the function of the book's example (p 0.0511 against
  0.0500 for u878 at Γ = 6.65). `wgtRankC` scores the individuals at a
  block's maximum and minimum by their within-block average ranks, so a
  block whose extremes are tied counts for less; StatsPAI scores the
  maximum 1 and the minimum 0, as the author's general function
  `gwgtRankC` does (StatsPAI equals `gwgtRankC`: p 0.0511478). On the 665
  blocks without ties at the extremes all agree (`ex8_5_notie` ✅).

Other choices:

- **Section 4.3's match is not unique.** R (`makematch`) and StatsPAI
  (`sp.two_criteria_match`) both reach the minimum cost, 0, with different
  controls. Table 4.3 is computed on StatsPAI's match in both StatsPAI and
  Stata; R's p-values on its own match are in the notes.
- **R's matching costs are integers.** `makematch` passes the costs to the
  solver through `rcbalance::callrelax`, which applies `as.integer()`.
  StatsPAI minimizes the exact costs. Rebuilding the B–N half of `bingeM`,
  StatsPAI's match costs 268.1 on the exact costs against 299.1 for the
  published one; with the costs truncated, both cost 153. The rebuilt
  match is printed, not compared.
- **Random numbers.** `noether`'s data and `evalBal`'s simulated
  experiments use R's generator. Noether's draws come from NumPy and Stata
  reads the same draws; the simulated balance counts are printed, not
  compared (R's are in the notes).
- **Wilcoxon signed-rank tests** (`aBP`) are compared with Stata's
  `signrank` (normal approximation without continuity correction);
  R's `wilcox.test` adds the correction.
- **The distance matrices of Chapter 5** come from StatsPAI's internal
  `rank_mahalanobis` and `_term_cost`: StatsPAI does not export them.

## Not covered

- The conditional test with two treated individuals per block
  (`gwgtRankC` on `Peri24and15`) is run and printed, not compared: the
  Mata port handles one treated individual per block. StatsPAI's p-values
  equal R's to 1e-12 (notes of `ex8_7_peri_u`).
- The `PeriND` example (tables of within-block ranges) and rebuilding
  `Peri24and15`/`PeriND` from `aamatch::PeriMatched` by non-bipartite
  matching (`nbpMatching`; the input data are not downloaded).
- The informed sensitivity analysis of the mercury outcome (package
  informedSen, not in `original/`).
- Huber M-estimates of location (`MASS::huber`, help page of `aHDLt`):
  StatsPAI has none.
- The Hodges–Lehmann estimates and intervals of `wilcox.test(conf.int=TRUE)`
  on `aBP` are printed next to R's (`sp.rosenbaum_bounds(...,
  estimates=True)`), not compared: Stata has no command for them.
- The B–P half of `bingeM` (it needs `controlcosts` and the three-group
  assembly), the later `tighten` examples (differential comparisons with
  `subset=`), `stepSolve`, and every boxplot.
- `wgtRankCI` is run and printed (it matches R) but not compared: no
  Stata reference.

## Data

```bash
pip install -r ../../requirements.txt
python itos_data.py      # downloads the data once into ~/.cache/itos-data (or $ITOS_CACHE)
                         # and writes CSV copies there for the Stata runs
```

```python
from itos_data import read
df = read("bingeM")
```

The book's data are in the author's R package
[iTOS](https://cran.r-project.org/package=iTOS). The book also uses two other
packages of his, [weightedRank](https://cran.r-project.org/package=weightedRank)
and [tightenBlock](https://cran.r-project.org/package=tightenBlock), which carry
more of its data. [`itos_data.py`](itos_data.py) downloads the packages'
`data/*.rda` files from the CRAN mirror on GitHub, pinned to iTOS 1.0.3,
weightedRank 0.7.2 and tightenBlock 0.1.8, and reads them with `rdata` (no R
needed). Total download: about 0.5 MB.

| Data set | Package | Contents | Rows × cols |
|---|---|---|---|
| `aHDL` | iTOS | Alcohol and HDL cholesterol (NHANES 2013–2016, 406 matched sets of 4) | 1,624 × 11 |
| `binge` | iTOS | Binge drinking and high blood pressure, unmatched | 4,627 × 17 |
| `bingeM` | iTOS | The same, matched with two control groups (built from `binge` by `makematch()`) | 618 × 20 |
| `aBP` | weightedRank | Binge drinking and blood pressure | 621 × 13 |
| `aHDLe` | weightedRank | HDL cholesterol and light daily alcohol, 2013–2020 | 2,888 × 10 |
| `Peri24and15` | weightedRank | Periodontal disease and smoking in a mixed block design | 3,489 × 21 |
| `PeriND` | weightedRank | New designs for the periodontal disease and smoking study | 3,489 × 19 |
| `aHDLt` | tightenBlock | Alcohol and HDL cholesterol (tightenBlock's version) | 1,624 × 14 |

## Original code

[`original/`](original/) holds the three packages' R functions (`R/`) and help
pages (`man/`), 78 files in all. The book's analyses are the `\examples`
sections of the help pages, e.g. `iTOS/man/makematch.Rd`. GPL-2, the
packages' licence.

## Gaps

- The book's printed code and the package examples are not one-to-one; the
  chapter of the examples whose help page does not cite the book is this
  port's choice (see above).
- Matching reproduces R's cost but not always R's matched sets: the optima
  are not unique, and R rounds the costs down to integers (see above).
