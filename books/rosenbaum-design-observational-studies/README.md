# Rosenbaum, *Design of Observational Studies* — in StatsPAI

<img src="cover.jpg" alt="Cover of Design of Observational Studies" width="180" align="right">

Paul R. Rosenbaum, *Design of Observational Studies* (2nd ed., Springer
Series in Statistics, 2020).
<https://link.springer.com/book/10.1007/978-3-030-46405-9>. The examples of
the author's R package DOS2 (the `\examples` sections of its help pages,
which reproduce the book's tables) are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata: all 52 compared results identical (52 ✅ · 0 ⚠️ · 0 ❌).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-rosenbaum-design-observational-studies-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-rosenbaum-design-observational-studies-done.md).
The porting plan is in [`PORTING.md`](PORTING.md).

Stata has no command for most of Rosenbaum's sensitivity analyses, so the
reference side is `rbounds` (SSC) for Wilcoxon's signed-rank bound and the
Hodges–Lehmann estimates, and short Mata programs in [`stata/`](stata/) for
the rest (the U-statistic bound in large-sample form, the separable bound,
stratified permutation moments, the DOS2 distance matrices). Every bound
was also checked against R (DOS2, sensitivitymult, sensitivitymv,
senstrat); the R values are quoted in the scripts.

## Run it

```bash
pip install statspai jupytext
python dos_data.py                 # downloads the data once; also writes the CSV files the do-files read
python ch03_sensitivity_pairs.py   # or open notebooks/ch03_sensitivity_pairs.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch03.do`);
run `python dos_data.py` first. They need `rbounds` (SSC) and the repository's
`tools/stata` helpers.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [The NSW experiment: signed-rank test, Hodges–Lehmann estimate](ch02_nsw_experiment.py) | [ipynb](notebooks/ch02_nsw_experiment.ipynb) | [do](stata/ch02.do) | 5/5 ✅ |
| 3 | [Sensitivity analysis for matched pairs; amplification](ch03_sensitivity_pairs.py) | [ipynb](notebooks/ch03_sensitivity_pairs.ipynb) | [do](stata/ch03.do) | 6/6 ✅ |
| 5 | [Design devices: Maimonides' rule, doses, coherence](ch05_devices.py) | [ipynb](notebooks/ch05_devices.ipynb) | [do](stata/ch05.do) | 4/4 ✅ |
| 9, 11 | [Distance matrices: Mahalanobis, rank-based, calipers, almost-exact, fine balance](ch09_distance.py) | [ipynb](notebooks/ch09_distance.ipynb) | [do](stata/ch09.do) | 8/8 ✅ |
| 14 | [A matched comparison: Dynarski's college aid](ch14_dynarski.py) | [ipynb](notebooks/ch14_dynarski.ipynb) | [do](stata/ch14.do) | 4/4 ✅ |
| 17, 19.2 | [DNA adducts (schoket), lead; U-statistics](ch17_schoket_lead.py) | [ipynb](notebooks/ch17_schoket_lead.ipynb) | [do](stata/ch17.do) | 10/10 ✅ |
| 19.2 | [U-statistics in large studies: homocysteine, periodontal disease](ch19_ustat_mstat.py) | [ipynb](notebooks/ch19_ustat_mstat.ipynb) | [do](stata/ch19.do) | 9/9 ✅ |
| 20 | [Evidence factors: tannery workers, antineoplastic drugs](ch20_evidence_factors.py) | [ipynb](notebooks/ch20_evidence_factors.ipynb) | [do](stata/ch20.do) | 6/6 ✅ |

The help pages name the chapters (Ch. 2, 3, 5, 9, 11, 14, 17, 19.2, 20);
`hcyst` and `periodontal` reproduce papers that use the U-statistics of
Section 19.2, so they sit with it. Example ids follow the book's sections
where the help page gives one; in chapter 20, `ex20_1` is the tannery study
and `ex20_2` the antineoplastic one.

What to know about the comparisons:

- **U-statistics (`senU`).** `sp.weighted_rank(phi=(m, m1, m2))` uses the
  large-sample scores, equal to R `senU(exact=FALSE)` to 1e-15, which is
  what R uses for more than 50 pairs (hcyst, periodontal: the book's
  numbers). For the small studies (schoket, 25 pairs; lead, 33) the book
  prints R's exact-score values, which StatsPAI cannot compute; the
  comparison there is with the large-sample formula in Mata, and the
  book's values are listed next to StatsPAI's in the notes (**StatsPAI
  problem**, a missing option).
- **Unbounded intervals.** For the 12 long-exposure pairs of Table 5.5 no
  shift is rejected at Γ = 3.3, so the 95% interval is the whole line;
  `rbounds` writes ±99, while `sp.rosenbaum_bounds` returns finite limits
  −5.84 and 10.68 without a warning (**StatsPAI problem**). Those two
  numbers are not compared.
- **`rbounds` precision.** `rbounds` ranks |d| stored as float for its test
  statistic, which ties two pairs of distinct differences in the
  periodontal data and moves its bound at Γ = 2.76 to 0.049280 (R and
  StatsPAI: 0.049259); that bound is compared with a double-precision
  computation ([`psenw.ado`](stata/psenw.ado)) instead. `rbounds` also
  loses all digits of bounds below 1e-12; those are not compared.
- **Hodges–Lehmann estimates** follow `rbounds`' definition (the median of
  the Walsh averages, Pratt zeros); R's `wilcox.test` gives slightly
  different values (10.49999 against 10.25 for lead) and drops zeros.
- **Aligned ranks** for the antineoplastic example are built in NumPy
  (stratum median removed, as `senstrat::hodgeslehmann` does), because
  `score="aligned_rank"` removes the stratum mean.

**Not covered:**

- the exact signed-rank bound `senWilcoxExact` and its interval (Section
  3.9, Table 3.3), and the exact-score U-statistics (R values quoted);
- coherence with chosen weights and the Scheffé correction (`cohere`,
  Table 5.3); `planScheffe` is shown in SciPy only;
- the optimal matches themselves (`optmatch::pairmatch` / `fullmatch` on
  these distance matrices, Sections 9.5, 14.6, Table 14.5):
  `sp.optimal_match` takes covariates, not a distance matrix;
- Huber M-statistics (`senm`, `senmCI`, `senmv`; hcyst, periodontal,
  tannery, frontseat), the cross-cut test (`crosscut`), the Taylor bounds
  of `senstrat` at Γ > 1 (printed, no Stata counterpart);
- boxplots, quantile plots and `crosscutplot`.

## Data

```bash
pip install -r ../../requirements.txt
python dos_data.py       # downloads the data once into ~/.cache/dos-data (or $DOS_CACHE)
                         # and writes csv/<name>.csv there for the do-files
```

```python
from dos_data import read
df = read("NSW")
```

The data are in the author's R package
[DOS2](https://cran.r-project.org/package=DOS2), "Design of Observational
Studies, Companion to the Second Edition". [`dos_data.py`](dos_data.py)
downloads its `data/*.rda` files from the CRAN mirror on GitHub, pinned to
version 0.5.2, and reads them with `rdata` (no R needed). Total download:
about 0.2 MB.

| Data set | Contents | Rows × cols |
|---|---|---|
| `NSW` | National Supported Work randomized experiment | 370 × 11 |
| `angristlavy` | Class size and academic performance: Maimonides' rule | 172 × 9 |
| `antineoplastic` | Biomonitoring of workers exposed to antineoplastic drugs | 59 × 9 |
| `costa` | Welding and DNA-protein crosslinks | 47 × 6 |
| `dynarski` | A natural experiment concerning subsidized college education | 2,820 × 10 |
| `frontseat` | Safety belts in vehicle crashes | 17,014 × 7 |
| `hcyst` | Homocysteine and smoking | 1,644 × 13 |
| `lead` | Lead in children | 33 × 6 |
| `periodontal` | Smoking and periodontal disease | 882 × 12 |
| `pinto` | Welding and DNA-protein crosslinks | 44 × 7 |
| `schoket` | DNA damage in aluminum production workers | 25 × 9 |
| `tannery` | DNA damage among tannery workers | 30 × 4 |
| `teeth` | Smoking and periodontal disease | 882 × 5 |
| `werfel` | Welding fumes and DNA damage | 39 × 6 |

## Original code

[`original/`](original/) holds the package's R functions (`R/`: sensitivity
analyses `senWilcox`, `senU`, matching helpers, `planScheffe`, ...) and its
help pages (`man/`), 38 files. The `\examples` sections of the help pages run
the book's examples on the data above. GPL-2, the package's licence.

## Gaps

- Rosenbaum's sensitivity analyses (`senWilcox`, `senU`, `cohere`) have no
  Stata command apart from `rbounds` for `senWilcox`; the Stata reference
  uses Mata for the others, and the R values are quoted in the scripts.
