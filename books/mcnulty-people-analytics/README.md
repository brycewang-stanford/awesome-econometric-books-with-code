# McNulty, *Handbook of Regression Modeling in People Analytics* — data and original code

<img src="cover.jpg" alt="Cover of Handbook of Regression Modeling in People Analytics" width="180" align="right">

Keith McNulty, *Handbook of Regression Modeling in People Analytics: With
Examples in R and Python* (2nd ed., Chapman & Hall/CRC).
Free online: <https://peopleanalytics-regression-book.org/>

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python hrpa_data.py      # downloads the data once into ~/.cache/hrpa-data
```

```python
from hrpa_data import read
df = read("salespeople")
```

The book reads its data from `https://peopleanalytics-regression-book.org/data/`,
which is the `data/` folder of the second edition's source repository,
[keithmcnulty/regression-handbook-2nd-edition](https://github.com/keithmcnulty/regression-handbook-2nd-edition).
[`hrpa_data.py`](hrpa_data.py) downloads that folder, pinned to commit
`7c01bc8`, and reads each file as the book's R code does (`read.csv`;
`read.delim` for `Galton`). Total download: about 1.3 MB. The same data sets
are also in the CRAN package
[peopleanalyticsdata](https://cran.r-project.org/package=peopleanalyticsdata) (MIT).

| Data set | Chapters (source files) that read it | Rows × cols |
|---|---|---|
| `Galton` | linear_regression | 898 × 6 |
| `salespeople` | basic_r, primer_stats, binomial_logistic_regression, bayesian_inference, other_bayesian_regression | 351 × 4 |
| `ugtests` | basic_r, linear_regression, bayesian_inference, bayesian_linear_regression | 975 × 4 |
| `charity_donation` | primer_stats, binomial_logistic_regression | 354 × 8 |
| `sociological_data` | linear_regression | 2,618 × 9 |
| `health_insurance` | multinomial_regression, other_bayesian_regression | 1,453 × 6 |
| `managers` | ordinal_regression | 571 × 13 |
| `soccer` | ordinal_regression, other_bayesian_regression | 2,291 × 7 |
| `absenteeism` | poisson_nb, other_bayesian_regression | 865 × 4 |
| `complaints` | poisson_nb | 376 × 7 |
| `employee_survey` | hierarchical_data | 2,833 × 14 |
| `politics_survey` | hierarchical_data | 2,108 × 23 |
| `speed_dating` | hierarchical_data, other_bayesian_regression | 8,378 × 11 |
| `job_retention` | survival_analysis, other_bayesian_regression | 3,770 × 7 |
| `selection` | causal_inference | 70 × 5 |
| `employee_performance`, `graduates`, `learning`, `promotion`, `recruiting` | further (exercises) | |
| `departure_dates`, `survey_responses` | in the folder; no chapter reads them | |

## Original code

[`original/`](original/), 22 files: the second edition's Quarto source, one
`.qmd` per chapter with the R and Python code of the examples in its chunks;
`_quarto-html.yml` gives the chapter order and `requirements.txt` the Python
packages. The repository has no licence file; the book's site licenses the
online version under CC BY-NC-SA 4.0.

## Gaps

- The Bayesian chapters (bayesian_inference, bayesian_linear_regression,
  other_bayesian_regression) use brms/Stan and PyMC; Stata's `bayes:` prefix
  uses a different sampler, so they can be compared only up to Monte Carlo
  error.
