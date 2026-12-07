# Cameron, *Analysis of Economics Data* — data and original code

<img src="cover.jpg" alt="Cover of Analysis of Economics Data" width="180" align="right">

A. Colin Cameron, *Analysis of Economics Data: An Introduction to Econometrics* (2022).
<https://cameron.econ.ucdavis.edu/aed/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python aed_data.py      # downloads the data once into ~/.cache/aed-data
```

```python
from aed_data import read
df = read("house")
```

Cameron publishes the data on the book's site: the main text's data sets at
<https://cameron.econ.ucdavis.edu/aed/aeddata.html>, the exercises' at
<https://cameron.econ.ucdavis.edu/aed/aedexercisesdata.html>, and where each came from at
<https://cameron.econ.ucdavis.edu/aed/aeddatasources.html>. [`aed_data.py`](aed_data.py)
downloads them file by file (10 MB). A data set is named by its file name without `AED_` and the
extension, in lower case (`read("house")` reads `AED_HOUSE.DTA`). `psidf3050` is the PSID extract
`AED_psidf3050.dat`, read with the column positions of `AED_psidf3050.sas`. Stata value labels are
not applied unless `read(name, labels=True)`.

Main text (Chapters 1–17), in the order of first use, then the exercises:

| Data set | Rows × columns |
|---|---|
| `house` | 29 × 8 |
| `earnings` | 171 × 4 |
| `realgdppc` | 245 × 12 |
| `healthcategories` | 13 × 4 |
| `fishing` | 1,182 × 17 |
| `monthlyhomesales` | 193 × 9 |
| `cointossmeans` | 400 × 3 |
| `censusagemeans` | 100 × 3 |
| `gasprice` | 32 × 2 |
| `earningsmale` | 191 × 4 |
| `generateddata` | 5 × 4 |
| `generatedregressions` | 400 × 6 |
| `censusregressions` | 400 × 5 |
| `health2009` | 34 × 13 |
| `capm` | 354 × 13 |
| `gdpunemploy` | 59 × 5 |
| `sp500index` | 93 × 3 |
| `api99` | 807 × 17 |
| `cobbdouglas` | 24 × 7 |
| `phillips` | 66 × 14 |
| `autosmpg` | 26,995 × 21 |
| `healthinsexp` | 20,203 × 29 |
| `healthaccess` | 1,071 × 26 |
| `incumbency` | 1,390 × 9 |
| `institutions` | 64 × 35 |
| `psidf3050` | 4,856 × 9 |
| `earnings_complete` | 872 × 45 |
| `democracy` | 131 × 16 |
| `nba` | 286 × 65 |
| `returnstoschooling` | 3,010 × 101 |
| `interestrates` | 397 × 19 |
| `priceearningsratio` | 140 × 4 |
| `ausregwealth` | 517 × 9 |
| `stockindex` | 671 × 5 |
| `gdpaustralia` | 215 × 5 |
| `dietoss` | 400 × 3 |
| `onetwothree` | 400 × 3 |
| `tdist4` | 1,000 × 3 |
| `tdist25` | 1,000 × 3 |
| `naep` | 51 × 5 |
| `kneereplace` | 167 × 6 |
| `spotforward` | 682 × 7 |
| `doctorvisits` | 5,190 × 19 |
| `homepriceindex` | 273 × 25 |
| `anscombe` | 11 × 8 |
| `salarysat` | 876 × 12 |
| `galton` | 928 × 2 |
| `house2015` | 32 × 6 |
| `health2018` | 37 × 12 |
| `electricityprice` | 335 × 9 |
| `advertising` | 200 × 11 |
| `covidfall2020` | 50 × 4 |
| `pharvis` | 27,753 × 12 |
| `surveydata` | 191 × 7 |
| `api2006` | 773 × 7 |
| `electricitypercap` | 30 × 2 |
| `usmanufacturing` | 153 × 9 |

## Original code

[`original/`](original/): 62 files —

- [`R/`](original/R/): the author's R programs, Chapters 1–11, 15, 16;
- [`stata/`](original/stata/): the Stata do-files, Chapters 1–12, 14–17;
- [`gretl/`](original/gretl/): the Gretl scripts, Chapters 1–11, 14–16;
- [`metricsai/`](original/metricsai/): the Python notebooks of Carlos Mendez's metricsAI project
  (<https://github.com/quarcs-lab/metricsai>), which the book's site links to as its Python
  companion — one notebook per chapter (pinned to commit `85e53fb`).

## Gaps

None known.
