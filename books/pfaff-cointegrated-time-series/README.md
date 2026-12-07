# Pfaff, *Analysis of Integrated and Cointegrated Time Series with R* — data and original code

<img src="cover.jpg" alt="Cover of Analysis of Integrated and Cointegrated Time Series with R" width="180" align="right">

Bernhard Pfaff, *Analysis of Integrated and Cointegrated Time Series with R*
(2nd ed., Springer, 2008).
[Publisher's page](https://link.springer.com/book/10.1007/978-0-387-75967-8)
· R packages [urca](https://cran.r-project.org/package=urca) and
[vars](https://cran.r-project.org/package=vars)

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python urca_data.py      # downloads the data once into ~/.cache/urca-data
```

```python
from urca_data import read
nporg = read("nporg")        # Nelson-Plosser macroeconomic series, annual
canada = read("Canada")      # quarterly, indexed by R's time (1980.0, 1980.25, ...)
```

**Where the data come from.** The book's data sets are those of the
author's R packages: 15 from urca and `Canada` from vars.
[`urca_data.py`](urca_data.py) downloads their `.rda` files from the GitHub
mirror of CRAN, pinned to the releases urca 1.3-4 and vars 1.6-1, and reads
them with the `rdata` package (no R needed). Time series keep their dates
(index `time`, frequency in `df.attrs["frequency"]`); the `Raotbl*` tables
keep R's row names (`"1953.1"` = 1953 Q1).

| Data set | Listings that load it | Rows × cols |
|---|---|---|
| `npext` | 1-3 | 129 × 15 |
| `Raotbl3` | 5-1, 5-2, 7-1, 7-3 | 99 × 6 |
| `nporg` | 5-3, 5-4, 5-5, 6-2 | 111 × 15 |
| `UKconinc` | 6-3 | 120 × 2 |
| `UKpppuip` | 8-1 | 62 × 7 |
| `denmark` | 8-7 | 55 × 6 |
| `Canada` (vars) | 8-8 | 84 × 4 |
| `Raotbl1`, `Raotbl2`, `Raotbl4`-`Raotbl7`, `UKconsumption`, `ecb`, `finland` | none (shipped with urca) | — |

The other listings simulate their data.

`python urca_data.py` prints every data set with its size.

## Original code

[`original/`](original/): the R code of the book's 51 listings
(`inst/book-ex/Rcode-<chapter>-<listing>.R`: Chapter 1: 4, 2: 11, 3: 4, 4: 4,
5: 5, 6: 3, 7: 3, 8: 17), which the author ships inside urca (release 1.3-4,
GPL >= 2), with urca's licence files.

## Gaps

- The listings also call the R packages `dse1`, `fracdiff`, `forecast`,
  `lmtest`, `tseries` and `uroot`; their data all come from urca and vars.
