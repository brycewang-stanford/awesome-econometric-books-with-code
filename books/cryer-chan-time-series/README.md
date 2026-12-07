# Cryer and Chan, *Time Series Analysis with Applications in R* — data and original code

<img src="cover.jpg" alt="Cover of Time Series Analysis with Applications in R" width="180" align="right">

Jonathan D. Cryer and Kung-Sik Chan, *Time Series Analysis with Applications
in R* (2nd ed., Springer, 2008).
[Authors' book page](https://homepage.stat.uiowa.edu/~kchan/TSA.htm)
· R package [TSA](https://cran.r-project.org/package=TSA)

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python tsa_data.py      # downloads the data once into ~/.cache/tsa-data
```

```python
from tsa_data import read
co2 = read("co2")       # monthly CO2 at Alert, Canada, indexed by R's time (1994.0, 1994.083, ...)
```

**Where the data come from.** The book's data sets are those of the authors'
R package TSA. [`tsa_data.py`](tsa_data.py) downloads its 53 `.rda` files
from the GitHub mirror of CRAN, pinned to release 1.3.1, and reads them with
the `rdata` package (no R needed); time series keep their dates (index
`time`, frequency in `df.attrs["frequency"]`). `hkrate` (Chapter 12), which
is not in the package, comes from Chan's page. The same data are also posted
there as `.dat` text files (`Datasets.zip`), without their dates.

54 data sets. Those the chapter scripts load:

| Ch. | Data sets |
|---:|---|
| 1 | `color`, `hare`, `larain`, `oilfilters`, `tempdub` |
| 2-3 | `rwalk`, `tempdub` |
| 4 | `ar1.s`, `ar2.s`, `ma1.1.s`, `ma1.2.s`, `ma2.s` |
| 5 | `electricity`, `explode.s`, `ima22.s`, `oil.price` |
| 6-9 | `ar1.s`, `ar1.2.s`, `ar2.s`, `arma11.s`, `color`, `hare`, `larain`, `ma1.1.s`, `ma1.2.s`, `ma2.s`, `oil.price`, `rwalk`, `tempdub` |
| 10 | `co2` |
| 11 | `airmiles`, `bluebird`, `boardings`, `co2`, `electricity`, `milk` |
| 12 | `CREF`, `usd.hkd`, `hkrate` |
| 13 | `star` |
| 14 | `euph`, `flow`, `milk`, `robot`, `star`, `tbone` |
| 15 | `spots`, `veilleux` |

The others (`JJ`, `SP`, `airpass`, `beersales`, `bluebirdlite`, `cref.bond`,
`days`, `deere1`-`deere3`, `eeg`, `gold`, `google`, `hours`, `prescrip`,
`prey.eq`, `retail`, `spots1`, `tuba`, `units`, `wages`, `winnebago`) are
used in the exercises. `python tsa_data.py` prints every data set with its
size.

## Original code

[`original/`](original/): the authors' R scripts that reproduce the book's
figures and analyses, one per chapter (`chap1.R` ... `chap15.R`), from
`scripts.zip` on Chan's page (15 files). The book's functions are in the CRAN
package TSA and are not copied here.

## Gaps

- The authors' site gives no licence for the scripts (the TSA package is
  GPL >= 2).
