# Shumway and Stoffer, *Time Series: A Data Analysis Approach Using R* — data and original code

<img src="cover.jpg" alt="Cover of Time Series: A Data Analysis Approach Using R" width="180" align="right">

Robert H. Shumway and David S. Stoffer, *Time Series: A Data Analysis Approach
Using R* (2nd ed., Chapman & Hall/CRC, 2026).
[Publisher's page](https://www.routledge.com/Time-Series-A-Data-Analysis-Approach-Using-R/Shumway-Stoffer/p/book/9781041031642)
· [authors' code](https://github.com/nickpoison/tsda2)

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python tsda_data.py      # downloads the data once into ~/.cache/tsda-data
```

```python
from tsda_data import read
jj = read("jj")          # Johnson & Johnson quarterly earnings, indexed by R's time (1960.0, 1960.25, ...)
```

**Where the data come from.** Every data set of the book is in the authors' R
package astsa. [`tsda_data.py`](tsda_data.py) downloads the package source
(`astsa_2.5.11.tar.gz`) that the authors commit in
<https://github.com/nickpoison/astsa>, pinned to commit `8be6b78`, unpacks its
76 `data/*.rda` files and reads them with the `rdata` package (no R needed).
Time series keep their dates: `read()` returns a DataFrame indexed by R's
`time(x)`, with the frequency in `df.attrs["frequency"]`; `xts` series are
indexed by date.

28 of the 76 appear in the book's code, most often `soi`, `varve`, `rec`,
`cmort`, `gnp`, `djia`, `flu`, `tempr`, `part`, `salmon`, `gtemp_land`,
`cardox`, `Lynx`, `unemp`, `birth`, `econ5`; the others are `USpop20`, `Hare`,
`hor`, `gdp`, `fmri1`, `jj`, `lap`, `GDP`, `GNP`, `Months`, `chicken`,
`gtemp_ocean`. `python tsda_data.py` lists all 76 with their sizes.

## Original code

[`original/`](original/): `Rcode.md`, the R code of every example in the
book (8 chapters, about 80 examples), from the authors' repository
[nickpoison/tsda2](https://github.com/nickpoison/tsda2) pinned to commit
`908f8c2`, with its GPL-3 `LICENSE`. Refresh with
`python tools/fetch_original.py books/shumway-stoffer-time-series-data-analysis`.

## Gaps

- `gtemp.month` (monthly global temperatures, not used in the book's code)
  cannot be read without R: its `names` attribute is shorter than its list
  of columns, which `rdata` refuses.
- Some examples need other R packages (`xts`, `fGarch`, `NTS`, `arfima`,
  `forecast`, `tseries`); their data all come from astsa.
