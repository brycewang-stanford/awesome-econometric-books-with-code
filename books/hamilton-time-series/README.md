# Hamilton, *Time Series Analysis* — data and original code

<img src="cover.jpg" alt="Cover of Time Series Analysis" width="180" align="right">

James D. Hamilton, *Time Series Analysis* (Princeton University Press, 1994).
[Author's software page](https://econweb.ucsd.edu/~jhamilto/software.htm#book)

**Status: groundwork only.** The data and code that are published for the
book are in place; the StatsPAI version of its examples and the check against
Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python ham_data.py      # downloads the data once into ~/.cache/ham-data
```

```python
from ham_data import read
gnp = read("gnpdata")   # U.S. GNP, quarterly, indexed by R's time (1951.0, 1951.25, ...)
```

**Where the data come from.** Hamilton publishes no data files for the
book's examples. His page links RcompHam94 (2010), an R companion by Robert
Bell and Matthieu Stigler that reproduces part of the book and ships the data
it needs. [`ham_data.py`](ham_data.py) downloads that zip file once, unpacks
its seven `.rda` files and reads them with the `rdata` package (no R needed).
Hamilton's server sends an incomplete certificate chain that Python rejects,
so the module downloads the Wayback Machine's copy of 12 August 2020, which
is byte-identical to the live file (same MD5 on 7 December 2026).

| Data set | Contents | Demo scripts (book page) | Rows × cols |
|---|---|---|---|
| `coninc` | U.S. consumption and disposable income | p. 376, p. 582 | 171 × 2 |
| `fedfunds` | federal funds rate | p. 660 | 563 × 1 |
| `gnp1996` | GDP and GNP | p. 112 | 217 × 3 |
| `gnpdata` | GNP and recession dates | p. 697 | 136 × 2 |
| `gnptbill` | Treasury bill rate and GNP | p. 448, p. 489 | 169 × 2 |
| `indprod` | industrial production | p. 167 | 515 × 2 |
| `ppp` | Italian and U.S. prices, lira-dollar rate | p. 582, p. 647 | 502 × 3 |

The `zooreg` series are indexed by R's time (index `time`, frequency in
`df.attrs["frequency"]`); `gnp1996` and `indprod` are data frames with a date
column.

## Original code

[`original/`](original/): RcompHam94's demo scripts, `demo/pN.R` for the
example on page N of the book (16 scripts: pp. 4, 5, 15, 50, 51, 55, 112, 167,
376, 410, 448, 489, 582, 647, 660, 697), the Sweave sources that explain them
(`doc/pN.H`, `doc/Companion.Rnw`) and the package's `DESCRIPTION` (GPL >= 2),
37 files.

## Gaps

- Hamilton's own example code is in RATS, on Estima's site
  (<https://estima.com/cgi-bin/bookbrowser_singlebook.cgi?Textbook=hamilton>),
  which serves it through a dynamic page; it is not copied here.
- RcompHam94 covers only part of the book (its authors call it incomplete);
  the data of the other examples are not published.
