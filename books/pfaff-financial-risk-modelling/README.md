# Pfaff, *Financial Risk Modelling and Portfolio Optimisation with R* — data and original code

<img src="cover.jpg" alt="Cover of Financial Risk Modelling and Portfolio Optimisation with R" width="180" align="right">

Bernhard Pfaff, *Financial Risk Modelling and Portfolio Optimization with R*
(2nd ed., Wiley, 2016). R package: <https://cran.r-project.org/package=FRAPO>.

**Status: groundwork only.** The book's data and the author's code are in place; the StatsPAI
version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python frapo_data.py      # downloads the data once into ~/.cache/frapo-data
```

```python
from frapo_data import read
prices = read("StockIndex")     # month-end prices of six stock indices, indexed by date
```

**Where the data come from.** Most data sets ship in the author's CRAN package FRAPO. The book's
listings also call `data()` on data sets of other CRAN packages and of base R; those are fetched
too. Every file comes from the GitHub mirror of CRAN (`github.com/cran/<package>`) at a fixed
release tag, or from R's own sources at a fixed commit, so the downloads do not change.
[`frapo_data.py`](frapo_data.py) reads the R files with `rdata` (R is not needed) and keeps their
dates as a `DatetimeIndex` named `date`.

24 data sets, 2.3 MB:

| Data set | Source | Used in | Rows × cols | Content |
|---|---|---|---|---|
| `ESCBFX` | FRAPO 0.4-2 | Ch. 13 | 3427 × 7 | daily EUR spot rates of major currencies |
| `EuroStoxx50` | FRAPO | Ch. 12 | 265 × 48 | weekly prices, EURO STOXX 50 constituents |
| `FTSE100` | FRAPO | – | 265 × 79 | weekly prices, FTSE 100 constituents |
| `INDTRACK1`–`INDTRACK6` | FRAPO | Ch. 6 (3), Ch. 11 (6) | 291 × 32 … 458 | weekly index and constituent prices (Beasley's OR-Library index-tracking sets: Hang Seng, DAX 100, FTSE 100, S&P 100, Nikkei 225, S&P 500); no dates |
| `MIBTEL` | FRAPO | – | 265 × 226 | weekly prices, MIBTEL constituents |
| `MultiAsset` | FRAPO | Ch. 11, 12, 14 | 85 × 10 | month-end prices of stock and bond indices and gold |
| `NASDAQ` | FRAPO | – | 265 × 2196 | weekly prices, NASDAQ constituents |
| `SP500` | FRAPO | Ch. 6 | 265 × 476 | weekly prices, S&P 500 constituents |
| `StockIndex` | FRAPO | Ch. 10, 12 | 240 × 6 | month-end prices of six stock indices |
| `StockIndexAdj` | FRAPO | – | 240 × 6 | the same, adjusted |
| `StockIndexAdjD` | FRAPO | Ch. 13 | 5202 × 6 | adjusted daily prices of six stock indices |
| `DJ.df` | QRM 0.4-35 | Ch. 9 | 2527 × 31 | daily Dow Jones 30 prices with a `DATE` column |
| `DowJones30` | fBasics 4052.98 | Ch. 6, 7 | 2529 × 30 | daily Dow Jones 30 prices |
| `nyse` | fBasics 4052.98 | Ch. 7 | 9311 × 1 | daily NYSE composite index |
| `SPISECTOR` | fPortfolio 4023.84 | Ch. 11 | 2216 × 10 | daily Swiss SPI sector indices |
| `NYSESW` | AER 1.2-17 | Ch. 8 | 4003 × 1 | daily NYSE composite index, 1990–2005 |
| `bmw`, `siemens` | evir 1.7-4 | Ch. 3, 7 | 6146 × 1 | daily log returns of BMW and Siemens shares |
| `EuStockMarkets` | R `datasets` | Ch. 3, 9, 13 | 1860 × 4 | daily DAX, SMI, CAC, FTSE closes; an R `ts`, index = time in years |

"Used in" is taken from the `data()` calls of the listings in `original/`.

## Original code

[`original/`](original/): the book's 70 R listings and one Stan model, `inst/BookEx/C<chapter>R<listing>.R`
for Chapters 2–14, as Pfaff ships them in FRAPO 0.4-2 (GPL ≥ 3), plus `man/BookEx.Rd`, which
describes them, and the package's `DESCRIPTION`.

## Gaps

- `DJ.df$DATE` is a POSIX time saved without a time zone: read in UTC it shows 23:00 of the day
  before (midnight Central European Time, where the file was written). `DATE.dt.round("D")` gives
  the trading day.
- Some listings build their data from earlier listings (the Black–Litterman views `qv`, `WBlL1`,
  `WPriorL1` in Chapter 13); they are not separate data sets.
