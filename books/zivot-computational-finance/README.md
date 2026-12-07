# Zivot, *Introduction to Computational Finance and Financial Econometrics with R* — data and original code

<img src="cover.jpg" alt="Title card for Introduction to Computational Finance and Financial Econometrics with R" width="180" align="right">

Eric Zivot, *Introduction to Computational Finance and Financial Econometrics with R*
(online draft). <https://bookdown.org/compfinezbook/introFinRbook/>

**Status: groundwork only.** The book's data and the author's code are in place; the StatsPAI
version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python zcf_data.py      # downloads the data once into ~/.cache/zcf-data
```

```python
from zcf_data import read
msft = read("msftDailyPrices")     # daily adjusted closing prices, indexed by date
```

**Where the data come from.** The draft loads its data from the author's R package IntroCompFinR
(`data(msftDailyPrices)`, `data(VanguardPrices)`, ...). [`zcf_data.py`](zcf_data.py) downloads the
package's data files from the author's repository, github.com/ezivot/introcompfinr, at commit
`b5bf610`, and reads them with `rdata` (R is not needed). The values and dates were checked against
R's own reading of the files. The chapters derive everything else (simple and continuously
compounded returns, monthly series, `siRetS`, ...) from these prices.

16 data sets, 0.5 MB:

| Data set | Rows × cols | Period | Content |
|---|---|---|---|
| `amznDailyPrices` | 4277 × 1 | 1998-01-02 – 2014-12-31 | Amazon, daily adjusted close |
| `baDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Boeing |
| `costDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Costco |
| `jwnDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Nordstrom |
| `msftDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Microsoft |
| `sbuxDailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | Starbucks |
| `sp500DailyPrices` | 5541 × 1 | 1993-01-04 – 2014-12-31 | S&P 500 index |
| `VanguardPrices` | 240 × 6 | 1995-01 – 2014-12 | monthly prices of six Vanguard funds (vfinx, veurx, veiex, vbltx, vbisx, vpacx) |
| `…2020` (8 sets) | up to 7051 × 1; 312 × 5 | to 2020-12 | the same series extended to 2020 (not used by the draft or the Quarto source) |

Chapters 1, 5–9, 13 and 16 use the daily prices; Chapters 11–13 use `VanguardPrices`. Chapters 2–4
(probability, matrix algebra, time-series concepts), 10 (GARCH), 14 (risk budgeting) and 15
(portfolio statistics) use simulated data or numbers typed into the code.

## Original code

[`original/`](original/), 51 files:

- `chNN-*.R`: the R code printed in the 16 chapters of the online draft, one file per chapter, with a
  `---- section` comment before each block;
- `quarto/`: the Quarto source (`*.qmd`) of the book's next edition, github.com/ezivot/IntroFinRbookQuarto
  at a pinned commit;
- `IntroCompFinR/`: the R functions the draft calls (`globalMin.portfolio()`, `tangency.portfolio()`,
  `efficient.frontier()`, ...), from the R-Forge mirror of IntroCompFinR 1.0 (GPL-2). The current
  package on GitHub has renamed them (`globalmin_portfolio()`, ...).

## Gaps

- Chapter 1 downloads Amazon and Google prices for 2007-01-03 to 2020-01-03 live from Yahoo Finance
  (`quantmod::getSymbols`). They are in no package and are not fetched here; a replication would have
  to freeze a copy or use the package's `amznDailyPrices2020`.
- The book carries no licence statement.
