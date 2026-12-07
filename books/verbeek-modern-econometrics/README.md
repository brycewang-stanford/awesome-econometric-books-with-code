# Verbeek, *A Guide to Modern Econometrics* — data and original code

<img src="cover.jpg" alt="Cover of A Guide to Modern Econometrics" width="180" align="right">

Marno Verbeek, *A Guide to Modern Econometrics* (5th ed., Wiley, 2017).
Book page: <https://www.wiley.com/en-us/a-guide-to-modern-econometrics-5th-edition-p-9781119401155>

**Status: groundwork only.** Open data and the available code are in place;
the StatsPAI version of the examples and the check against Stata 18 are not
written yet. The 5th edition's own data are not openly available (see
*Gaps*).

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python vb_data.py      # downloads the data once into ~/.cache/verbeek-data
```

```python
from vb_data import read, names
df = read("wages1")    # Chapter 2, wages in the USA
```

The 5th edition's data sets are on Wiley's instructor companion site, which
needs an instructor account. They are not used here. Wiley still serves the
**2nd edition's** data openly on its legacy companion page,
<https://www.wiley.com/legacy/wileychi/verbeek2ed/datasets.html>, as one zip
per data set (Stata, text and EViews files). [`vb_data.py`](vb_data.py)
downloads the 27 zips (1.6 MB) into `~/.cache/verbeek-data` (or
`$VERBEEK_CACHE`) and reads the Stata file of each. They hold 25 distinct
data sets, because `ppp` and `income` are listed under both Chapters 8 and 9
and the files are identical. Wiley's legacy page is not versioned, so
nothing can be pinned.

| Data set | Ch. (2nd ed.) | Contents | Rows × cols |
|---|--:|---|--:|
| `wages1` | 2 | Wages in the USA | 3,294 × 4 |
| `capm2` | 2 | CAPM, industry returns | 516 × 6 |
| `assets2` | 2 | Asset pricing (factor returns) | 528 × 15 |
| `housing` | 3 | House prices in Canada (Windsor) | 546 × 12 |
| `bwages` | 3 | Wages in Belgium | 1,472 × 7 |
| `clothing` | 3 | Fashion stores | 400 × 13 |
| `labour2` | 4 | Labour demand | 569 × 4 |
| `icecream` | 4 | Ice cream consumption | 30 × 5 |
| `forward2c` | 4 | Foreign exchange markets | 276 × 9 |
| `airq` | 4 | Air quality | 30 × 6 |
| `schooling` | 5 | Returns to schooling (Card) | 3,010 × 32 |
| `pricing` | 5 | Intertemporal asset pricing | 418 × 12 |
| `benefits` | 7 | Unemployment benefits | 4,877 × 22 |
| `wtp` | 7 | Willingness to pay | 312 × 11 |
| `patents` | 7 | Patents and R&D expenditures | 181 × 11 |
| `tobacco` | 7 | Expenditures on alcohol and tobacco | 2,724 × 19 |
| `pe` | 8 | Price-earnings ratio | 132 × 5 |
| `ppp` | 8, 9 | Purchasing power parity | 186 × 7 |
| `irates` | 8 | Term structure of interest rates | 531 × 10 |
| `garch` | 8 | Daily exchange rates | 1,867 × 8 |
| `sp500` | 8 | Daily S&P 500 returns | 2,783 × 1 |
| `income` | 8, 9 | Quarterly income and consumption | 58 × 3 |
| `spurious` | 9 | Spurious regression data | 200 × 3 |
| `money` | 9 | Money demand and inflation | 164 × 6 |
| `males` | 10 | NLS panel of young men's wages | 4,360 × 44 |

## Original code

Verbeek publishes no code. [`original/`](original/) holds Solomon Negash's
replications of the 5th edition's examples, from
<https://solomonegash.com/econometrics/verbeek5/>:

- `negash-r/`: R code for Chapters 2–10, one file per web page, with the
  printed output kept as `##` comment lines.
- `negash-stata/`: Stata logs (commands and output) for Chapters 2, 3, 4, 5
  and 10.

Both read the 5th-edition data from a local `Data/` folder, which Negash
does not publish.

## Gaps

- **The 5th edition's data** are behind Wiley's instructor login. The open
  2nd-edition files cover most examples, but some data sets were added or
  updated later and have no open copy. Negash's code reads these 5th-edition
  files that are not on the 2nd-edition page: `capm5`, `madoff`,
  `predictsp5`, `forward5`, `institutions`, `credit`, `inflation`,
  `irates5`, `ppp2`, `priceearnings`, `usd` and `debtratio`. The 2nd edition
  has older versions of some of them (`capm2`, `forward2c`, `irates`, `ppp`,
  `pe`), but their samples differ, so results from them will not match the
  5th edition.
- No code exists for Chapter 1 or Chapter 6 in Stata; Negash's R covers
  Chapter 6.
