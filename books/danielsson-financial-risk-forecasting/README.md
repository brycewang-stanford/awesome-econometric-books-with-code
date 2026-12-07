# Daníelsson, *Financial Risk Forecasting* — data and original code

<img src="cover.jpg" alt="Cover of Financial Risk Forecasting" width="180" align="right">

Jón Daníelsson, *Financial Risk Forecasting: The Theory and Practice of Forecasting Market Risk,
with Implementation in R and Matlab* (Wiley, 2011). <https://www.financialriskforecasting.com/>

**Status: groundwork only.** The book's data and the author's code are in place; the StatsPAI
version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python frf_data.py      # downloads the data once into ~/.cache/frf-data
```

```python
from frf_data import read
price = read("index")                 # as read.csv('index.csv') in the listings
```

**Where the data come from.** Every listing reads one of two CSV files that the author publishes
next to the code (<https://www.financialriskforecasting.com/book-code/>).
[`frf_data.py`](frf_data.py) downloads them into `~/.cache/frf-data`. The site has no versioned
copies: the module takes the current files (last changed in May 2023, when the code was updated).

2 data sets, 0.4 MB:

| Data set | File | Rows × cols | Content | Used in |
|---|---|---|---|---|
| `index` | `index.csv` | 5677 × 1 | prices of a simulated stock index (`Index`) | Ch. 1, 2, 8 |
| `stocks` | `stocks.csv` | 5677 × 3 | prices of three simulated stocks (`A`, `B`, `C`) | Ch. 1, 3, 5 |

The listings work with log returns, `y = diff(log(price$Index))`. Chapters 4, 6, 7 and 9 use
simulated data or returns built in earlier listings.

## Original code

[`original/`](original/), 40 files: the book's code listings for Chapters 1–9 and the appendix
(the introduction of Appendices B/C), one file per chapter and language: `chNN.R` and `chNN.m`
(R and MATLAB, as in the book) and `chNN.py` and `chNN.jl` (Python and Julia, added by the author's
team; all four last checked in June 2022). A `---- Listing n.m` comment comes before each listing.
The site shows the code as web pages of listing pairs; the files are taken from the R/MATLAB and
Python/Julia pages.

## Gaps

- No licence is stated for the code or the data.
- Some listings have no port: the site's Python cells for Listings 3.5–3.10 (OGARCH, DCC,
  correlation comparison) are empty, and so are the Julia cells for 3.5, 3.9 and 5.13. The R and
  MATLAB listings are complete. The R code uses `rugarch` and `rmgarch` for the GARCH models.
