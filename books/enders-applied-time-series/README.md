# Enders, *Applied Econometric Time Series* — data and original code

<img src="cover.jpg" alt="Cover of Applied Econometric Time Series" width="180" align="right">

Walter Enders, *Applied Econometric Time Series* (4th ed., Wiley, 2015).
[Author's book site](https://time-series.net/home)

**Status: groundwork only.** The book's data and the author's code are in
place; the StatsPAI version of its examples and the check against Stata 18 are
not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt xlrd
python aets_data.py      # downloads the data once into ~/.cache/aets-data
```

```python
from aets_data import read, CHAPTER
q = read("quarterly")    # U.S. interest rates, prices, money and output, quarterly, 1960-2012
```

**Where the data come from.** Enders posts the data of the 4th edition as 25
Excel files on <https://time-series.net/data_sets>.
[`aets_data.py`](aets_data.py) downloads them once (about 1.3 MB) and
`read(name)` returns the first sheet with the spreadsheet's column names, as
the RATS programs read it (`data(format=xls,org=columns)`). 22 files are
Excel 97 `.xls`, which pandas reads only with the `xlrd` package (not in
`requirements.txt` yet); three of them (`y_break`, `sim_2`, `lstar`) are in
the older Excel 5 format, which pandas' other reader, calamine, cannot open.
The site's file names carry upload numbers, not versions.

| Ch. | Data set | Rows × cols |
|---:|---|---|
| 1-2 | `quarterly`, `real` | 212 × 19, 264 × 7 |
| 2 | `y_break`, `sim_2` | 150 × 2, 100 × 4 |
| 3 | `exrates_daily`, `nyse_returns`, `oil` | 3,350 × 4, 3,271 × 3, 1,382 × 2 |
| 4 | `break`, `panel`, `rgdp` (same as `real`), `laglength`, `erstest` | 100 × 3, 133 × 9, 264 × 7, 200 × 2, 200 × 6 |
| 5 | `italy`, `terrorism`, `enders_holt`, `exrates` | 72 × 3, 164 × 3, 456 × 5, 161 × 11 |
| 6 | `coint6`, `coint_ppp` | 100 × 3, 479 × 8 |
| 7 | `lstarbreak`, `terror_types`, `sim_tar`, `taylor`, `unrate`, `granger`, `lstar` | 250 × 2, 132 × 11, 200 × 3, 114 × 4, 642 × 4, 273 × 9, 250 × 2 |

(The site lists `quarterly` and `real` under no chapter; `CHAPTER` in the
module gives them 1.)

## Original code

[`original/`](original/): the author's RATS programs for the examples of the
4th edition, `TextExamples/AETS4pNNN.RPF` for the example on page NNN (40
programs), with the RATS procedures they call (`cusumtests.src`,
`dfunit.src`, `egtestresids.src`, `endersgranger.src`, `threshtest.src`),
from `TextExamples.zip` on the site's *Manuals & Code* page (45 files).

## Gaps

- The Stata, EViews, RATS and SAS instructor's manuals (answers to the
  exercises) are given by Wiley to adopting instructors only.
- The site also posts the data in SAS format (20 of the 25 files) and data for
  the author's *RATS Programming Manual*; neither is used here.
- No licence is stated for the data or the programs.
