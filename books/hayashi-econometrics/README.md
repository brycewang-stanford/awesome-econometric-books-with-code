# Hayashi, *Econometrics* — data and original code

<img src="cover.jpg" alt="Cover of Econometrics" width="180" align="right">

Fumio Hayashi, *Econometrics* (Princeton University Press, 2000).
Author's page: <https://sites.google.com/view/fumio-hayashis-hp/hayashi-econometrics>

**Status: groundwork only.** The data of the book's empirical exercises
and the available code are in place; the StatsPAI version of the exercises
and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python hy_data.py      # downloads the data once into ~/.cache/hayashi-data
```

```python
from hy_data import read, names
df = read("nerlove")   # Chapter 1, Nerlove (1963) electricity cost data
```

Hayashi's page links a zip (a Google Drive file) with the data of the
empirical exercises in Chapters 1–6, 9 and 10. It holds text files without
variable names (`NERLOVE.ASC` and so on) and Excel copies, in one folder
per chapter. Lachlan Deer's R package
[hayashir](https://github.com/lachlandeer/hayashir) (MIT licence) has the
same data as CSV files with variable names.
[`hy_data.py`](hy_data.py) reads hayashir's CSVs, pinned at commit
`753b146`. It also downloads Hayashi's zip and unpacks it into
`~/.cache/hayashi-data/author/` (`author_dir()`), so the two can be compared.
The download is 1.5 MB in all.

| Data set | Ch. | Contents | Rows × cols |
|---|--:|---|--:|
| `nerlove` | 1 | Nerlove (1963), electricity supply costs | 145 × 5 |
| `mishkin` | 2 | Mishkin (1992), inflation and T-bill rates, monthly | 491 × 7 |
| `griliches` | 3 | Griliches (1976), NLS young men wages | 758 × 20 |
| `greene` | 4 | Christensen and Greene (1976), electricity costs 1970 | 99 × 9 |
| `pwt` | 5 | Penn World Table (Summers and Heston), 125 countries 1960–85 | 3,250 × 8 |
| `dm` | 6 | Weekly spot and 30-day forward rates, DM/USD | 778 × 4 |
| `pound` | 6 | The same, GBP/USD | 778 × 4 |
| `yen` | 6 | The same, yen/USD | 778 × 4 |
| `lothiantaylor` | 9 | Lothian and Taylor (1996), dollar–sterling rate and WPIs, 1791–1990 | 200 × 4 |
| `moneydemand` | 10 | US money demand (log M1, log prices, log NNP, interest rate) | 90 × 4 |

## Original code

Hayashi publishes no code. [`original/`](original/) holds the R code of
hayashir (MIT): the vignettes that work through the empirical exercises of
Chapters 1–4 and 6. Its pages for Chapters 5, 7 and 8 only say that the
chapter has no empirical section. It also holds
the scripts that turn Hayashi's text files into the data sets, and the
data sets' documentation.

## Gaps

- hayashir has no code for the exercises that use the Chapter 5, 9 and 10
  data (`pwt`, `lothiantaylor`, `moneydemand`). Their data are here.
- The `pwt` data set is hayashir's reshaping of `SUM_HES.ASC` and
  `COUNTRY.ASC`. Hayashi's `FIXED.ASC` and `sum_hes3.asc` versions are
  only in the author's zip.
