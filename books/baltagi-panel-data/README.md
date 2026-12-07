# Baltagi, *Econometric Analysis of Panel Data* — data and original code

<img src="cover.jpg" alt="Cover of Econometric Analysis of Panel Data" width="180" align="right">

Badi H. Baltagi, *Econometric Analysis of Panel Data* (6th ed., Springer,
2021). Book page: <https://link.springer.com/book/10.1007/978-3-030-53953-5>

**Status: groundwork only.** The book's data and the available code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bal_data.py     # downloads the data once into ~/.cache/baltagi-data
```

```python
from bal_data import read, names
df = read("grunfeld")  # Grunfeld investment data, 10 firms, 1935–1954
```

Springer publishes the book's six data sets in one zip,
<https://extras.springer.com/downloads/sgw-extras/2021/978-3-030-53953-5>.
The files are Word (`.doc`) and Excel 97 (`.xls`), and the site answers
scripts with a browser check, so the module does not use the zip (it
downloads fine in a browser). The R package
[plm](https://cran.r-project.org/package=plm) (GPL ≥ 2) ships the same six
data sets with Baltagi's variable names. [`bal_data.py`](bal_data.py) reads
them from plm's CRAN mirror on GitHub at release 2.6-7 (`data/*.rda`, read
with `rdata`), 128 KB in all. plm's `Gasoline` and `Produc` are identical
to the copies on Wiley's page for the book's 3rd edition.

| Data set | Used in Negash's log | Contents | Rows × cols |
|---|---|---|--:|
| `grunfeld` | Ch. 2–5 | Grunfeld investment, 10 US firms, 1935–1954 | 200 × 5 |
| `gasoline` | Ch. 2 | Baltagi–Griffin gasoline demand, 18 OECD countries, 1960–1978 | 342 × 6 |
| `produc` | Ch. 2 | Munnell public capital, 48 US states, 1970–1986 | 816 × 11 |
| `wages` | Ch. 7 | Cornwell–Rupert PSID earnings, 595 individuals, 1976–1982 | 4,165 × 12 |
| `cigar` | Ch. 8 | Cigarette demand, 46 US states, 1963–1992 | 1,380 × 9 |
| `hedonic` | Ch. 9 | Harrison–Rubinfeld Boston housing, 506 census tracts | 506 × 15 |

plm's `Wages` has no person or year column. Its rows are 595 people × 7
years, person by person, as in the book's file.

## Original code

Baltagi publishes no code. [`original/`](original/) holds Solomon Negash's
Stata companion to the 6th edition, from
<https://solomonegash.com/econometrics/baltagi/baltagi_panel_data_stata_code.html>.
It is a single Stata log of commands and output, covering tables of
Chapters 2–5 and 7–11.

## Gaps

- Several tables use data that are not among Springer's six data sets, and
  Negash reads them from local copies he does not publish. These are
  Nickell et al.'s OECD unemployment panel (Table 5.8), the Cornwell–Trumbull
  crime data (Tables 7.2–7.3), Brückner's foreign aid and growth data
  (Table 7.4), a public capital productivity file (Table 9.5) and Vella and
  Verbeek's union panel (Table 11.3). They are not downloaded here. The
  crime data are plm's `Crime`.
- Negash's log has nothing for Chapter 6, and it marks Chapters 12
  (nonstationary panels) and 13 (spatial panels) "Data Not Available".
