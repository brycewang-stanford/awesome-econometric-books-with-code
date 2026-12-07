# Kohler, Kreuter and Haensch, *Data Analysis Using Stata* — data and original code

<img src="cover.jpg" alt="Cover of Data Analysis Using Stata" width="180" align="right">

Ulrich Kohler, Frauke Kreuter and Anna-Carolina Haensch, *Data Analysis Using Stata* (4th ed.,
Stata Press, 2026). <https://www.stata-press.com/books/data-analysis-using-stata/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python daus_data.py      # downloads the data once into ~/.cache/daus-data
```

```python
from daus_data import read
df = read("data1")
```

Stata Press publishes the book's do-files and data as one zip file on the support page,
<https://www.stata-press.com/data/daus4.html> (`daus4.zip`; the packages `data`, `kkhsoep1` and
`kkhsoep2` of `net from https://www.stata-press.com/data/daus4/`). [`daus_data.py`](daus_data.py)
downloads it (11 MB, 51 MB unpacked) and keeps:

- the 20 data sets of the book (table below);
- `kkhsoep/`: the book's extract of the German Socio-Economic Panel, 112 files — household,
  person and equivalent-income files for every wave 1984–2009 (`a`…`z`, `ba`…`bk`) and the
  tracking file `ppfad`; `read("kkhsoep/ap")`;
- the input files of the data-import chapter (`popst1.raw` … `popst6.raw`, `popst1.xls`,
  `popst1.sav`, `popst1.v8xpt`, the `.dct` dictionaries, `iso8859.txt`), kept as downloaded:
  `path("popst3.raw")`, listed by `raw_files()`.

Stata value labels are not applied unless `read(name, labels=True)`. `iso8859.dta` holds
Latin-1 strings on purpose (the book uses it to show encodings); pandas warns when it reads it.

| Data set | Rows × columns |
|---|---|
| `analwe` | 14 × 3 |
| `anscombe` | 11 × 8 |
| `beatles` | 12 × 4 |
| `berlin` | 2,932,818 × 1 |
| `communities` | 10,789 × 8 |
| `data1` | 4,875 × 63 |
| `data2agg` | 37 × 3 |
| `data2w` | 11,066 × 157 |
| `diary` | 16 × 5 |
| `freqwe` | 81 × 2 |
| `iso8859` | 10 × 3 |
| `ka_temp` | 269 × 14 |
| `mdb` | 7,918 × 14 |
| `pequiv07kkh` | 22,256 × 11 |
| `popst1` | 16 × 6 |
| `progex` | 318 × 40 |
| `qplot` | 10 × 1 |
| `titanic` | 2,201 × 4 |
| `titanic2` | 2,201 × 4 |
| `who` | 11,934 × 14 |

## Original code

[`original/daus4/`](original/daus4/): 57 files from `daus4.zip` — the chapters' do-files
(`an*.do`, `cr*.do`, `gr*.do`, ...), the ado-file `p2`, the `denscomp` program and help file, the
dyndoc example, the `.dct` dictionaries and the Python web-scraping example `WebScraping.py`.

## Gaps

`popst1.xls` needs `xlrd` and `popst1.sav` needs `pyreadstat`, neither in `requirements.txt`;
they are kept as files only.
