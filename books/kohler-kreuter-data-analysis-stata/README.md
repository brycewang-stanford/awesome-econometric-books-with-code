# Kohler, Kreuter and Haensch, *Data Analysis Using Stata* — in StatsPAI

<img src="cover.jpg" alt="Cover of Data Analysis Using Stata" width="180" align="right">

Ulrich Kohler, Frauke Kreuter and Anna-Carolina Haensch, *Data Analysis Using Stata* (4th ed.,
Stata Press, 2026). <https://www.stata-press.com/books/data-analysis-using-stata/>

The book's examples are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) (and pandas for
reading and reshaping data) and checked against Stata 18, one number at a
time.

**Parity with Stata: 156 of 156 results identical (relative difference
≤ 1e-4; most agree to 1e-12).** Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-kohler-kreuter-data-analysis-stata-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-kohler-kreuter-data-analysis-stata-done.md).

## Run it

```bash
pip install statspai jupytext
python daus_data.py               # downloads the book's data once
python ch09_linear_regression.py  # or open notebooks/ch09_linear_regression.ipynb
```

`ch09_linear_regression.py` also writes the random draws of the
`anbeta.do` simulation to `~/.cache/daus-data/csv/anbeta_draws.csv`, which
[`stata/ch09.do`](stata/ch09.do) reads; run it before the do-file.

## Chapters

Most of the book's examples are typed in its text rather than kept in
do-files, and the 4th edition's text was not at hand. The chapter scripts
therefore follow the authors' do-files where they exist (`an1cmdkkh.do`,
`an2kkh.do`, `anincome.do`, `anbeta.do`, `ml_step1.do`, `foreachkkh.do`,
`crlsat.do`, `p2.ado`, `denscomp.do` and the regressions behind the
`gr*.do` figures) and otherwise the commands each chapter teaches, run on
the book's own data sets. Results are named `secN_...` by chapter, not by
the book's example numbers.

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [The first time](ch01_first_time.py) | [ipynb](notebooks/ch01_first_time.ipynb) | [do](stata/ch01.do) | 11/11 ✅ |
| 2 | [Working with do-files](ch02_do_files.py) | [ipynb](notebooks/ch02_do_files.ipynb) | [do](stata/ch02.do) | 6/6 ✅ |
| 3 | [The grammar of Stata (if, by, weights)](ch03_grammar.py) | [ipynb](notebooks/ch03_grammar.ipynb) | [do](stata/ch03.do) | 8/8 ✅ |
| 4 | [General comments on the statistical commands](ch04_statistical_commands.py) | [ipynb](notebooks/ch04_statistical_commands.ipynb) | [do](stata/ch04.do) | 7/7 ✅ |
| 5 | [Creating and changing variables](ch05_variables.py) | [ipynb](notebooks/ch05_variables.ipynb) | [do](stata/ch05.do) | 2/2 ✅ |
| 7 | [Describing and comparing distributions](ch07_distributions.py) | [ipynb](notebooks/ch07_distributions.ipynb) | [do](stata/ch07.do) | 12/12 ✅ |
| 8 | [Statistical inference](ch08_inference.py) | [ipynb](notebooks/ch08_inference.ipynb) | [do](stata/ch08.do) | 18/18 ✅ |
| 9 | [Introduction to linear regression](ch09_linear_regression.py) | [ipynb](notebooks/ch09_linear_regression.ipynb) | [do](stata/ch09.do) | 49/49 ✅ |
| 10 | [Regression models for categorical dependent variables](ch10_categorical.py) | [ipynb](notebooks/ch10_categorical.ipynb) | [do](stata/ch10.do) | 25/25 ✅ |
| 11 | [Reading and writing data](ch11_reading_data.py) | [ipynb](notebooks/ch11_reading_data.ipynb) | [do](stata/ch11.do) | 12/12 ✅ |
| 12 | [Do-files for advanced users and user-written programs](ch12_programming.py) | [ipynb](notebooks/ch12_programming.ipynb) | [do](stata/ch12.do) | 6/6 ✅ |

Chapter 6 (graphs) and Chapter 13 (around Stata, with the web-scraping
example `WebScraping.py`) have no numbers to check and are not covered.

Notes on the comparison:

- **Survey design.** One stratum of `data1` has a single PSU, so with
  `svyset psu [pweight=xweights], strata(strata)` Stata reports no standard
  errors. The reference run uses `singleunit(certainty)` (StatsPAI's
  default) and also shows `centered` and `scaled`; all three match.
- **Defaults that differ.** `sp.estat(m, "hettest")` and
  `sp.estat(m, "ovtest")` follow R's defaults; the scripts pass
  `variables="fitted", version="normal"` and `powers=4` to get Stata's.
  `sp.kdensity`'s `"epanechnikov"` kernel is Stata's `epan2`; Stata's
  default kernel is reproduced with the bandwidth multiplied by √5.
  `sp.mlogit(base=)` is an index into the sorted outcomes (`base=0` is
  Stata's `baseoutcome(1)` here). `sp.sumstats` has no frequency weights,
  so `[fweight=]` is reproduced on expanded rows.
- **The authors' `ml_step1.do`** compares the float variable `yedu` with
  the double values `levelsof` writes, so the split `yedu == 16.1` never
  matches and gets R² = 0 (it should be 0.0128). The reference do-file
  compares with `float()`.
- **Simulation.** `anbeta.do` draws its own errors; here they are drawn
  once in Python and read by Stata, and the loop runs every tenth value
  (`i = 5, 15, ..., 995`).

Not covered: the figures (`gr*.do`, `rplot.do`, `grols.do` and the box
plots, histograms and quantile plots of Chapters 6–7); the sampling
simulations `ansamples.do` (needs the SSC command `gsample`) and `grci.do`,
which draw figures only; `import excel`, `import spss` and `import
sasxport8` of `popst1.xls/.sav/.v8xpt` (the last two need `pyreadstat`); `crdata1.do`, `crdata2.do` and
`crkkhsoep.do`, which read the restricted GSOEP files (their published
results, `data1.dta`, `data2w.dta` and `kkhsoep/`, are used instead).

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
