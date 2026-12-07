# Guo and Fraser, *Propensity Score Analysis* — data and original code

<img src="cover.jpg" alt="Cover of Propensity Score Analysis" width="180" align="right">

Shenyang Guo and Mark W. Fraser, *Propensity Score Analysis: Statistical
Methods and Applications* (2nd ed., SAGE, 2015). Support site:
<https://ssw.unc.edu/psa/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python psa_data.py      # downloads the data once into ~/.cache/psa-data (94 MB)
```

```python
from psa_data import read, names
df = read("ch4/chpt4_1")                       # Section 4.4.1
[n for n in names() if n.startswith("ch5/")]   # the data sets of chapter 5
```

The support site publishes the Stata data of chapters 3–11, one zip file per
chapter (`PSA-Chapter<N>-data.zip`). [`psa_data.py`](psa_data.py) downloads
them once into `~/.cache/psa-data` (or `$PSA_CACHE`) and unpacks each into
its own folder, since some file names recur in several chapters with
different contents. A data set is named `ch<N>/<file stem>`. `.dta` files
are read as Stata reads them; the `.dat` and `.raw` text files have no
variable names, so their columns are `v1`, `v2`, ...

805 data sets in all. Most are multiple imputations: chapter 4 has 50
imputations of one data set (`g3ragg1` ... `g3ragg50`), chapter 8 has 50 of
each of 14 (`g4aca*` ... `g5scom*`).

| Chapter | Data sets | Main files (rows × cols) |
|---|---:|---|
| 3 | 5 | `sim1_1` ... `sim1_5`, simulated (400 × 4 each) |
| 4 | 52 | `chpt4_1` (1,407 × 41), `chpt4_2` (343 × 28), `g3ragg1`–`g3ragg50` |
| 5 | 34 | `chpt5_1` (2,758 × 41), `chpt5_2` (1,003 × 19), `svl_*`, `post1`–`post4`, matched-pair lists (`pm`, `vm1`–`vm4`, ...) |
| 6 | 3 | `sur_subclass` (2,723 × 40), `sam601_group` (601 × 8) |
| 7 | 4 | `survival` (2,723 × 40), `sam601` (601 × 9), `chpt5_2_original` |
| 8 | 701 | `cds_pcss97` (606 × 11), 14 × 50 imputed files |
| 9 | 2 | `ch9data1` (1,407 × 36), `cds_pcss97` |
| 10 | 2 | `chpt10` (1,003 × 20), `lotterydataset` (237 × 15) |
| 11 | 2 | `chpt5_2` (1,003 × 20), `rbtest` (33 × 2) |

## Original code

[`original/`](original/), 37 files:

- `stata/`: the authors' Stata syntax, one Word document per section
  (`.doc`/`.docx`, kept in that format: the site publishes no do-files);
- `r/`: R Markdown versions of the examples by Shanshan Du, Peter Sun and
  Shenyang Guo, from the site's "R code and data" archive.

## Gaps

- The R archive (`PSA-R_Code_Data.zip`, 29 MB) also holds copies of the data
  and some files that are not in the chapter zips (e.g. `chpt5_2a.dta`,
  `age97_*.dta`); `psa_data.py` takes only the chapters' Stata data.
- The chapter 5 zip contains two Windows plug-ins for Stata's `boost`
  command (`boost32.dll`, `boost64.dll`); they are not data and are skipped.
- The site has data and code for chapters 3–11 only.
