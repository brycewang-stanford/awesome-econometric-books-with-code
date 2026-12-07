# Wodtke and Zhou, *Causal Mediation Analysis* — data and original code

<img src="cover.jpg" alt="Title card for Causal Mediation Analysis" width="180" align="right">

Geoffrey T. Wodtke and Xiang Zhou, *Causal Mediation Analysis* (Cambridge
University Press, 2026). Book site: <https://causalmedanalysis.github.io/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python cma_data.py      # downloads the data once into ~/.cache/cma-data
```

```python
from cma_data import read
df = read("nlsy79BK_ed2")
```

The authors publish the data with their replication programs in the GitHub
repository [causalMedAnalysis/repFiles](https://github.com/causalMedAnalysis/repFiles).
[`cma_data.py`](cma_data.py) downloads the Stata versions of its five data
sets at a fixed commit (`5bbdcc0`) into `~/.cache/cma-data` (or
`$CMA_CACHE`). The authors' R programs read R copies (`.RData`/`.RDS`) of
three of them (Brader, NLSY79, Tatar); those have the same rows and columns
as the `.dta` files and are not downloaded.

| Data set | Used in | Rows × cols |
|---|---|---|
| `nlsy79BK_ed2` | Ch. 3–6: NLSY79, college attendance, unemployment, income, CES-D depression scores | 5,583 × 38 |
| `Jobs-NoMiss-Binary` | Ch. 3: JOBS II job-search experiment | 902 × 16 |
| `plowUse` | Ch. 4: countries, historical plough use and women's work (Alesina, Giuliano and Nunn) | 234 × 57 |
| `Brader_et_al2008` | Ch. 5: Brader, Valentino and Suhay (2008), issue framing and immigration attitudes | 265 × 25 |
| `tatar` | Ch. 6: Crimean Tatars, ancestors' victimization and regime support (Lupu and Peisakhin) | 427 × 22 |

## Original code

[`original/`](original/), 147 files:

- `code/`: an R and a Stata program for each table and figure of chapters
  3–6 (58 files);
- `cmed/`: the authors' Stata module `cmed`, which the do-files call;
- `cmedR/`: the source of the authors' R package `cmedR` (MIT), which the R
  programs install from GitHub.

## Gaps

None known: every program in `code/` reads one of the five data sets above
(or its R copy).
