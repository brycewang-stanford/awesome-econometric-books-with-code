# Henderson and Parmeter, *Applied Nonparametric Econometrics* — data and original code

<img src="cover.jpg" alt="Cover of Applied Nonparametric Econometrics" width="180" align="right">

Daniel J. Henderson and Christopher F. Parmeter, *Applied Nonparametric
Econometrics* (Cambridge University Press, 2015).
Book site: <https://www.the-smooth-operators.com/>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python anp_data.py     # downloads the data once into ~/.cache/anp-data
```

```python
from anp_data import read, names
df = read("hp.data")   # cross-country data of the applications in Chapters 2–9, 11–12
```

The authors serve the data and R code as Google Drive files on their
replication page, <https://www.the-smooth-operators.com/replication>.
[`anp_data.py`](anp_data.py) downloads the four data files into
`~/.cache/anp-data` (or `$ANP_CACHE`), 276 KB in all, and reads them as the
scripts' `read.csv(..., header=TRUE)` does. Drive files carry no version,
so nothing can be pinned.

| Data set | Read by | Contents | Rows × cols |
|---|---|---|--:|
| `co2.emissions` | `chapter1.replicate.R` | Per-capita CO2 emissions by country, 1960 and 2005 | 152 × 2 |
| `anglin.gencay.1996` | `chapter1.replicate.R` | Anglin and Gençay (1996), Windsor house prices | 546 × 12 |
| `hp.data` | Chapters 2–9, 11, 12 | Cross-country output, labour, capital and schooling panel | 1,244 × 12 |
| `hp.data.chapter10` | `chapter10.replicate.R` | The same panel in another layout, with lagged capital and human capital | 1,127 × 14 |

## Original code

[`original/`](original/) holds the authors' R code from the replication
page, 25 files:

- `chapterN.replicate.R` (Chapters 1–12) reproduce each chapter's examples.
- `sourcecode/` holds the estimators they `source()`: `chapterN.code.R`,
  `bump.r` (modality tests, Chapter 4), `cons_lib.R` (constrained
  estimation, Chapter 12) and `table.R`.

The scripts read the data from a local `data/` folder. The authors allow
use of the code with a citation of the book.

## Gaps

None known: every file linked on the replication page is here.
