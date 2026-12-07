# Gertler et al., *Impact Evaluation in Practice* — data and original code

<img src="cover.jpg" alt="Cover of Impact Evaluation in Practice" width="180" align="right">

Paul J. Gertler, Sebastian Martinez, Patrick Premand, Laura B. Rawlings and
Christel M. J. Vermeersch, *Impact Evaluation in Practice* (2nd ed.,
Inter-American Development Bank and World Bank, 2016). Book page:
<https://www.worldbank.org/en/programs/sief-trust-fund/publication/impact-evaluation-in-practice>

**Status: groundwork only.** The case-study data, the World Bank's do-file
and an R version of the code are in place; the StatsPAI version of the
examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python iep_data.py      # downloads the data once into ~/.cache/iep-data
```

```python
from iep_data import read
df = read("evaluation")
```

The book's applied case is the Health Insurance Subsidy Program (HISP), a
fictional program evaluated with simulated household data. The World Bank
published the data and its do-file on the book's page (`HISP.zip`,
`Technical-Companion.zip`); those links are now dead.
[`iep_data.py`](iep_data.py) takes `evaluation.dta`, and a table of its
variables, from Lukas F. Beiser-McGrath's R version of the case
([lfbeisermcgrath/rimpactevaluation](https://github.com/lfbeisermcgrath/rimpactevaluation),
fixed commit `e6491a1`) into `~/.cache/iep-data` (or `$IEP_CACHE`). That
`evaluation.dta` is byte-identical (same SHA-256) to the one in the Wayback
Machine's copy of the World Bank's `Technical-Companion.zip` (7 February 2017).

| Data set | Contents | Rows × cols |
|---|---|---|
| `evaluation` | HISP households by survey round (baseline and follow-up) | 19,827 × 22 |
| `variable_desc` | names and descriptions of the 22 variables | 22 × 2 |

## Original code

[`original/`](original/), 9 files:

- `stata/3. IEP Technical Companion Do File.do`: the World Bank's do-file for
  the HISP examples (September 2016), from the Wayback Machine's copy of
  `Technical-Companion.zip`;
- `r/`: the R code of Beiser-McGrath's
  [R walk-through of the case](https://lfbeisermcgrath.github.io/rimpactevaluation/),
  one file per web chapter: randomized assignment, instrumental variables,
  regression discontinuity, difference-in-differences, matching, design and
  sampling.

## Gaps

- `HISP.zip`, the other archive once linked from the book's page, could not
  be fetched (its Wayback copy was rate-limited when this folder was set
  up). The Technical Companion already holds the do-file and the data.
- The do-file installs `psmatch2` from SSC and three packages from the
  Stata Journal and STB archives (`st0366`, `sg65`, `sxd4`).
