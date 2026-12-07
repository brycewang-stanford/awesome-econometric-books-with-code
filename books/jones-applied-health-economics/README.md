# Jones, Rice, Bago d'Uva and Balia, *Applied Health Economics* — data and original code

<img src="cover.jpg" alt="Cover of Applied Health Economics" width="180" align="right">

Andrew M. Jones, Nigel Rice, Teresa Bago d'Uva and Silvia Balia, *Applied Health Economics*
(2nd ed., Routledge, 2012). <https://www.york.ac.uk/economics/hedg/software/>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python ahe_data.py      # downloads the data once into ~/.cache/ahe-data
```

```python
from ahe_data import read
df = read("ch2")
```

The Health, Econometrics and Data Group (HEDG) at the University of York publishes the book's
do-files and the subsets of the British Household Panel Survey (BHPS) and the Health and
Lifestyle Survey (HALS) that it uses, at <https://www.york.ac.uk/economics/hedg/software/>.
[`ahe_data.py`](ahe_data.py) downloads the six data sets (23 MB). `read("ch2")` reads
`AHE_2ed_Ch_2.dta`. Stata value labels are not applied unless `read(name, labels=True)`.

| Data set | Chapters | Topic | Rows × columns |
|---|---|---|---|
| `ch2` | 2, 9, 10 | BHPS: dynamics of health, non-response and attrition | 82,112 × 69 |
| `ch3` | 3, 12 | health care costs, cost regressions | 3,064 × 33 |
| `ch5` | 5 | HALS: health and lifestyles | 3,655 × 56 |
| `ch6` | 6 | HALS: smoking and mortality | 4,694 × 43 |
| `ch7` | 7 | BHPS: health and retirement | 9,913 × 258 |
| `ch8` | 8 | BHPS: health and wages | 8,125 × 230 |

## Original code

[`original/`](original/): the 17 Stata do-files of the second edition — one per chapter
(`AHE_2ed_Ch_2.do` … `AHE_2ed_Ch_11.do`; `AHE_2ed_Ch_3&12.do` covers Chapters 3 and 12) and the
helper programs they call (`gop do file.do`, `hopit do file.do`, `APE_probit.do`,
`APE_mvprobit.do`, `hausman_alt.do`, `lcnb_pan do file.do`, `lchurdle_pan do file.do`).

## Gaps

- Chapter 4 (reporting heterogeneity, anchoring vignettes) uses SHARE data
  (`AHE_2ed_Ch_4a/b/c.dta`) and Chapter 11 (count data) uses the European Community Household
  Panel for Portugal (`AHE_2ed_Ch_11.dta`). Neither is published with the code: SHARE and the ECHP
  are released only to registered users.
