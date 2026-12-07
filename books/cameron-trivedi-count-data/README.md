# Cameron and Trivedi, *Regression Analysis of Count Data* — data and original code

<img src="cover.jpg" alt="Cover of Regression Analysis of Count Data" width="180" align="right">

A. Colin Cameron and Pravin K. Trivedi, *Regression Analysis of Count Data* (2nd ed., Econometric
Society Monograph 53, Cambridge University Press, 2013).
<https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html>

**Status: groundwork only.** The book's data and the authors' code are in place; the StatsPAI version of its examples and the check against Stata 18 are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python racd_data.py      # downloads the data once into ~/.cache/racd-data
```

```python
from racd_data import read
df = read("racd03data")
```

The authors publish the programs, output and data of every chapter as one zip file,
`racd2_june072013.zip`, on <https://cameron.econ.ucdavis.edu/racd2/RACD2programs.html>.
[`racd_data.py`](racd_data.py) downloads it and keeps the 12 Stata data sets. Stata value labels
are not applied unless `read(name, labels=True)`.

| Data set | Chapters | Source | Rows × columns |
|---|---|---|---|
| `racd01asthmadata` | 1 | asthma | 1,461 × 24 |
| `racd03data` | 1, 3, 8 | doctor visits, Cameron and Trivedi (1986) | 5,190 × 20 |
| `racd05data` | 5 | takeover bids, Jaggia and Thosar (1993) | 126 × 14 |
| `racd06data1healthcare` | 6.1, 6.3, 8 | Deb and Trivedi (1997) | 4,406 × 22 |
| `racd06data2rectrips` | 1, 6.1, 6.4 | recreational trips, Sellar, Stoll and Chavas (1985) | 659 × 8 |
| `racd06data3fertilityswiss` | 6.1, 6.5 | fertility, Switzerland | 1,878 × 31 |
| `racd06data4fertilitybritish` | 1, 6.1, 6.5 | fertility, Britain | 6,782 × 29 |
| `racd07data1strikes` | 7 | strikes, Kennan (1985) | 108 × 3 |
| `racd07data2stocktrades` | 7 | stock trades, Jung, Liesenfeld and Richard (2011) | 2,925 × 10 |
| `racd09data` | 4, 9, 11 | patents, Hall, Griliches and Hausman (1986) | 1,730 × 23 |
| `racd10data` | 10 | Deb and Trivedi (2006) | 3,677 × 21 |
| `simresults` | 6.6 | saved simulation results | 2,000 × 11 |

Chapters 12 and 13 generate their data.

## Original code

[`original/`](original/): 27 files — the Stata do-files for Chapters 1–13 (`racd01.do` …
`racd13.do`, `racd06p0`–`p4`, `racd11p2`) and the R programs for Chapters 3–7 and 9–11. The
authors note that Stata was used for most of the book; the R programs are short, except those of
Chapter 3 and Chapter 11 (nonparametric and semiparametric methods). Some do-files need
user-written commands (`fmm`, `countfit`, `mtreatreg`, `rcal`, `simex`, `qvf`, `cme`).

## Gaps

None known.
