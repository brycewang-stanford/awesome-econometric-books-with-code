# Khandker, Koolwal and Samad, *Handbook on Impact Evaluation* — in StatsPAI

<img src="cover.jpg" alt="Cover of Handbook on Impact Evaluation" width="180" align="right">

Shahidur R. Khandker, Gayatri B. Koolwal and Hussain A. Samad, *Handbook on
Impact Evaluation: Quantitative Methods and Practices* (World Bank, 2010;
free PDF from the World Bank). <https://doi.org/10.1596/978-0-8213-8028-4>
The Stata exercises of Part 2 are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and are to be checked
against Stata 18, one number at a time.

**Status: the code is ready; it is waiting for the data.** The five chapter
scripts and the five Stata 18 reference do-files are written. Together they
define 86 checked results. They have been run end to end on synthetic data
with the same variables, and all ids and terms line up. The comparison with
Stata on the real data has not been run yet, because the World Bank files
must be downloaded by hand (steps below). Until then the scripts stop at their
first cell with a message and compute nothing. Notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-khandker-impact-evaluation-handbook-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-khandker-impact-evaluation-handbook-done.md).

**Porting plan:** [`PORTING.md`](PORTING.md). The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Chapters

| Ch. | Topic | Stata | Results | Parity |
|---:|---|---|---:|:-:|
| 12 | [Randomization](ch12_randomization.py) | [do](stata/ch12.do) | 22 | waiting for data |
| 13 | [Propensity score matching](ch13_psm.py) | [do](stata/ch13.do) | 21 | waiting for data |
| 14 | [Double difference](ch14_double_difference.py) | [do](stata/ch14.do) | 21 | waiting for data |
| 15 | [Instrumental variables](ch15_instrumental_variables.py) | [do](stata/ch15.do) | 16 | waiting for data |
| 16 | [Regression discontinuity](ch16_regression_discontinuity.py) | [do](stata/ch16.do) | 6 | waiting for data |

## Finishing the port once the data are here

1. Open <https://microdata.worldbank.org/index.php/catalog/436/get-microdata>,
   accept the terms of use and download the data files.
2. Put `hh_91.dta`, `hh_98.dta` and `hh_9198.dta` into `~/.cache/hie-data`
   (or a folder named by `$HIE_CACHE`). `python hie_data.py` should list all three.
3. Run the chapter scripts once, from this folder. `ch13_psm.py` and
   `ch16_regression_discontinuity.py` write the bootstrap resamples that
   Stata reads (`~/.cache/hie-data/csv/`, counts only):
   ```bash
   cd books/khandker-impact-evaluation-handbook
   for f in ch1[2-6]_*.py; do ../../.venv/bin/python "$f" || break; done
   ```
4. Install Becker and Ichino's `pscore`/`attnd`/`atts`/`attr`/`attk` (Stata
   Journal st0026_2) and Abadie et al.'s `nnmatch` in Stata if they are
   missing. Then run the reference do-files from `stata/`:
   ```bash
   mkdir -p parity/stata_results && cd stata
   for c in 12 13 14 15 16; do /Applications/Stata/StataMP.app/Contents/MacOS/stata-mp -b do ch$c.do; done
   rm -f *.log; cd ..
   ```
5. Compare and write `parity/PARITY.md`:
   ```bash
   ../../.venv/bin/python ../../tools/compare.py .
   ```
6. Build the notebooks (`jupytext --to ipynb --execute`). They are not built
   yet because they need the data.

Commit the scripts, `parity/stata_results/*.csv` (estimates only) and
`parity/PARITY.md`, never the data. CI cannot download the data. Without
them the first chapter script raises `SystemExit(0)` and `tools/compare.py`
ends for this book with status 0 without writing a report, so committed
results do not turn CI red, but CI does not check this book either.

## Data

```bash
pip install -r ../../requirements.txt
python hie_data.py      # checks that the data files are in ~/.cache/hie-data
```

```python
from hie_data import read
df = read("hh_98")
```

Part 2 of the book works through Stata exercises on the Bangladesh
microcredit household panel (1991/92 and 1998/99). The World Bank's
Microdata Library publishes the data as study 436
(<https://microdata.worldbank.org/index.php/catalog/436>). The files are free,
but the download page first asks you to accept the Library's terms of use (no
redistribution, research use only, citation). [`hie_data.py`](hie_data.py)
therefore downloads nothing. To use it:

1. open <https://microdata.worldbank.org/index.php/catalog/436/get-microdata>
   and accept the terms;
2. put `hh_91.dta`, `hh_98.dta` and `hh_9198.dta` into `~/.cache/hie-data`
   (or the folder named by `$HIE_CACHE`).

`python hie_data.py` then lists them; it prints these steps while any file
is missing.

| Data set | Contents |
|---|---|
| `hh_91` | 1991/92 round |
| `hh_98` | 1998/99 round |
| `hh_9198` | both rounds as a panel (read by `dd.do`) |

## Original code

[`original/`](original/), 5 files: the exercise do-files `random.do`,
`psm.do`, `dd.do`, `iv.do` and `rd.do`, from the study's "related
materials" (open, no terms page). They expect the data in `..\data\` and
write logs to `..\log\`.

## Gaps

- The data are behind the Microdata Library's terms-of-use page and cannot
  be downloaded by the module or redistributed here. Their sizes and shapes
  are not recorded here for the same reason.
- StatsPAI cannot weight `pscore` (so the blocks of the book's weighted
  score and `atts` on them are compared on the unweighted score), cannot
  weight `nnmatch` (compared without weights), and has no `dmexogxt` (not
  run). See the Chinese notes linked above.
