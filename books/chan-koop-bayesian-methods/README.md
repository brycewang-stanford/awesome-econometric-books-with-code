# Chan, Koop, Poirier & Tobias, *Bayesian Econometric Methods* — data and original code

<img src="cover.jpg" alt="Cover of Bayesian Econometric Methods" width="180" align="right">

Joshua Chan, Gary Koop, Dale J. Poirier and Justin L. Tobias, *Bayesian
Econometric Methods* (2nd ed., Cambridge University Press, Econometric
Exercises 7, 2019). <https://web.ics.purdue.edu/~jltobias/bayesmethods.html>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bem_data.py      # downloads the data once into ~/.cache/bem-data
```

```python
from bem_data import read
hprice = read("hprice")
```

The book is a set of exercises with worked solutions. The computational ones
(Chapters 11–20) come with Matlab programs and data, linked from one page per
chapter on the authors' site. [`bem_data.py`](bem_data.py) downloads the 26
data files that the programs load (1.3 MB; identical copies in several
exercise folders are downloaded once) and reads them the way Matlab's `load`
does, with column names where the authors give them.

| Ch. | Data sets |
|---:|---|
| 12 | `coaldata` (coal-mining disasters, 112 × 1), `hprice` (house prices, 546 × 12), `yankees` (97 × 8), `raw_cigdata` (production function, 39 × 4), `lightbulbdata` (1000 × 2) |
| 13 | `rats` (rat growth, 30 × 6) |
| 14 | `affdata2` (affairs, 601 × 15), `healthdata` (drinking and health, 1122 × 12), `tobit_data` (2477 × 7), `tradedata` (3081 × 1) |
| 15 | `responses` (17 × 30), `wages` (1000 × 1), `acsdata` (wage and education, 888 × 2) |
| 16 | `growth` (Fernández, Ley & Steel growth data, 72 countries × 42) |
| 17 | `realgdp` (US real GDP, 234 × 2) |
| 18 | `uspce_2015q4`, `usgdp_2015q4`, `freddata_q` (225 × 257), `usgdp` |
| 19 | `audusd`, `uscpi_2015q4`, `dff`, `sp500`, `nyse` |
| 20 | `us_macrodata` (inflation, unemployment, Fed funds, 219 × 4), `us_macrodata1` |

`path(name)` gives the raw file. `growth` is reshaped from 6 lines per
country to one row, as `ch16q3.m` does.

The authors' server uses a root certificate ("SSL.com TLS RSA Root CA 2022")
that older system trust stores lack, macOS's included. The module then
retries with the `certifi` bundle, or with `curl` if `certifi` is not
installed.

## Original code

[`original/`](original/) holds the 112 Matlab files linked from the chapter
pages, in one folder per chapter (`ch11/` … `ch20/`; the folders of the
Chapter 17–20 exercises follow the site's `code_for_exercise_k/` layout),
plus the read-me of the health data. They include the shared helper
functions (random number generators, densities, samplers) that each page
lists.

## Gaps

- Some programs load files that the site does not publish: `prod_function`,
  `nonparm_data`, `ordprob_dat`, `health_clean`, `stoch_front.out`,
  `postvar.out`, `ch2q2.out`, `ch17q7.out`. Each is written by one of the
  authors' programs (`clean_prodfun.m`, `gen_nonpdata.m`, `ord_prob.m`,
  `clean_healthdata.m`, `ch14q13dgp.m`, a first run of `ch13q2_000.m`,
  `ch11q3a.m`, a first run of the Chapter 19 `ARCH.m`), so they have to be
  rebuilt by running those programs; several are simulated.
- Chapters 1–10 are analytical exercises with no code or data.
- The two Chapter 20 spreadsheets (`US_macrodata.xls`, `macrodata_Q.xls`)
  are not used by any program and are not downloaded.
