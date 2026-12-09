# Enders, *Applied Econometric Time Series* — in StatsPAI

<img src="cover.jpg" alt="Cover of Applied Econometric Time Series" width="180" align="right">

Walter Enders, *Applied Econometric Time Series* (4th ed., Wiley, 2015).
[Author's book site](https://time-series.net/home). The author's RATS
programs for the examples of Chapters 2–7 are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.48.0): 282 of 289 results identical, 7
within 1e-2, none differ.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext xlrd
python aets_data.py                 # downloads the book's data once
python ch03_volatility.py           # or open notebooks/ch03_volatility.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`python aets_data.py`
first: it writes the CSV copies the do-files read). Example ids carry the
page of the RATS program they follow: `sec3_158_garch_t` is the t-GARCH of
`AETS4p158.RPF`.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 2 | [Stationary time-series models](ch02_stationary_models.py) | [ipynb](notebooks/ch02_stationary_models.ipynb) | [do](stata/ch02.do) | 56/56 ✅ |
| 3 | [Modeling volatility](ch03_volatility.py) | [ipynb](notebooks/ch03_volatility.ipynb) | [do](stata/ch03.do) | 54 ✅ · 7 ⚠️ |
| 4 | [Models with trend (unit roots)](ch04_trends_unit_roots.py) | [ipynb](notebooks/ch04_trends_unit_roots.ipynb) | [do](stata/ch04.do) | 56/56 ✅ |
| 5 | [Multiequation time-series models](ch05_multiequation.py) | [ipynb](notebooks/ch05_multiequation.ipynb) | [do](stata/ch05.do) | 28/28 ✅ |
| 6 | [Cointegration and error-correction models](ch06_cointegration.py) | [ipynb](notebooks/ch06_cointegration.ipynb) | [do](stata/ch06.do) | 35/35 ✅ |
| 7 | [Nonlinear models and breaks](ch07_nonlinear.py) | [ipynb](notebooks/ch07_nonlinear.ipynb) | [do](stata/ch07.do) | 53/53 ✅ |

Chapter 1 (difference equations) has only a simulation plot.

**How the numbers compare with the book's.** RATS's `boxjenk` minimises the
conditional sum of squares; here every ARMA model is fitted by exact
maximum likelihood on both sides, so the coefficients differ from the
printed tables in the third digit. RATS's GARCH with lagged returns as
regressors is written as AR disturbances (`sp.garch(ar=2)`, Stata
`arch, ar(1/2)`), the same model up to the intercept and the first two
observations. Everything else (least squares, VARs, Johansen, unit-root
and threshold regressions, nonlinear least squares) is the book's
computation.

What the differences are (all 7 ⚠️ in Chapter 3, GARCH models):

- **Numerical Hessians (5 ⚠️).** The GARCH-in-mean, TARCH and EGARCH of
  the oil price (MA(1) mean), and the t-TARCH and t-EGARCH of the NYSE
  returns: log likelihoods equal, estimates within 2e-5, standard errors
  within 5e-4 (4e-3 for the t-EGARCH). `sp.garch` takes numerical
  derivatives for these models, Stata its own.
- **A coefficient near zero (1 ⚠️).** The ARCH(12) of the NYSE returns:
  log likelihoods equal to 1e-12; the largest difference (7e-4) is in
  α1 = 0.00026, which the likelihood hardly pins down.
- **Derived (1 ⚠️).** The Engle–Ng sign-bias regression on the IGARCH
  standardised residuals: a coefficient of −0.0075 differs by 1.1e-4.

The t-TARCH of page 158 has α = arch + tarch = −0.022 at Stata's maximum;
`sp.garch(constraints="positive_variance")` drops the default α ≥ 0 and
reaches it.

Not covered (listed in each chapter's first cell): the spread's ARCH(2),
GARCH(2, 1) and GARCH(1, 2) of page 136 (Stata does not converge, or stops
at a lower local maximum than `sp.garch`); variance regressors (`sp.garch`
1.48.0 puts regressors in the mean only) and multivariate GARCH (CCC, DCC,
VECH, BEKK) with its volatility impulse responses (no StatsPAI
counterpart); transfer-function models with rational lags; HEGY and Perron
tests with an unknown break as packaged procedures (their regressions are
covered); Bai–Perron multiple breaks (shown, not compared: no Stata
command); the threshold bootstrap and the Monte Carlo impulse-response
bands; the Enders–Granger example of page 464 (wrong data on the site);
simulations, the neural network and plots.

## Data

```bash
pip install -r ../../requirements.txt xlrd
python aets_data.py      # downloads the data once into ~/.cache/aets-data (and CSV copies for Stata)
```

```python
from aets_data import read, CHAPTER
q = read("quarterly")    # U.S. interest rates, prices, money and output, quarterly, 1960-2012
```

**Where the data come from.** Enders posts the data of the 4th edition as 25
Excel files on <https://time-series.net/data_sets>.
[`aets_data.py`](aets_data.py) downloads them once (about 1.3 MB) and
`read(name)` returns the first sheet with the spreadsheet's column names, as
the RATS programs read it (`data(format=xls,org=columns)`). 22 files are
Excel 97 `.xls`, which pandas reads only with the `xlrd` package (not in
`requirements.txt` yet); three of them (`y_break`, `sim_2`, `lstar`) are in
the older Excel 5 format, which pandas' other reader, calamine, cannot open.
The site's file names carry upload numbers, not versions.

| Ch. | Data set | Rows × cols |
|---:|---|---|
| 1-2 | `quarterly`, `real` | 212 × 19, 264 × 7 |
| 2 | `y_break`, `sim_2` | 150 × 2, 100 × 4 |
| 3 | `exrates_daily`, `nyse_returns`, `oil` | 3,350 × 4, 3,271 × 3, 1,382 × 2 |
| 4 | `break`, `panel`, `rgdp` (same as `real`), `laglength`, `erstest` | 100 × 3, 133 × 9, 264 × 7, 200 × 2, 200 × 6 |
| 5 | `italy`, `terrorism`, `enders_holt`, `exrates` | 72 × 3, 164 × 3, 456 × 5, 161 × 11 |
| 6 | `coint6`, `coint_ppp` | 100 × 3, 479 × 8 |
| 7 | `lstarbreak`, `terror_types`, `sim_tar`, `taylor`, `unrate`, `granger`, `lstar` | 250 × 2, 132 × 11, 200 × 3, 114 × 4, 642 × 4, 273 × 9, 250 × 2 |

(The site lists `quarterly` and `real` under no chapter; `CHAPTER` in the
module gives them 1.)

## Original code

[`original/`](original/): the author's RATS programs for the examples of the
4th edition, `TextExamples/AETS4pNNN.RPF` for the example on page NNN (40
programs), with the RATS procedures they call (`cusumtests.src`,
`dfunit.src`, `egtestresids.src`, `endersgranger.src`, `threshtest.src`),
from `TextExamples.zip` on the site's *Manuals & Code* page (45 files).

## Gaps

- The Stata, EViews, RATS and SAS instructor's manuals (answers to the
  exercises) are given by Wiley to adopting instructors only.
- The site also posts the data in SAS format (20 of the 25 files) and data for
  the author's *RATS Programming Manual*; neither is used here.
- No licence is stated for the data or the programs.
- `enders_granger.xls` on the site holds monthly rates for 1979–2002, not the
  quarterly 1958–1994 series that the program of page 464 reads, so that
  example cannot be reproduced.
- `terrorism.xls` starts in 1970Q1 (164 quarters); the program of page 309
  sets its calendar to start in 1970Q4. The port takes the file's dates:
  1979Q4 is observation 40.
