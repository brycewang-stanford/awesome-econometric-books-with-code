# Bauwens, Lubrano & Richard, *Bayesian Inference in Dynamic Econometric Models* — data and original code

<img src="cover.jpg" alt="Cover of Bayesian Inference in Dynamic Econometric Models" width="180" align="right">

Luc Bauwens, Michel Lubrano and Jean-François Richard, *Bayesian Inference in
Dynamic Econometric Models* (Oxford University Press, Advanced Texts in
Econometrics, 1999). <https://academic.oup.com/book/6350>

**Status: groundwork only.** The book's data and the authors' code are in
place; the StatsPAI version of its examples and the check against Stata 18
are not written yet.

**Porting plan:** [`PORTING.md`](PORTING.md) lists the chapters to write, each example with its original code, data, StatsPAI function and Stata command, and this book's pitfalls. The general instructions are in the repository's [`PORTING.md`](../../PORTING.md).

## Data

```bash
pip install -r ../../requirements.txt
python bld_data.py      # downloads the data once into ~/.cache/bld-data
```

```python
from bld_data import read
fx = read("excusdgm")
```

Bauwens publishes part of the book's data and programs on his page,
<https://perso.uclouvain.be/luc.bauwens/Bayes/bayesian.htm>, one zip file
per example. [`bld_data.py`](bld_data.py) downloads the five zip files that
hold data (2.5 MB) and reads the files the way the GAUSS programs do (`load
x[r,c] = file`). 8 data sets:

| Data set | Book | Contents | Rows × cols |
|---|---|---|---|
| `wd` | §7.2.4 | end-use electricity demand on working days (`WD.ASC`); `CDAH.G` picks and orders the columns | 282 × 20 |
| `excusdgm` | §7.3, 7.6.3 | USD/DM exchange rate and its first difference, monthly from 1960 | 378 × 3 |
| `france_consumption` | §8.5.1 | France, real consumption, nominal disposable income, deflator, 1946Q1–1991Q4 | 184 × 4 |
| `fig5c8` | §8.5.2, Fig. 8.5 | annual differences of US GNP and IPI, 1961Q1–1994Q1 | 133 × 3 |
| `usargdp` | §8.5.2 | US real GDP, 1960Q1–1994Q1 (source of `fig5c8`) | 137 × 2 |
| `usaipi` | §8.5.2 | US industrial production, 1960M1–1994M3 (source of `fig5c8`) | 411 × 2 |
| `money_demand` | §5, 9.3.5.1 | Belgian money, GNP, CPI and interest rate, 30 annual observations | 30 × 4 |
| `imports` | §9.3.5.2 | Belgian imports, prices, income, exchange rate, seasonal dummies, 81 quarters | 81 × 8 |

`path("WD.ASC")` etc. give the raw files. In `france_consumption` the
authors' missing-value code −9999.99 becomes `NaN` (12 quarters of
disposable income).

## Original code

[`original/`](original/) holds 35 files, one folder per zip file: the GAUSS
programs (`.prg`, `.g`) for the heteroskedasticity example (§7.2.4), the
ARCH/GARCH examples (§7.3, 7.6.3), the money demand (§9.3.5.1) and import
demand (§9.3.5.2) examples and the random number generators of Appendix B;
the BRP command file for the money demand example; the authors' read-me files;
and the `.OUT` files with the programs' printed results.

## Gaps

- The page offers "part of the data and programs". Chapter 8 has data but no
  programs; the other chapters have neither. The rest is available from the
  authors on request only.
- The years of the money demand data and the quarters of the import data
  are not given in the files or read-me files.
- The programs are in GAUSS and the money demand's poly-t results come from
  BRP, a DOS executable; neither can be run here.
