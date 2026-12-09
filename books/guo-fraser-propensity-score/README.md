# Guo and Fraser, *Propensity Score Analysis* — in StatsPAI

<img src="cover.jpg" alt="Cover of Propensity Score Analysis" width="180" align="right">

Shenyang Guo and Mark W. Fraser, *Propensity Score Analysis: Statistical
Methods and Applications* (2nd ed., SAGE, 2015). Support site:
<https://ssw.unc.edu/psa/>. The authors' Stata syntax, section by section,
is re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata: 134 of 142 results identical, 2 within 1e-2, 6 differ, each one explained: 7 are bootstrap standard errors of `sp.psmatch2` local linear matching (the effects themselves agree), 1 a table of 42 pooled effects where one collinear design differs by 5e-4.** Full report:
[`parity/PARITY.md`](parity/PARITY.md).
The porting plan with every example of the book is in [`PORTING.md`](PORTING.md).

## Run it

```bash
pip install statspai jupytext
python psa_data.py                 # downloads the data once; also writes the shared bootstrap resamples
python ch05_matching.py            # or open notebooks/ch05_matching.ipynb
```

The Stata reference runs are in [`stata/`](stata/) (`cd stata; stata-mp -b do ch05.do`); run
`python psa_data.py` first, since chapter 9 reads the bootstrap resamples it writes. They need
the user-written commands `psmatch2`, `rbounds` and `nnmatch` (SSC / Stata Journal st0072).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Counterfactual framework: five selection scenarios](ch03_selection_scenarios.py) | [ipynb](notebooks/ch03_selection_scenarios.ipynb) | [do](stata/ch03.do) | 20/20 ✅ |
| 4 | [Sample selection and the treatment-effects model](ch04_treatment_effects_model.py) | [ipynb](notebooks/ch04_treatment_effects_model.ipynb) | [do](stata/ch04.do) | 14/14 ✅ |
| 5 | [Propensity score matching and related models](ch05_matching.py) | [ipynb](notebooks/ch05_matching.ipynb) | [do](stata/ch05.do) | 56/56 ✅ |
| 6 | [Propensity score subclassification](ch06_subclassification.py) | [ipynb](notebooks/ch06_subclassification.ipynb) | [do](stata/ch06.do) | 15/15 ✅ |
| 7 | [Propensity score weighting](ch07_weighting.py) | [ipynb](notebooks/ch07_weighting.ipynb) | [do](stata/ch07.do) | 9/9 ✅ |
| 8 | [Matching estimators](ch08_matching_estimators.py) | [ipynb](notebooks/ch08_matching_estimators.ipynb) | [do](stata/ch08.do) | 9 ✅ · 1 ⚠️ |
| 9 | [Kernel and local linear matching, DiD](ch09_kernel_matching_did.py) | [ipynb](notebooks/ch09_kernel_matching_did.ipynb) | [do](stata/ch09.do) | 3 ✅ · 1 ⚠️ · 6 ❌ |
| 10 | [Multiple doses](ch10_dose_gps.py) | [ipynb](notebooks/ch10_dose_gps.ipynb) | [do](stata/ch10.do) | 5/5 ✅ |
| 11 | [Selection bias and sensitivity analysis](ch11_sensitivity.py) | [ipynb](notebooks/ch11_sensitivity.ipynb) | [do](stata/ch11.do) | 3/3 ✅ |

Where the book's procedure cannot be rerun, the book's own saved results are
used downstream: the matched samples of chapter 5 (the greedy matches follow
an unseeded random sort; the optimal matches come from R `optmatch`), the
boosted scores (`boost` is a Windows plug-in), and the 50 imputations of
chapters 4 and 8. The greedy matching itself (`psmatch2 …, noreplacement
descending`) is rerun on a random sort order drawn once in NumPy that both
Stata and Python read, and every pair agrees. Bootstrap standard errors
(chapter 9) use 50 resamples drawn the same way, so they match each other
but not the book.

What the differences are:

- ❌ `sec9_4_1_bw06`, `_bw05`, `_bw01`, `sec9_4_1_trim2`, `_trim5`,
  `sec9_4_2_llr`, ⚠️ `sec9_4_1_trim10`: **StatsPAI problem** — the effects
  of `sp.psmatch2(method="llr", llr_stata_compat=True)` agree with
  psmatch2's, but the bootstrap standard errors differ by 1% to 15%. In some
  resamples the kernel window of a treated case holds one control drawn
  several times (rows at the same score): psmatch2's `lpoly` returns that
  control's outcome, `sp.psmatch2` leaves the treated case out, so those
  resamples give another effect. With `bw(.8)` the two agree.
- ⚠️ `sec8_4_2_mi_nn`: **StatsPAI difference** — 41 of the 42 pooled
  effects agree to 1e-6; the high-dose design `hi_g5int` differs by 5e-4
  because two of its 50 imputations differ. There the controls used as
  matches are exactly collinear in the bias-adjustment regression; Stata
  omits a covariate, StatsPAI solves the regression without dropping one.
- Sample standard errors of `nnmatch` (SATE, SATT, SATC) are not available
  in StatsPAI: chapter 8 compares the population ones, and the ATC is the ATT
  of the reversed treatment.

**Not covered:**

- the book's own matching runs in chapter 5: the greedy runs sort at random
  without a seed (they are rerun on a shared order instead), the Mahalanobis
  schemes (`psmatch2 …, mahal()`: `sp.psmatch2` has no `mahal()`), R
  `optmatch` full/variable matching (no Stata counterpart), `boost`; Guo's
  `imbalance` and `hodgesl` programs (no StatsPAI function);
- the Mplus structural equation models of Sections 6.5.3 and 7.3.3
  (`sp.path_analysis` has no groups or weights);
- the Hirano–Imbens `gpscore` / `doseresponse` of Sections 10.5 and 10.6.2;
- the Monte Carlo study of Section 11.2 (10,000 replications of 14 designs
  drawn with Stata's own random numbers by `corr2data`);
- the SAS data generation of chapter 3, graphs and descriptive listings.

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
