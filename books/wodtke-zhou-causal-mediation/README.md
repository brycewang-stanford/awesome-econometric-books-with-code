# Wodtke and Zhou, *Causal Mediation Analysis* — in StatsPAI

<img src="cover.jpg" alt="Title card for Causal Mediation Analysis" width="180" align="right">

Geoffrey T. Wodtke and Xiang Zhou, *Causal Mediation Analysis* (Cambridge
University Press, 2026). Book site: <https://causalmedanalysis.github.io/>.
The authors' Stata programs for chapters 3–6 are re-run with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18 (the authors' module `cmed` and Stata's own `mediate`,
`margins` and `teffects`), one number at a time.

**Parity with Stata: 44 of 44 results identical (to 1e-4, most to 1e-8).**
Full report: [`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in
Chinese):
[`StatsPAI问题汇总-wodtke-zhou-causal-mediation-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-wodtke-zhou-causal-mediation-done.md).
Much of the book is **not covered**: its inverse-probability-weighting,
regression-with-residuals, multiply robust and debiased machine-learning
mediation estimators have no StatsPAI counterpart (see below).

## Run it

```bash
pip install statspai jupytext
python cma_data.py                  # downloads the book's data once
python ch03_natural_effects.py      # or open notebooks/ch03_natural_effects.ipynb
```

The Stata reference runs are [`stata/ch03.do`](stata/ch03.do) …
[`stata/ch06.do`](stata/ch06.do) (run from `stata/`; they read the data from
`~/.cache/cma-data` or `$CMA_CACHE` and load the pinned `cmed` from
[`original/cmed/`](original/cmed/)). `cmed` always bootstraps, so they run it
with `reps(2)` and compare point estimates only.

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 3 | [Natural direct and indirect effects](ch03_natural_effects.py) | [ipynb](notebooks/ch03_natural_effects.ipynb) | [do](stata/ch03.do) | 17/17 ✅ |
| 4 | [Exposure-induced confounding, interventional effects](ch04_exposure_induced_confounding.py) | [ipynb](notebooks/ch04_exposure_induced_confounding.ipynb) | [do](stata/ch04.do) | 4/4 ✅ |
| 5 | [Multiple mediators, path-specific effects](ch05_path_specific_effects.py) (Table 5.4 = Table 4.1) | [ipynb](notebooks/ch05_path_specific_effects.ipynb) | [do](stata/ch05.do) | 17/17 ✅ |
| 6 | [Multiply robust and DML estimators (Table 6.1: RA, IPW, AIPW)](ch06_ml_mediation.py) | [ipynb](notebooks/ch06_ml_mediation.ipynb) | [do](stata/ch06.do) | 6/6 ✅ |

Chapters 1–2 and 7 have no code.

What to know about the comparisons:

- **`cmed sim` is a Monte Carlo estimator** (2,000 draws). StatsPAI
  integrates exactly, so those rows are compared with the exact value:
  Stata 18 `mediate`, or a Gauss–Hermite integral in Mata where `mediate`
  refuses the model (logit outcome, linear mediator). `cmed sim`'s own
  numbers differ in the third digit (Table 3.3 NIE −.00863 against the exact
  −.00901).
- **`cmed linear` evaluates at the covariate means;** `sp.mediate(inference="robust")`
  averages over the sample. With linear models and no covariate
  interactions they are the same number.
- **Several mediators at once** (Table 5.2) and **path-specific effects from
  linear models** (`cmed linear ..., paths`, Tables 5.5, 5.8) have no
  StatsPAI function: [`cmfit.py`](cmfit.py) builds them from `sp.regress`
  fits with `linmed`'s product-of-coefficient formulas (`linmed`, `linpath`).
- **Pure imputation of path-specific effects** (Tables 5.6, 5.9):
  `sp.mediate_paths` follows the book's text and its R package (regress the
  imputations on C among the D = 0 units); `cmed impute ..., paths`
  regresses them on D and C in the whole sample, which the authors note
  "differs slightly from the text". The Stata reference for these rows is
  [`stata/rpathimp.ado`](stata/rpathimp.ado), the text's estimator written
  in Stata; `cmed`'s numbers are printed in the notebook's markdown.
- **IPW and AIPW in Table 6.1:** the book's programs censor the weights at
  the 1st/99th centiles within each arm. `sp.ipw(truncate=)` takes
  percentiles over both arms (ATE −0.151 against −0.170), so the censored
  estimators are written out with `sp.logit` and `sp.regress`; the
  uncensored ones (`sp.ipw`, `sp.aipw(cross_fit=False, trim=0.0)`,
  `sp.g_computation`) are compared with `teffects`.
- **Choices made in this port** (no one was asked): the CDE of a model
  without D × M is the coefficient of D (`sp.four_way_decomposition` always
  includes the interaction); `sp.margins(at={M: v})` is called once per
  value (StatsPAI 1.47.0 refuses a list; fixed on its main branch);
  `sp.mediate_interventional` is shown for Table 4.3's design but not
  compared, since it fits a different model.

## Not covered

- Inverse probability weighting of natural, controlled direct,
  interventional and path-specific effects (`cmed ipw`: Tables 3.4–3.5, 3.7,
  4.4–4.5, 5.2, 5.5, 5.8; Figures 3.7–3.8, 4.9).
- Regression with residuals (`cmed linear Y M (L) D = C`, `rwrlite`,
  `rwrcde`: Tables 4.2, 4.5; Figures 4.9–4.10).
- The simulation estimator of interventional effects (`cmed sim ... (L)`,
  Table 4.3) and the custom Monte Carlo of Figure 4.9 (its three models are
  compared).
- Covariate interactions `cxd cxm lxm` (Tables 3.2, 4.2, 4.5); the
  imputation CDE with `cxd cxm` of Table 3.3 is compared.
- Multiply robust and DML mediation estimators (`cmed mr`, `cmed dml`,
  the programs `mrvent`, `dmlvent`: Tables 6.2–6.5, NLSY79 and Crimean
  Tatars) and the forest DML ATE of Table 6.1.
- All bootstrap intervals and p-values (2,000 replications on seeds that
  depend on the core count) and the plots.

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
