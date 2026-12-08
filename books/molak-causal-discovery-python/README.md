# Molak, *Causal Inference and Discovery in Python* — in StatsPAI

<img src="cover.jpg" alt="Cover of Causal Inference and Discovery in Python" width="180" align="right">

Aleksander Molak, *Causal Inference and Discovery in Python: Unlock the
secrets of modern causal machine learning with DoWhy, EconML, PyTorch and
more* (Packt, 2023).
<https://github.com/PacktPublishing/Causal-Inference-and-Discovery-in-Python>

The book is already in Python; its notebooks (NumPy, statsmodels, DoWhy,
EconML, LightGBM, gCastle, causal-learn, CausalPy) are re-run here with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and, wherever a
number has a Stata counterpart, checked against Stata 18.

**Parity with Stata: all 43 comparable results identical (43 ✅).** Most of
the book has no Stata counterpart: causal discovery (Chapters 13–14), the
LightGBM meta-learners and uplift models (Chapters 9–10) and the deep-learning
estimators (Chapter 11). Those parts are run with StatsPAI and shown, not
compared; each chapter checks the pieces Stata can reproduce instead (the
regression, matching and weighting estimators, linear versions of DML and the
meta-learners, the conditional-independence tests behind PC and FCI, the
LiNGAM weights, the synthetic-control weights). Full report:
[`parity/PARITY.md`](parity/PARITY.md); notes on StatsPAI (in Chinese):
[`StatsPAI问题汇总-molak-causal-discovery-python-done.md`](../../StatsPAI-problems/StatsPAI问题汇总-molak-causal-discovery-python-done.md).

## Run it

```bash
pip install statspai jupytext scikit-learn
python cidp_data.py            # downloads the book's data once
python ch09_ml_estimators.py   # or open notebooks/ch09_ml_estimators.ipynb
```

Each script writes the data it simulates to `~/.cache/cidp-data/sim/`
(or `$CIDP_CACHE/sim`); the Stata reference runs in [`stata/`](stata/) read
them from there, so run a chapter's script before its do-file. Set
`OMP_NUM_THREADS=1` on a busy machine: scikit-learn's boosting otherwise
oversubscribes the cores (Chapter 10 runs about 5 minutes single-threaded).

## Chapters

| Ch. | Topic | Notebook | Stata | Parity |
|---:|---|---|---|:-:|
| 1 | [Simpson's paradox, correlation](ch01_simpson.py) | [ipynb](notebooks/ch01_simpson.ipynb) | [do](stata/ch01.do) | 1/1 ✅ |
| 2 | [Pearl's ladder: observations, interventions](ch02_ladder.py) | [ipynb](notebooks/ch02_ladder.ipynb) | [do](stata/ch02.do) | 4/4 ✅ |
| 3 | [Regression, confounders, colliders](ch03_regression.py) | [ipynb](notebooks/ch03_regression.ipynb) | [do](stata/ch03.do) | 7/7 ✅ |
| 5 | [Chains, forks and colliders](ch05_forks_colliders.py) | [ipynb](notebooks/ch05_forks_colliders.ipynb) | [do](stata/ch05.do) | 3/3 ✅ |
| 6 | [Back-door, front-door, instruments](ch06_do_calculus.py) | [ipynb](notebooks/ch06_do_calculus.ipynb) | [do](stata/ch06.do) | 5/5 ✅ |
| 7 | [The DoWhy four steps: front-door, DML, refuters, GCM](ch07_dowhy.py) | [ipynb](notebooks/ch07_dowhy.ipynb) | [do](stata/ch07.do) | 4/4 ✅ |
| 8 | [DML vs linear regression, selection bias](ch08_dml_vs_lr.py) | [ipynb](notebooks/ch08_dml_vs_lr.ipynb) | [do](stata/ch08.do) | 2/2 ✅ |
| 9 | [Matching, IPW, meta-learners, doubly robust](ch09_ml_estimators.py) | [ipynb](notebooks/ch09_ml_estimators.ipynb) | [do](stata/ch09.do) | 6/6 ✅ |
| 10 | [Heterogeneous effects, uplift on Hillstrom](ch10_econml_uplift.py) | [ipynb](notebooks/ch10_econml_uplift.ipynb) | [do](stata/ch10.do) | 7/7 ✅ |
| 11 | [Deep CATE benchmark, synthetic control](ch11_text_and_synth.py) | [ipynb](notebooks/ch11_text_and_synth.ipynb) | [do](stata/ch11.do) | 1/1 ✅ |
| 13 | [Causal discovery: PC, GES, LiNGAM, NOTEARS](ch13_discovery.py) | [ipynb](notebooks/ch13_discovery.ipynb) | [do](stata/ch13.do) | 2/2 ✅ |
| 14 | [FCI with a hidden confounder](ch14_advanced_discovery.py) | [ipynb](notebooks/ch14_advanced_discovery.ipynb) | [do](stata/ch14.do) | 1/1 ✅ |

Chapter 4 (graphs) has only drawing code; Chapters 12 and 15 have no
notebook.

**Why the numbers are not always the book's.** Chapters 1–3, the Chapter 6
commute example and Chapter 11.1's benchmark data are seeded in the book and
reproduced exactly. Chapters 5–8 set no seed, and the data of Chapters 13–14
come from gCastle's generators (not a dependency here), so the port seeds its
own draws (`np.random.seed(45)`; 18 in Ch. 13 and 11 in Ch. 14, the book's
seeds) and the numbers are close to, not equal to, the book's. StatsPAI and
Stata always read the same saved data. Where the book's estimator is not the
one Stata has, the difference is explained in the chapter:

- DoWhy's IPW uses scikit-learn's `LogisticRegression()`, which is
  L2-penalised by default; the port and Stata fit an unpenalised logit
  (earnings ATE 10,315.7 vs the book's 10,313.6; drug 0.0542 vs 0.0481).
- DoWhy's `distance_matching` takes one neighbour and breaks ties
  arbitrarily; `sp.match(method="nnmatch")` and `teffects nnmatch` keep the
  ties (10,382 vs 10,118).
- DoWhy's front-door, EconML's DML and DoWhy-GCM counterfactuals are
  reproduced with their linear building blocks: two regressions
  (`sp.frontdoor` takes only a 0/1 treatment), `sp.dml` with linear
  learners on fixed folds (Stata: manual cross-fitting,
  [`xfitols.ado`](stata/xfitols.ado), [`plrse.ado`](stata/plrse.ado)), and
  abduction with `sp.regress`.
- The meta-learners (S, T, X, DR, R), the uplift models and the boosted DML
  use scikit-learn's `HistGradientBoostingRegressor` / `GradientBoostingRegressor`
  in place of LightGBM; they are printed next to the book's MAPEs and
  expected responses. As Stata-checkable anchors, Chapters 9–10 estimate
  regression adjustment (`teffects ra`) and AIPW (`teffects aipw`) on the
  same data.
- The causal-discovery chapters compare what the algorithms are built from:
  the Fisher-z partial-correlation tests behind PC and FCI (`pcorr`) and the
  LiNGAM weights (least squares on the earlier variables in the causal order).
  The learned graphs, with SHD / F1 counted as gCastle's `MetricsDAG`
  ([`cdfit.shd_f1`](cdfit.py)), are shown. `sp.fci` finds the book's PAG
  (X o→ Y, X o–o Z, Q o→ Y).
- The synthetic control of Chapter 11.2 is fitted twice: the Bayesian
  weighted-sum model with `sp.synth(method="bayesian")` (posterior means
  0.093 / 0.086 / 0.821 against CausalPy's 0.08 / 0.09 / 0.84; shown), and
  the frequentist simplex-constrained fit with `sp.synth(method="classic")`,
  which Stata reproduces exactly in Mata.

Not covered: DECI (causica), TARNet and SNet (CATENets), CausalBERT, the
additive-noise model with GAMs and HSIC, NOTEARS-MLP and GOLEM, PC with χ²
and Cressie–Read tests, FCI with the KCI test and with background knowledge,
`gcm.arrow_strength`, EconML's `CausalForestDML` and `effect_interval`, the
LightGBM randomisation check of Chapter 10, and the graph drawings and plots.

## Data

```bash
pip install -r ../../requirements.txt
python cidp_data.py      # downloads the data once into ~/.cache/cidp-data
```

```python
from cidp_data import read, label_mapping
df = read("hillstrom_clean")
codes = label_mapping()          # {"control": 0, "womans_email": 1, "mens_email": 2}
```

[`cidp_data.py`](cidp_data.py) downloads the `data/` folder of the
publisher's repository, pinned to commit `6955808`. Total download: about
7.8 MB. Chapters 1–8, 13 and 14 simulate their data in the notebooks; only
Chapters 9–11 read files.

| Data set | Used in | Rows × cols |
|---|---|---|
| `ch_01_drug_data` | Ch. 9 (the Simpson's paradox table of Ch. 1) | 4 × 5 |
| `ml_earnings` | Ch. 9, meta-learners | 200 × 3 |
| `ml_earnings_interaction_train` | Ch. 9–10 | 5,000 × 4 |
| `ml_earnings_interaction_test` | Ch. 9–10 | 100 × 4 |
| `hillstrom_clean` | Ch. 9–10, Hillstrom e-mail marketing experiment | 64,000 × 15 |
| `hillstrom_original` | raw Hillstrom data | 64,000 × 12 |
| `manga` | raw input of `manga_processed` | 221 × 9 |
| `manga_processed` | Ch. 11.1, causal inference with text (CausalBert) | 221 × 5 |
| `gt_social_media_data` | Ch. 11.2, synthetic control (CausalPy) | 181 × 5 |
| `data_11_{no,with}_interaction_{train,test}` | made by `Extras_01__DGPs.ipynb`; no chapter reads them | 1,800 / 200 × 22 |

Also in the folder: `hillstrom_clean_label_mapping.json` (via
`label_mapping()`) and `shpitser_thesis1.grapl`, a causal graph no notebook
reads (via `path()`).

## Original code

[`original/`](original/), 23 files (6.6 MB, mostly notebook outputs): the
publisher's notebooks for Chapters 1–11, 13 and 14 (Chapter 11 has two;
Chapters 12 and 15 have none), saved with their outputs; the extra and
errata notebooks; the CausalBert model code of Chapter 11; and the conda
environment files. MIT.

## Gaps

- The StatsPAI features the book needs and StatsPAI lacks (continuous-treatment
  front-door, χ² / KCI tests in PC and FCI, FCI background knowledge, GCM
  counterfactuals, ANM / HSIC, nonlinear NOTEARS, GOLEM, DECI, deep CATE
  estimators) are listed in the notes on StatsPAI.
- Causal discovery, the LightGBM meta-learners and the deep-learning
  estimators have no Stata counterpart, so their results are shown, not
  compared.
