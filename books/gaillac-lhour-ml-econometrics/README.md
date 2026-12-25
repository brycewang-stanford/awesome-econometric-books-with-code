# Gaillac and L'Hour, *Machine Learning for Econometrics* — in StatsPAI

<img src="cover.jpg" alt="Cover of Machine Learning for Econometrics" width="180" align="right">

Christophe Gaillac and Jérémy L'Hour,
*Machine Learning for Econometrics* (Oxford University Press, 2025). The
authors' code
([github.com/jeremylhour/ml4econometrics](https://github.com/jeremylhour/ml4econometrics),
MIT licence) is a set of Python notebooks and R programs: high-dimensional
regression, double selection and double machine learning, IV with many
instruments and controls, heterogeneous effects and synthetic control. Here
every chapter whose code produces a number is redone with
[StatsPAI](https://github.com/brycewang-stanford/StatsPAI) and checked
against Stata 18, one number at a time. The authors' files are in
[`original/`](original/) (commit `f82e49d`).

**Parity with Stata (StatsPAI 1.63.0): 61 of 65 results identical, 1 within 1e-2, 3 at the same optimum with other weights (🎯).** The ⚠️ is the nested search for the predictor weights, which has many local optima: each program stops at its own (pre-1989 RMSPE 1.7562 in StatsPAI, 1.7541 in Stata). The 🎯 use placebo fits of four states that are exact, so that the donor weights are not unique; the criterion and the 35 states with unique weights agree. The do-file runs `synth`'s own solver for the placebo fits, without `synth`'s rounding of the weights to 0.001 ([`stata/synthw.ado`](stata/synthw.ado)). Compared: logit coefficients and the
AUC; ridge paths, OLS and singular values; the post-selection densities of
Leeb and Pötscher; naive post-selection, double selection and cross-fitted
double selection on 20 shared simulation draws; the LaLonde experimental
estimate and a DML ATT on the book's folds; OLS, 2SLS, LIML and Fuller with
3 to 219 instruments (Card; Angrist–Krueger; BLP) and the post-lasso IV of
Chernozhukov, Hansen and Spindler; within-county 2SLS; the rigorous lasso of
Figure 8.1; JTPA OLS and IV; Fisher permutation tests on a 61-point grid;
synthetic-control weights, placebo MSPEs, p-values and confidence intervals
by test inversion. Full report: [`parity/PARITY.md`](parity/PARITY.md).

## Run it

```bash
pip install statspai jupytext pyreadr wooldridge
python gl_data.py                  # downloads the data once (about 5 MB)
python ch06_iv.py                  # or open notebooks/ch06_iv.ipynb
```

**Where the data come from.** [`gl_data.py`](gl_data.py) downloads the
book's data from fixed URLs into `~/.cache/gl-ml4e-data` (or `$GL_CACHE`):
`hdm::BLP` and `plm::Crime` from the CRAN mirrors of those packages at fixed
commits (BLP is a list of a data frame and two matrices, which `pyreadr`
cannot read, so the module has a small reader of R's serialisation format),
Angrist and Krueger's `asciiqob` and the JTPA file from Angrist's data
archive, the NSW and PSID samples from Dehejia's pages, Abadie, Diamond and
Hainmueller's `MLAB_data.txt` from a Wayback Machine copy of Hainmueller's
Synth for MATLAB (the book's URL is gone), and Card's data from the
`wooldridge` package (the extract of `ivmodel::card.data`). Every chapter
script writes the data sets and its simulation draws to the cache as CSV, and
the do-files in [`stata/`](stata/) read them, so both programs use the same
numbers and the same random draws: run a chapter script before its do-file.
`ch05_methodology.py` runs the book's random forests and boosting and takes
about ten minutes.

## Chapters

| Ch. | Topic | Results | Notebook | Stata | Parity |
|---:|---|---|---|---|:-:|
| 1 | [Introduction](ch01_introduction.py) | logit classifier and its ROC curve (Figure 1.1) | [ipynb](notebooks/ch01_introduction.ipynb) | [do](stata/ch01.do) | 2/2 ✅ |
| 2 | [Statistical tools](ch02_statistical_tools.py) | ridge path, ridgeless limit and singular values (Lemma 2.1) | [ipynb](notebooks/ch02_statistical_tools.ipynb) | [do](stata/ch02.do) | 12/12 ✅ |
| 4 | [Variable selection](ch04_variable_selection.py) | density of the post-selection estimator (Figures 4.1–4.2) | [ipynb](notebooks/ch04_variable_selection.ipynb) | [do](stata/ch04.do) | 3/3 ✅ |
| 5 | [Double selection, LaLonde](ch05_methodology.py) | regularisation bias, double selection with and without cross-fitting (Table 5.1, Figure 5.1); experimental benchmark and DML ATT | [ipynb](notebooks/ch05_methodology.ipynb) | [do](stata/ch05.do) | 6/6 ✅ |
| 6 | [IV with many instruments](ch06_iv.py) | Card, Angrist–Krueger, BLP: OLS, 2SLS, LIML, Fuller, post-lasso IV | [ipynb](notebooks/ch06_iv.ipynb) | [do](stata/ch06.do) | 18/18 ✅ |
| 7 | [Panel IV](ch07_extensions.py) | crime in North Carolina: within 2SLS, selection among 288 controls and 98 instruments | [ipynb](notebooks/ch07_extensions.ipynb) | [do](stata/ch07.do) | 2/2 ✅ |
| 8 | [Heterogeneous effects](ch08_heterogeneity.py) | rigorous lasso by treatment arm (Figure 8.1); JTPA OLS and IV; causal and IV forests (not compared) | [ipynb](notebooks/ch08_heterogeneity.ipynb) | [do](stata/ch08.do) | 6/6 ✅ |
| 10 | [Synthetic control](ch10_synthetic_control.py) | Fisher permutation tests; Proposition 99: weights, placebo study, confidence intervals | [ipynb](notebooks/ch10_synthetic_control.ipynb) | [do](stata/ch10.do) | 12 ✅ · 1 ⚠️ · 3 🎯 |

**Not ported.** Chapter 3 has no code. Chapter 6's Nevo cereal application
(the data are not public), the lasso step of the Angrist–Krueger program (a
lasso on some 700 dummies for 302,855 men) and its weak-instrument
simulation (R's random numbers, 500 `rlassoIV` runs); Chapter 7's panel
simulation (it sources `rlasso_cluster.R`, which is not in the repository);
Chapter 9 (policy learning on a JTPA file, `jtpa2.dta`, that is not
published); Chapter 11 (nowcasting from private data and a module,
`src.stats_tools`, that is not in the repository); Chapters 12–14 (text
processing with fastText, NLTK and Hugging Face tokenizers, which are not
econometrics); Chapter 15 (exercises, a PDF).

**Where the book's code and this port part ways.**
- The book's own lasso (a FISTA solver stopped at a relative change of
  1e-6) is replaced by `sp.shrinkage(..., method="lasso",
  standardize=False)`, the same objective solved to convergence (Stata:
  `lasso2 ..., unitloadings`). The book's 10,000 replications of Table 5.1
  are cut to 20 shared draws.
- Simulations the book draws with R (`set.seed`) are drawn with NumPy here,
  so their numbers differ from the book's figures; the Python notebooks'
  draws (Chapters 1 and 5) are the book's own.
- Bugs in the posted code are fixed and described in the scripts: the
  LaLonde DML loop takes the outcome prediction from the treatment model;
  `CrimeIV.R` stops at a column-naming error before its large model; the
  conformal section of the synthetic-control notebook uses undefined
  variables (not run).
- Synthetic control: the deterministic version uses Stata's regression-based
  V (`sp.synth(v_method="regression")`); the book's nested search is run as
  well, and its weights differ between programs, as they do between any
  two optimisers.
