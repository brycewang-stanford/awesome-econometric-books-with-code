# ISLP: *An Introduction to Statistical Learning with Applications in Python* — in StatsPAI

<img src="cover.jpg" alt="Cover of An Introduction to Statistical Learning with Applications in Python" width="180" align="right">

Gareth James, Daniela Witten, Trevor Hastie, Robert Tibshirani and Jonathan
Taylor,
[*An Introduction to Statistical Learning with Applications in Python*](https://www.statlearning.com/)
(Springer, 2023, free online). Each chapter ends with a lab. The labs use
statsmodels, scikit-learn, lifelines and the authors' `ISLP` package. Here
every lab cell that StatsPAI and Stata can both compute deterministically
is redone with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI)
and checked against Stata 18, one number at a time.

**Parity with Stata (StatsPAI 1.51.1): 97 of 98 results identical (✅ ≤ 1e-4 relative); the
other one is a permutation p-value, within Monte Carlo error of Stata's
(🎲). No ⚠️ and no ❌.**
The comparisons cover:

- least squares with interactions, orthogonal polynomials, VIFs, prediction
  and confidence intervals, leverage and nested-model F tests;
- logistic and Poisson regression, LDA, QDA, naive Bayes and k-nearest
  neighbours (posterior probabilities and confusion tables);
- the validation set, leave-one-out and k-fold cross-validation, and the
  bootstrap (with the lab's own splits, folds and draws);
- forward stepwise selection by Cp, ridge and lasso (coefficients and
  cross-validation curves), principal components regression and partial
  least squares;
- B-splines, natural splines, step functions and a least-squares GAM;
- Kaplan–Meier curves, log-rank tests and Cox regression (Efron ties);
- principal components (loadings, eigenvalues), k-means and hierarchical
  clustering (complete, average and single linkage);
- one-sample, paired and two-sample t-tests, Bonferroni, Holm and
  Benjamini–Hochberg adjustments, Tukey's HSD and a permutation test.

The full report is in [`parity/PARITY.md`](parity/PARITY.md).
The book's lab notebooks are in [`original/`](original/).

## Run it

```bash
pip install statspai jupytext
python ch03_linear_regression.py   # or open notebooks/ch03_linear_regression.ipynb
python isl_data.py                 # only for the Stata run: exports the data as .dta
```

**Where the data come from.** The labs load their data with
`ISLP.load_data(name)`. [`isl_data.py`](isl_data.py) returns the same frame
without installing ISLP. It downloads the CSV once from a fixed commit of
the [ISLP repository](https://github.com/intro-stat-learning/ISLP) and
applies the same conversions as `load_data`: categoricals, the month and
hour order of `Bikeshare`, and the gene names of `Khan`. `USArrests`
(Chapter 12) comes from a fixed commit of
[Rdatasets](https://github.com/vincentarelbundock/Rdatasets), as the lab's
`get_rdataset` would fetch it.

`python isl_data.py` writes every data set the chapters use as a `.dta`
file into `~/.cache/islp-data` (or `$ISLP_CACHE`). Categoricals become
labelled integers in the category order of pandas, so `i.var` in Stata
drops the same first level as the book's `ModelSpec`. The do-files in
[`stata/`](stata/) read those files.

**Splits, folds and draws.** The labs split the data with scikit-learn
(`train_test_split`, `KFold`, `ShuffleSplit`) and bootstrap with NumPy's
`default_rng`. The chapter scripts draw them with the book's seeds and save
them to `<cache>/draws/`; the do-files read them, so both programs use the
very same rows. Bootstrap samples are saved as frequency weights. The
Chapter 11 call-center data and the Chapter 13 simulated samples are saved
the same way. Run a chapter script before its do-file.

## Chapters

| Ch. | Lab | Notebook | Stata | Parity |
|:-:|---|---|---|---|
| 3 | [Linear regression](ch03_linear_regression.py) | [ipynb](notebooks/ch03_linear_regression.ipynb) | [do](stata/ch03.do) | 12/12 ✅ |
| 4 | [Classification](ch04_classification.py) | [ipynb](notebooks/ch04_classification.ipynb) | [do](stata/ch04.do) | 18/18 ✅ |
| 5 | [Resampling methods](ch05_resampling.py) | [ipynb](notebooks/ch05_resampling.ipynb) | [do](stata/ch05.do) | 10/10 ✅ |
| 6 | [Linear model selection and regularization](ch06_model_selection.py) | [ipynb](notebooks/ch06_model_selection.ipynb) | [do](stata/ch06.do) | 15/15 ✅ |
| 7 | [Moving beyond linearity](ch07_nonlinear.py) | [ipynb](notebooks/ch07_nonlinear.ipynb) | [do](stata/ch07.do) | 9/9 ✅ |
| 8 | [Tree-based methods](ch08_trees.py) | [ipynb](notebooks/ch08_trees.ipynb) | — | run only |
| 9 | [Support vector machines](ch09_svm.py) | [ipynb](notebooks/ch09_svm.ipynb) | — | run only |
| 11 | [Survival analysis and censored data](ch11_survival.py) | [ipynb](notebooks/ch11_survival.ipynb) | [do](stata/ch11.do) | 13/13 ✅ |
| 12 | [Unsupervised learning](ch12_unsupervised.py) | [ipynb](notebooks/ch12_unsupervised.ipynb) | [do](stata/ch12.do) | 9/9 ✅ (PCA, clustering) |
| 13 | [Multiple testing](ch13_multiple_testing.py) | [ipynb](notebooks/ch13_multiple_testing.ipynb) | [do](stata/ch13.do) | 11 ✅ + 1 🎲 |

Not covered:

- **Chapter 2.** It is an introduction to Python, NumPy, pandas and
  graphics.
- **Chapter 10 (deep learning).** It needs PyTorch, which is not a
  dependency of this repository.
- **Trees, random forests, boosting and SVMs (Chapters 8 and 9), matrix
  completion (Chapter 12) and smoothing splines (Chapter 7).** StatsPAI
  1.48.0 has none of these. The scripts run the lab's scikit-learn or NumPy
  code and print its numbers, but nothing is compared: Stata has no
  built-in counterpart, or the numbers depend on the implementation. The
  lab's best-subset search (`l0bnb`), BART and smoothing-spline GAMs
  (`pygam`) are left out.
- **`lowess` (Chapter 7).** The lab's statsmodels `lowess` robustifies the
  fit with three reweighting passes and evaluates it on a grid; Stata's
  `lowess` has no reweighting passes and smooths only at the data points.
  It is run as in the lab, not compared.
- **The rest of the Chapter 12 lab.** The correlation-based dissimilarity is
  computed on a new sample drawn without a seed, and the NCI60 analysis of
  Section 12.5.4 is not ported yet (its data are not fetched by
  `isl_data.py`). The lab's k-means keeps the best of 20 random starts;
  here both programs start from the first K rows, which reaches the same
  solution on the lab's data.
- **Two cells whose numbers are not well defined.** In the Caravan data,
  147 of the 1,000 test customers have tied nearest neighbours, so the KNN
  predictions depend on the implementation. The Caravan logistic regression
  has quasi-complete separation, so its maximum-likelihood estimates do not
  exist (`sp.logit` says so). Both are run but not compared.
- **The lab's plug-in false discovery rate for 100 Khan genes (Chapter
  13).** It is run but not compared.
- **Figures.**

## Where the StatsPAI code needed care

| Lab (Python) | StatsPAI | Stata | Why |
|---|---|---|---|
| `poly('lstat', 2)`, `bs(...)`, `ns(...)` | the formula terms `poly()`, `bs()` and `ns()` in `sp.regress` | `isl_poly()` / `isl_bspline()` in Mata ([`isl_setup.do`](stata/isl_setup.do)); `mkspline ..., cubic` | `poly()` and `ns()` (StatsPAI 1.48.0) and `bs()` give ISLP's columns exactly. Natural splines are compared on the fit (R², fitted curve), since `mkspline` spans the same space with another basis. A `poly()` fit predicts on new rows only while the data frame it was fitted on is still alive, so the scripts keep it in a variable |
| `LDA`, `QDA`, `GaussianNB`, `KNeighborsClassifier` (scikit-learn) | `sp.discrim(method="lda" / "qda" / "naive_bayes" / "knn")` | `discrim lda/qda/knn, priors(proportional)`; naive Bayes in Stata code | scikit-learn 1.9 divides the LDA / QDA covariances by n (n_k); the book's output, like Stata and `sp.discrim`'s default, uses n − K (n_k − 1). `GaussianNB` divides by n_k: `variance="ml"` |
| `contrast('hr', 'sum')` | sum-to-zero columns built by hand | the same columns | StatsPAI lists factor terms first; the do-file follows its order |
| `Stepwise.first_peak` with Cp | `sp.stepwise(method="forward", criterion="cp", path=True)`, `sp.regress` for the chosen model | the same search in Mata | StatsPAI's Cp is leaps' RSS/σ̂² − n + 2p; the lab's (RSS + 2pσ̂²)/n is σ̂²(Cp + n)/n, the same ranking |
| `PLSRegression(scale=True)` | `sp.pls` | NIPALS in Mata | Stata has no PLS command. The lab's CV averages the five fold errors with equal weights; `sp.pls(foldid=)` pools them, so the folds are looped |
| `ElasticNet.path(..., l1_ratio=0)` (ridge) | `sp.glmnet(alpha=0, lambda_=λ·sd(y))` | closed form in Mata | `sp.glmnet` follows R glmnet and scales y by its sd (divisor n) first |
| `ElasticNetCV(l1_ratio=1)` (lasso) | `sp.glmnet(alpha=1)` on each fold | `lasso linear ..., selection(none) lambda() penaltywt()` | Stata re-standardizes and rescales the weights; weights 1/sd and λ × their mean undo that |
| `PCA` + `LinearRegression` | `sp.pca`, `sp.regress` | `pca`, `regress` | the sign of a component is arbitrary: both report a positive first loading |
| `KaplanMeierFitter`, `logrank_test`, `CoxPHFitter` | `sp.kaplan_meier`, `sp.survival.logrank_test`, `sp.cox(ties="efron")` | `sts`, `sts test`, `stcox, efron` | lifelines uses Efron ties; Stata's default is Breslow |
| `multipletests` | `sp.adjust_pvalues` | in Mata | — |
| `pairwise_tukeyhsd` | `sp.oneway(compare="tukey")` | `pwmean, mcompare(tukey)` | — |
| `KMeans(n_init=20)`, `AgglomerativeClustering` | `sp.kmeans(start="firstk")`, `sp.hclust` | `cluster kmeans, start(firstk)`, `cluster completelinkage` / `averagelinkage` / `singlelinkage` | random k-means++ starts cannot be redrawn in Stata; the first K rows reach the lab's solution. Cluster numbers differ between programs, so cluster sizes are compared |
| `cross_validate(..., cv=392)` (LOOCV) | `sp.cv_error(folds="loo")` | 392 refits | the lab's 10-fold CV weights the folds equally, `sp.cv_error(foldid=)` by size, so the folds are looped |
| permutation test with `rng.shuffle` | the same | `permute` | the lab prints 1 − p (0.9602); p is compared, as a Monte Carlo number |

Where the book's printed number differs from the exact one: the ridge
validation error for λ = 0.01 (134214.0 in the book) and the smallest lasso
CV error (114690.73) come from scikit-learn's default stopping tolerance.
StatsPAI and Stata agree on 134521.25 and 114660.09. For the ridge number,
scikit-learn with a tight tolerance gives 134521.25 too.
