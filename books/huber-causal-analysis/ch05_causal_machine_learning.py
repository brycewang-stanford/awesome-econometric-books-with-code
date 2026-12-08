# ---
# jupyter:
#   jupytext:
#     formats: py:percent,ipynb
#   kernelspec:
#     display_name: Python 3
#     language: python
#     name: python3
# ---

# %% [markdown]
# # Chapter 5 — Causal Machine Learning
#
# Martin Huber, *Causal Analysis* (MIT Press, 2023), Chapter 5, R examples
# 25–32, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
#
# | Book (R) | StatsPAI | Stata (author's code) |
# |---|---|---|
# | `treatDML(y, d, x)` (causalweight; lasso, 3 folds) | `sp.dml(..., model="irm", ml_g="lasso", ml_m="lasso", n_folds=3)` | `ddml` with `cvlasso` |
# | `treatDML(..., MLmethod = "randomforest")` | `sp.dml(..., ml_g="rf", ml_m="rf")` | `ddml` with `rforest` |
# | `causal_forest(X, Y, W)`, `average_treatment_effect` (grf) | `sp.causal_forest(...)`, `.average_treatment_effect()` | `cate aipw` (Stata 19) |
# | `best_linear_projection(cf, A)` | `.best_linear_projection(...)` | `estat projection` |
# | `randomForest(CATE ~ .)`, `importance` | `sp.regression_forest(...)`, `.variable_importance()` | `rforest` |
# | `multi_arm_causal_forest`, `double_robust_scores`, `policy_tree` | `sp.multi_arm_forest(...)`, `.get_scores()`, `sp.policy_tree(..., scores=)` | — |
#
# **Nothing in this chapter is compared with Stata.** Every estimate rests on
# random sample splits and randomized learners (cross-validated lasso,
# random forests, honest causal forests), which neither R, Stata nor NumPy
# draw alike; the author's Stata code (`ddml`, `cate`) has the same property,
# and `cate` needs Stata 19. The results below are StatsPAI's, with a fixed
# seed; they are close to the book's, not equal.
#
# Original code for this chapter: R
# [`causal_analysis_R_examples.R`](original/causal_analysis_R_examples.R#L265-L327),
# Stata [`causal_analysis_stata_code.do`](original/causal_analysis_stata_code.do#L282-L343)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from hca_data import read

jc = read("JC")
XJ = list(jc.columns[1:29])  # JC[, 2:29], female ... alcoholmis

# %% [markdown]
# ## Example 25 — Double machine learning with lasso
#
# The effect of training in the first year (`trainy1`) on health after four
# years (`health48`), controlling for 28 pre-treatment covariates: the
# doubly robust (AIPW) score with cross-fitted lasso nuisances.

# %%
dml25 = sp.dml(jc, y="health48", treat="trainy1", covariates=XJ, model="irm",
               ml_g="lasso", ml_m="lasso", n_folds=3, random_state=1)
print(f"ATE {dml25.estimate:.4f} (SE {dml25.se:.4f}, p {dml25.pvalue:.4f})")

# %% [markdown]
# ## Example 26 — Double machine learning with random forests

# %%
dml26 = sp.dml(jc, y="health48", treat="trainy1", covariates=XJ, model="irm",
               ml_g="rf", ml_m="rf", n_folds=3, random_state=1)
print(f"ATE {dml26.estimate:.4f} (SE {dml26.se:.4f}, p {dml26.pvalue:.4f})")

# %% [markdown]
# ## Example 27 — Causal forest
#
# The share of weeks employed in the third year (`pworky3`) on first-year
# training: a generalized random forest for the conditional effects, the
# doubly robust average over them for the ATE.

# %%
cf = sp.causal_forest(Y=jc["pworky3"].to_numpy(), T=jc["trainy1"].to_numpy(),
                      X=jc[XJ].to_numpy(), random_state=1)
ate27 = cf.average_treatment_effect()
print(ate27)

# %% [markdown]
# ## Examples 28–29 — The distribution of the conditional effects
#
# A histogram of the estimated CATEs (out-of-bag predictions), and a
# regression of age on a dummy for a CATE above the median.

# %%
cate = np.asarray(cf.oob_effect()).ravel()
plt.hist(cate, bins=30)
plt.xlabel("CATE")
plt.show()
jc["highCATE"] = (cate > np.median(cate)).astype(float)
reg29 = sp.regress("age ~ highCATE", data=jc, robust="hc3")
print(reg29.params.round(4), reg29.std_errors.round(4))

# %% [markdown]
# ## Example 30 — Best linear projection on gender

# %%
print(cf.best_linear_projection(covariates=jc[["female"]].to_numpy()))

# %% [markdown]
# ## Example 31 — Which covariates predict the CATE?
#
# A random forest of the CATEs on the covariates and its variable importance.

# %%
rf31 = sp.regression_forest(pd.DataFrame({"cate": cate}).join(jc[XJ]), y="cate", covariates=XJ,
                            random_state=1)
print(rf31.variable_importance().sort_values(ascending=False).head(10).round(4))

# %% [markdown]
# ## Example 32 — Optimal policy learning
#
# On the NSW data (`lalonde`): doubly robust scores of training from a
# multi-arm causal forest, then the depth-2 tree in age, education and the
# no-degree dummy that maximises the average outcome.

# %%
ll = read("lalonde")
X = ["age", "educ", "nodegr", "married", "black", "hisp", "re74", "re75", "u74", "u75"]
maf = sp.multi_arm_forest(ll, y="re78", treat="treat", covariates=X, random_state=1)
gamma = np.asarray(maf.get_scores())
print(gamma.shape)  # one column: the score of treatment against control
tree = sp.policy_tree(ll, "re78", treat="treat", covariates=X,
                      policy_covariates=["age", "educ", "nodegr"], max_depth=2, scores=gamma.ravel())
print(tree["rules"])
