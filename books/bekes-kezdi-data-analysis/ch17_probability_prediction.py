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
# # Chapter 17 — Probability Prediction and Classification
#
# Békés and Kézdi, *Data Analysis for Business, Economics, and Policy*,
# Chapter 17, with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Case study *Predicting firm exit: probability and classification*
# (Bisnode, Hungarian firms alive in 2012, exit by 2014). The authors' code
# is in R only:
# [`ch17-predicting-firm-exit.R`](original/ch17-predicting-firm-exit/ch17-predicting-firm-exit.R)
# (data from [`ch17-firm-exit-data-prep.R`](original/ch17-predicting-firm-exit/ch17-firm-exit-data-prep.R),
# whose output `bisnode_firms_clean.csv` is in the authors' data repository).
# Stata reference, written for this port: [`stata/ch17.do`](stata/ch17.do).
#
# **What is ported.** The linear probability and logit models X1–X5, the
# average marginal effects, five-fold cross-validated RMSE and AUC, the
# classification of the holdout set (ROC points, confusion tables), and the
# threshold search with the loss function (a false negative costs 10 times
# a false positive). **What is not.** The logit LASSO (`glmnet` with a
# cross-validated penalty), the classification tree and the random forest:
# StatsPAI has none of them with these options, and Stata has no built-in
# random forest.
#
# The training/holdout split (80/20) and the five folds are random
# (`createDataPartition`, `trainControl`); they are drawn once in `bk_sim.py`
# and shared with Stata (not stratified by the outcome), so the numbers
# differ from the book's.

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from bk_data import read
from bk_sim import draws
from bkfit import mg, scalars, stats

# %% [markdown]
# ## Data and the predictor sets

# %%
firms = read("bisnode_firms_clean.csv")
print(firms.shape, "default rate", round(firms["default"].mean(), 4))
ex17_1_summ = scalars(**{f"{s}_{v}": stats(firms[v], s).params[s]
                         for v in ("default", "sales_mil", "sales_mil_log", "age", "profit_loss_year_pl")
                         for s in ("N", "mean", "sd", "min", "max")})

flags = lambda suffix: [c for c in firms.columns if c.endswith(suffix)]
rawvars = ["curr_assets", "curr_liab", "extra_exp", "extra_inc", "extra_profit_loss", "fixed_assets",
           "inc_bef_tax", "intang_assets", "inventories", "liq_assets", "material_exp", "personnel_exp",
           "profit_loss_year", "sales", "share_eq", "subscribed_cap"]
qualityvars = ["balsheet_flag", "balsheet_length", "balsheet_notfullyear"]
engvar = ["total_assets_bs", "fixed_assets_bs", "liq_assets_bs", "curr_assets_bs", "share_eq_bs",
          "subscribed_cap_bs", "intang_assets_bs", "extra_exp_pl", "extra_inc_pl", "extra_profit_loss_pl",
          "inc_bef_tax_pl", "inventories_pl", "material_exp_pl", "profit_loss_year_pl", "personnel_exp_pl"]
engvar2 = ["extra_profit_loss_pl_quad", "inc_bef_tax_pl_quad", "profit_loss_year_pl_quad", "share_eq_bs_quad"]
engvar3 = flags("flag_low") + flags("flag_high") + flags("flag_error") + flags("flag_zero")
d1 = ["d1_sales_mil_log_mod", "d1_sales_mil_log_mod_sq", "flag_low_d1_sales_mil_log", "flag_high_d1_sales_mil_log"]
hr = ["female", "ceo_age", "flag_high_ceo_age", "flag_low_ceo_age", "flag_miss_ceo_age", "ceo_count",
      "labor_avg_mod", "flag_miss_labor_avg", "foreign_management"]
firm = ["age", "age2", "new", "i.ind2_cat", "i.m_region_loc", "i.urban_m"]
inter1 = ["i.ind2_cat#age", "i.ind2_cat#age2", "i.ind2_cat#d1_sales_mil_log_mod", "i.ind2_cat#sales_mil_log",
          "i.ind2_cat#ceo_age", "i.ind2_cat#foreign_management", "i.ind2_cat#female", "i.ind2_cat#i.urban_m",
          "i.ind2_cat#labor_avg_mod"]
inter2 = ["sales_mil_log#age", "sales_mil_log#female", "sales_mil_log#profit_loss_year_pl",
          "sales_mil_log#foreign_management"]
X = {1: ["sales_mil_log", "sales_mil_log_sq", "d1_sales_mil_log_mod", "profit_loss_year_pl", "i.ind2_cat"],
     2: ["sales_mil_log", "sales_mil_log_sq", "d1_sales_mil_log_mod", "profit_loss_year_pl", "fixed_assets_bs",
         "share_eq_bs", "curr_liab_bs", "curr_liab_bs_flag_high", "curr_liab_bs_flag_error", "age",
         "foreign_management", "i.ind2_cat"],
     3: ["sales_mil_log", "sales_mil_log_sq"] + firm + engvar + d1,
     4: ["sales_mil_log", "sales_mil_log_sq"] + firm + engvar + engvar2 + engvar3 + d1 + hr + qualityvars}
X[5] = X[4] + inter1 + inter2


def design(df: pd.DataFrame, terms) -> pd.DataFrame:
    """The columns of a Stata varlist: ``i.x`` a dummy for each level but the
    lowest; ``a#b`` the products (a dummy for each level but the lowest of a
    factor) -- the main effects are in the model already, as in R's ``a*b``."""
    def part(t):
        if t.startswith("i."):
            v = t[2:]
            return {f"{v}_{k}": (df[v] == k).astype(float) for k in sorted(firms[v].unique())[1:]}
        return {t: df[t].astype(float)}

    cols = {}
    for t in terms:
        if "#" in t:
            a, b = (part(x) for x in t.split("#"))
            cols.update({f"{ka}_X_{kb}": va * vb for ka, va in a.items() for kb, vb in b.items()})
        else:
            cols.update(part(t))
    return pd.DataFrame(cols, index=df.index)


# string variables as Stata's encode (codes in alphabetical order)
firms["m_region_loc"] = firms["m_region_loc"].map({"Central": 1, "East": 2, "West": 3})


def frame(df, terms):
    D = design(df, terms)
    return pd.concat([df[["default"]], D], axis=1), "default ~ " + " + ".join(D.columns)


# %% [markdown]
# ## Linear probability and logit models on the full sample

# %%
data, f = frame(firms, X[1])
ex17_2_ols_x1 = sp.regress(f, data=data)
ex17_2_logit_x1 = sp.logit(f, data=data)
data, f = frame(firms, X[2])
ex17_2_logit_x2 = sp.logit(f, data=data)
# margins, dydx(): the numeric predictors of X2
ex17_2_logit_x2_me = mg(sp.margins(ex17_2_logit_x2, data, variables=X[2][:-1]))
data, f = frame(firms, X[4])
ex17_2_ols_x4 = sp.regress(f, data=data)
# A few flags predict exit perfectly: their maximum-likelihood coefficient is
# infinite, and where an optimizer stops is arbitrary. As Stata's logit (without
# asis), sp.logit drops them with the firms they predict; the CV models below keep
# them (perfect_prediction="keep", Stata's asis, R's glm), which matters little
# for predicted probabilities.
ex17_2_logit_x4 = sp.logit(f, data=data)
print(pd.DataFrame({"logit X2": ex17_2_logit_x2.params[X[2][:-1]], "AME": ex17_2_logit_x2_me.params[X[2][:-1]]}).round(3))

# %% [markdown]
# ## Training and holdout sets; five-fold cross-validation of the logits

# %%
firms = firms.merge(draws("ch17_firms"), on="comp_id", how="left")
firms = firms.sort_values("u_split", kind="mergesort").reset_index(drop=True)
n_train = int(np.floor(0.8 * len(firms)))
train = firms.iloc[:n_train].sort_values("u_fold", kind="mergesort").reset_index(drop=True)
holdout = firms.iloc[n_train:].copy()
rank = np.arange(1, len(train) + 1)
train["fold"] = 0
for i in range(1, 6):
    train.loc[(train["fold"] == 0) & (rank <= (i / 5) * len(train)), "fold"] = i
ex17_3_split = scalars(n_train=len(train), n_holdout=len(holdout), default_train=train["default"].mean(),
                       default_holdout=holdout["default"].mean())


def auc(y, p) -> float:
    """Area under the ROC curve (Mann-Whitney; ties count one half), as
    pROC's ``auc`` and Stata's ``roctab``."""
    y, p = np.asarray(y), np.asarray(p, float)
    r = pd.Series(p).rank().to_numpy()
    n1, n0 = (y == 1).sum(), (y == 0).sum()
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def best_threshold(y, p, prevalence, cost=10.0):
    """pROC's ``coords(roc, "best", best.method = "youden",
    best.weights = c(cost, prevalence))``: the thresholds (midpoints between
    adjacent distinct predictions) that maximize sensitivity + r specificity,
    r = (1 - prevalence) / (cost prevalence); all ties are returned."""
    y, p = np.asarray(y), np.asarray(p, float)
    u = np.unique(p)
    cuts = np.concatenate([[-np.inf], (u[:-1] + u[1:]) / 2, [np.inf]])
    pos, neg = (y == 1), (y == 0)
    sens = np.array([(p[pos] >= c).mean() for c in cuts])
    spec = np.array([(p[neg] < c).mean() for c in cuts])
    r = (1 - prevalence) / (cost * prevalence)
    score = sens + r * spec
    best = np.flatnonzero(np.isclose(score, score.max(), rtol=0, atol=1e-12))
    fp = np.array([((p >= cuts[b]) & neg).sum() for b in best])
    fn = np.array([((p < cuts[b]) & pos).sum() for b in best])
    return cuts[best], fp, fn


prev = train["default"].mean()
cv = {}
for m in X:
    rmse, aucs, thr, loss = [], [], [], []
    for k in range(1, 6):
        fit_d, f = frame(train[train["fold"] != k], X[m])
        r = sp.logit(f, data=fit_d, perfect_prediction="keep")
        test = train[train["fold"] == k]
        p = np.asarray(r.predict(design(test, X[m])), float)
        y = test["default"].to_numpy()
        rmse.append(np.sqrt(((p - y) ** 2).mean()))
        aucs.append(auc(y, p))
        t, fp, fn = best_threshold(y, p, prev)
        thr += list(t)
        loss += list((fp * 1 + fn * 10) / len(y))
    cv.update({f"rmse_X{m}": np.mean(rmse), f"auc_X{m}": np.mean(aucs),
               f"threshold_X{m}": np.mean(thr), f"loss_X{m}": np.mean(loss)})
ex17_3_cv = scalars(**cv)
print(pd.DataFrame({s: [cv[f"{s}_X{m}"] for m in X] for s in ("rmse", "auc", "threshold", "loss")},
                   index=[f"X{m}" for m in X]).round(4))

# %% [markdown]
# ## The holdout set: model X4 fitted on the training set

# %%
fit_d, f = frame(train, X[4])
best = sp.logit(f, data=fit_d, perfect_prediction="keep")
holdout["p"] = np.asarray(best.predict(design(holdout, X[4])), float)
y = holdout["default"].to_numpy()
hold = {"rmse": np.sqrt(((holdout["p"] - y) ** 2).mean()), "auc": auc(y, holdout["p"]),
        "mean_p": holdout["p"].mean()}
for name, t in (("t50", 0.5), ("tmean", holdout["p"].mean()), ("topt", cv["threshold_X4"])):
    pred = (holdout["p"] >= t).to_numpy()
    hold.update({f"{name}_tn": (~pred & (y == 0)).sum(), f"{name}_fn": (~pred & (y == 1)).sum(),
                 f"{name}_fp": (pred & (y == 0)).sum(), f"{name}_tp": (pred & (y == 1)).sum()})
hold["loss_topt"] = (hold["topt_fp"] * 1 + hold["topt_fn"] * 10) / len(y)
ex17_4_holdout = scalars(**hold)
# true and false positive rates at thresholds 0.05, 0.10, ..., 0.75
roc_pts = {}
for j in range(1, 16):
    t = j / 20
    pred = (holdout["p"] >= t).to_numpy()
    roc_pts[f"tpr_{j}"] = (pred & (y == 1)).sum() / (y == 1).sum()
    roc_pts[f"fpr_{j}"] = (pred & (y == 0)).sum() / (y == 0).sum()
ex17_4_roc = scalars(**roc_pts)
print(pd.Series(hold).round(4))

fig, ax = plt.subplots(figsize=(5, 5))
ax.plot([roc_pts[f"fpr_{j}"] for j in range(1, 16)], [roc_pts[f"tpr_{j}"] for j in range(1, 16)], "o-")
ax.plot([0, 1], [0, 1], color="grey", lw=0.8)
ax.set(xlabel="False positive rate", ylabel="True positive rate", title="Logit X4, holdout set")
plt.show()

# %%
PARITY_NOTES = {}
