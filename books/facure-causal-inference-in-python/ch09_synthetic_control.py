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
# # Chapter 9 — Synthetic Control
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 9, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch09.do`](stata/ch09.do).
#
# An online marketing campaign in three Brazilian cities; the outcome is
# daily app downloads as a percentage of the population. The treated series
# is the average of the three cities, and the 47 other cities are donors.
# The chapter fits the synthetic control (SC) as a regression, first
# unconstrained, then with non-negative weights summing to one; debiases it
# with cross-fitting over pre-period blocks; writes it as a weighted
# regression; and ends with the book's synthetic difference-in-differences
# (SC unit weights times SC time weights, then a weighted DiD).
#
# The book solves the constrained least squares with cvxpy (not a
# dependency here). `sp.synth` solves the same problem when every pre-period
# outcome is a special predictor with equal predictor weights
# (`v_method="equal"`, no rescaling); Stata's `synth` does too, with
# `customV()` set to the predictors' variances (it divides each predictor by
# its standard deviation first). `synth` reports weights rounded to three
# decimals, so both programs build the synthetic series from rounded
# weights, as in the Brave and True port. The covariate example (predictor
# weights chosen by L-BFGS on the loss) and the two 500-replication
# simulations are left out.
#
# Original code for this chapter:
# [`09-Synthetic-Control.ipynb`](original/causal-inference-in-python/09-Synthetic-Control.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import t as t_dist
from cip_data import read
from cipfit import Fit, coef, scalars

# %%
df = read("online_mkt.csv")
treated = list(df.query("treated==1")["city"].unique())
df_norm = df.assign(app_download_pct=100 * df["app_download"] / df["population"])
tr_period = df_norm.query("post==1")["date"].min()
print(treated, tr_period)

wide = df_norm.pivot(index="date", columns="city", values="app_download_pct")
y_co = wide.drop(columns=treated)
y_tr = wide[treated].mean(axis=1)
pre = wide.index < tr_period
y_pre_co, y_post_co = y_co[pre], y_co[~pre]
y_pre_tr, y_post_tr = y_tr[pre], y_tr[~pre]
print(y_pre_co.shape, y_post_co.shape)

# %% [markdown]
# ## Synthetic control as linear regression
#
# ```stata
# regress tr <47 donor columns> if pre, noconstant
# ```

# %%
names = {c: f"c{i + 1}" for i, c in enumerate(y_co.columns)}
reg_df = y_pre_co.rename(columns=names).assign(tr=y_pre_tr.to_numpy())
ols = sp.regress("tr ~ " + " + ".join(names.values()) + " - 1", data=reg_df)
ex9_1 = ols
weights_lr = ols.params[list(names.values())].to_numpy()
att_lr = y_post_tr - y_post_co.to_numpy() @ weights_lr
ex9_2 = scalars(att=att_lr.mean())
print(weights_lr.round(3), att_lr.mean())

# %% [markdown]
# ## The constrained synthetic control
#
# ```stata
# synth y y(1) y(2) ... y(61), trunit(99) trperiod(62) customV(<variances>)
# ```

# %%
dates = list(wide.index)
t_of = {d: i + 1 for i, d in enumerate(dates)}
T0 = int(pre.sum())


def sc_weights(y_co_block, y_tr_block, hold_out=()):
    """Simplex-constrained least squares of y_tr on the columns of y_co over
    the rows not in hold_out, via sp.synth; weights rounded as synth does."""
    long = (y_co_block.assign(_treated=y_tr_block).reset_index()
            .melt(id_vars=y_co_block.index.name or "index", var_name="unit", value_name="y"))
    long.columns = ["time", "unit", "y"]
    times = [t for t in y_co_block.index if t not in set(hold_out)]
    tmap = {t: i + 1 for i, t in enumerate(y_co_block.index)}
    long["time"] = long["time"].map(tmap)
    last = len(y_co_block) + 1
    # synth needs a post period: one dummy period after the fit window
    extra = pd.DataFrame({"time": last, "unit": long["unit"].unique(), "y": 0.0})
    long = pd.concat([long, extra], ignore_index=True)
    res = sp.synth(long, outcome="y", unit="unit", time="time", treated_unit="_treated",
                   treatment_time=last, special_predictors=[("y", tmap[t], "mean") for t in times],
                   v_method="equal", standardize_predictors=False, placebo=False)
    w = res.model_info["weights"].set_index("unit")["weight"]
    return w.reindex(y_co_block.columns).fillna(0.0).round(3)


w_sc = sc_weights(y_pre_co, y_pre_tr)
print(w_sc[w_sc > 0])
ex9_3 = scalars(**{f"w_{c}": v for c, v in w_sc[w_sc > 0].items()})
att_sc = y_post_tr - y_post_co @ w_sc
ex9_4 = scalars(att=att_sc.mean())
print("ATT:", att_sc.mean())

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15, 8), sharex=True)
ax1.plot(pd.to_datetime(wide.index), y_co @ w_sc, label="Synthetic Control")
ax1.plot(pd.to_datetime(wide.index), y_tr, label="Treated", ls="-.")
ax1.axvline(pd.Timestamp(tr_period), ls="dashed")
ax1.legend()
ax2.plot(pd.to_datetime(wide.index), y_tr - y_co @ w_sc, label="Effect")
ax2.axhline(0)
ax2.legend()
plt.show()

# %% [markdown]
# ## Debiased synthetic control
#
# Hold out each of K = 3 blocks of 20 pre-period dates, fit SC on the rest,
# estimate the bias on the hold-out block, subtract it from the post-period
# effect. The ATT is the average over blocks, with the book's standard error
# and a 90% t interval.

# %%
K = 3
block_size = int(min(np.floor(T0 / K), len(y_post_tr)))
blocks = np.split(np.array(y_pre_tr.index[-K * block_size:]), K)
atts_k = []
for b in blocks:
    w = sc_weights(y_pre_co, y_pre_tr, hold_out=b)
    bias = np.mean(y_pre_tr.loc[b] - y_pre_co.loc[b] @ w)
    atts_k.append(((y_post_tr - y_post_co @ w) - bias).mean())
atts_k = np.array(atts_k)
att = atts_k.mean()
se_hat = np.sqrt(1 + (K * block_size) / len(y_post_co)) * np.std(atts_k, ddof=1) / np.sqrt(K)
ci = att + np.array([-1, 1]) * t_dist.ppf(1 - 0.1 / 2, K - 1) * se_hat
print("atts_k:", atts_k, " ATT:", att, " SE:", se_hat, " 90% CI:", ci)
ex9_5 = scalars(att1=atts_k[0], att2=atts_k[1], att3=atts_k[2], att=att, se=se_hat)

# %% [markdown]
# ## SC as a weighted regression, and the book's synthetic DiD
#
# Donors get their SC weight, treated cities the treated share (3/50); a
# regression of the outcome on treated × post and date dummies with those
# weights gives the SC ATT. Time weights are an SC of the donors'
# post-period mean on the pre-period dates, with a free intercept (fitted
# here by demeaning both sides across donors); a DiD weighted by unit ×
# time weights is the synthetic DiD.
#
# ```stata
# regress app_download_pct tr_post i.date [aweight = unit_weight] if unit_weight >= 1e-10
# regress app_download_pct c.treated##c.post [aweight = weight] if weight > 1e-10
# ```

# %%
unit_w = w_sc.rename("unit_weight").rename_axis("city").reset_index()
df_with_w = (df_norm.assign(tr_post=df_norm["post"] * df_norm["treated"])
             .merge(unit_w, on="city", how="left")
             .fillna({"unit_weight": df_norm["treated"].mean()}))
d = df_with_w.query("unit_weight >= 1e-10")
mod = sp.regress("app_download_pct ~ tr_post + C(date)", data=d, weights="unit_weight")
ex9_6 = coef(mod, {"tr_post": "tr_post"})
print("SC as WLS:", mod.params["tr_post"])

# time weights: dates are the "donors", the 47 cities the "periods"
X_t = y_pre_co.T                       # 47 cities x 61 dates
target = y_post_co.mean(axis=0)        # each city's post-period mean
X_dm = X_t - X_t.mean(axis=0)
target_dm = target - target.mean()
X_dm.index = range(1, len(X_dm) + 1)
X_dm.index.name = "city_idx"
time_w = sc_weights(X_dm, pd.Series(target_dm.to_numpy(), index=X_dm.index))
print(time_w[time_w > 0])
ex9_7 = scalars(**{f"l{d.replace('-', '')}": v for d, v in time_w[time_w > 0].items()})

scdid_df = (df_with_w.merge(time_w.rename("time_weight").rename_axis("date").reset_index(),
                            on="date", how="left")
            .fillna({"time_weight": df_norm["post"].mean()})
            .assign(weight=lambda d: d["time_weight"] * d["unit_weight"]))
did_model = sp.regress("app_download_pct ~ treated*post", data=scdid_df.query("weight > 1e-10"),
                       weights="weight")
ex9_8 = coef(did_model, {"treated:post": "treated:post"})
print("SDID:", did_model.params["treated:post"])
