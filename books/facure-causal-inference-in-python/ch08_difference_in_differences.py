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
# # Chapter 8 — Difference-in-Differences
#
# Facure, *Causal Inference in Python* (O'Reilly, 2023), Chapter 8, with
# [StatsPAI](https://github.com/brycewang-stanford/StatsPAI). Stata
# reference: [`stata/ch08.do`](stata/ch08.do).
#
# An offline marketing campaign switched on in some cities, and daily app
# downloads before and after: the 2×2 DiD from group means, the same number
# as a regression and as two-way fixed effects (TWFE) with clustered
# standard errors, an event-study-style loop over dates, a block bootstrap,
# DiD across regions with a saturated model and a doubly robust version,
# and finally staggered adoption, where TWFE fails and a saturated
# cohort × date model (and Callaway–Sant'Anna) recover the effect.
#
# The block bootstrap is run but not compared (Stata cannot reproduce
# NumPy's resampling).
#
# Original code for this chapter:
# [`08-Difference-in-Differences.ipynb`](original/causal-inference-in-python/08-Difference-in-Differences.ipynb)
# ([sources and licence](original/README.md)).

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp
from cip_data import read
from cipfit import Fit, coef, effect, scalars

ATT = "treated:post"

# %% [markdown]
# ## The 2×2 DiD
#
# ```stata
# collapse (mean) downloads, by(treated post)
# ```

# %%
mkt_data = read("short_offline_mkt_south.csv")
print(mkt_data.head())

did_data = mkt_data.groupby(["treated", "post"])["downloads"].mean()
y0_est = did_data.loc[(1, 0)] + (did_data.loc[(0, 1)] - did_data.loc[(0, 0)])
att = did_data.loc[(1, 1)] - y0_est
true_att = mkt_data.query("post==1 & treated==1")["tau"].mean()
print("ATT:", att, " true ATT:", true_att)

pre = mkt_data.query("post==0").groupby("city")["downloads"].mean()
post = mkt_data.query("post==1").groupby("city")["downloads"].mean()
delta_y = (post - pre).rename("delta_y").to_frame().join(mkt_data.groupby("city")["treated"].max())
att_delta = (delta_y.query("treated==1")["delta_y"].mean()
             - delta_y.query("treated==0")["delta_y"].mean())
ex8_1 = scalars(att=att, true_att=true_att, att_delta=att_delta)

# %% [markdown]
# ## DiD as a regression
#
# On city × period means, then on the daily data; with city and period
# (date) fixed effects, and with standard errors clustered by city.
#
# ```stata
# regress downloads c.treated##c.post                       // city x period means
# regress downloads c.treated#c.post i.city i.post
# regress downloads c.treated##c.post                       // daily data
# regress downloads c.treated#c.post i.city i.date
# regress downloads c.treated#c.post i.city i.date, vce(cluster city)
# ```

# %%
did_city = (mkt_data.groupby(["city", "post"])
            .agg(downloads=("downloads", "mean"), date=("date", "min"), treated=("treated", "max"))
            .reset_index())

ex8_2 = sp.regress("downloads ~ treated*post", data=did_city)
ex8_3 = coef(sp.regress(f"downloads ~ {ATT} + C(city) + C(post)", data=did_city), {ATT: ATT})
ex8_4 = sp.regress("downloads ~ treated*post", data=mkt_data)
twfe = f"downloads ~ {ATT} + C(city) + C(date)"
ex8_5 = coef(sp.regress(twfe, data=mkt_data), {ATT: ATT})
m = sp.regress(twfe, data=mkt_data, cluster="city")
ex8_6 = coef(m, {ATT: ATT})
print("ATT:", m.params[ATT], m.conf_int().loc[ATT].to_numpy())
ex8_7 = coef(sp.regress(f"downloads ~ {ATT} + C(city) + C(post)", data=did_city, cluster="city"),
             {ATT: ATT})

# %% [markdown]
# `sp.feols` absorbs the two sets of fixed effects instead of estimating
# dummies (Stata `reghdfe`); the clustered standard error is the same here
# because `reghdfe` drops the city effects, nested in the clusters, from the
# degrees-of-freedom count as `sp.feols` does.
#
# ```stata
# reghdfe downloads c.treated#c.post, absorb(city date) vce(cluster city)
# ```

# %%
fe = sp.feols("downloads ~ tp | city + date", data=mkt_data.assign(tp=mkt_data["treated"] * mkt_data["post"]),
              vcov={"CL1": "city"})
ex8_8 = coef(fe, {"tp": ATT})
print(fe.summary())

# %% [markdown]
# ### Block bootstrap (not compared)

# %%
def block_sample(df, unit_col):
    units = df[unit_col].unique()
    sample = np.random.choice(units, size=len(units), replace=True)
    return df.set_index(unit_col).loc[sample].reset_index(level=[unit_col])


def est_fn(df):
    # A resample with no treated city has no treated × post column; the book's
    # statsmodels fit (pseudo-inverse) reports 0 for it, and so does this.
    return sp.regress(twfe, data=df).params.get(ATT, 0.0)


np.random.seed(123)
stats = [est_fn(block_sample(mkt_data, "city")) for _ in range(200)]
print("bootstrap 95% CI:", np.percentile(stats, [2.5, 97.5]))

# %% [markdown]
# ### The effect date by date
#
# For each date, keep the pre-period and that date; `post` marks the date.
# Dates before the campaign give placebo estimates.
#
# ```stata
# foreach d of local dates {
#     regress downloads c.treated#c.tp i.city i.date if date == "`d'" | post == 0 & date <= "`d'", vce(cluster city)
# }
# ```

# %%
def did_date(df, date):
    df_date = (df.query("date==@date | post==0").query("date <= @date")
               .assign(post=lambda d: (d["date"] == date).astype(int)))
    m = sp.regress("downloads ~ I(treated*post) + C(city) + C(date)", data=df_date, cluster="city")
    return m.params["I(treated * post)"], m.std_errors["I(treated * post)"]


post_dates = sorted(mkt_data["date"].unique())[1:]
res = {d: did_date(mkt_data, d) for d in post_dates}
terms = [f"d{d.replace('-', '')}" for d in post_dates]
ex8_9 = Fit(pd.Series([r[0] for r in res.values()], index=terms),
            pd.Series([r[1] for r in res.values()], index=terms))

atts = pd.DataFrame(res, index=["att", "se"]).T
plt.figure(figsize=(10, 4))
plt.errorbar(pd.to_datetime(atts.index), atts["att"], yerr=1.96 * atts["se"], fmt="o")
plt.axhline(0, ls="--", color="black")
plt.ylabel("ATT")
plt.show()

# %% [markdown]
# ## All regions: TWFE, saturated model, doubly robust DiD
#
# ```stata
# regress downloads c.treated#c.post i.city i.date
# regress downloads c.post##c.treated##i.region      // saturated
# regress downloads c.post##(c.treated i.region)
# ```

# %%
mkt_data_all = read("short_offline_mkt_all_regions.csv")
true_all = mkt_data_all.query("treated*post==1")["tau"].mean()
m = sp.regress(twfe, data=mkt_data_all)
ex8_10 = coef(m, {ATT: ATT})
print("True ATT:", true_all, " Estimated ATT:", m.params[ATT])
ex8_11 = coef(sp.regress(f"{twfe} + C(region)", data=mkt_data_all), {ATT: ATT})

m_saturated = sp.regress("downloads ~ (post*treated)*C(region)", data=mkt_data_all)
names = [n for n in m_saturated.params.index if "post:treated" in n]
ex8_12 = coef(m_saturated, {n: n for n in names})
atts = m_saturated.params[names]
reg_size = mkt_data_all.groupby("region").size() / mkt_data_all["date"].nunique()
base = atts.iloc[0]
w_att = (np.array([reg_size.iloc[0] * base]
                  + [(a + base) * s for a, s in zip(atts.iloc[1:], reg_size.iloc[1:])]).sum()
         / reg_size.sum())
ex8_13 = scalars(true_att=true_all, weighted_att=w_att)
print("weighted ATT:", w_att)

m = sp.regress("downloads ~ post*(treated + C(region))", data=mkt_data_all)
ex8_14 = coef(m, {"post:treated": ATT})
print(m.summary())

# %% [markdown]
# The book's doubly robust DiD: a logit of treatment on region, a
# regression of each city's pre-to-post change on region, and the
# difference between the treated's mean residual and the controls'
# odds-weighted mean residual.
#
# ```stata
# logit treated i.region if date == first_date
# regress delta_y i.region
# ```

# %%
first = mkt_data_all["date"].min()
unit_df = mkt_data_all.query("date == @first").drop(columns=["date"])
ps_model = sp.logit("treated ~ C(region)", data=unit_df, tol=1e-12)
ex8_15 = ps_model

dy = (mkt_data_all.query("post==1").groupby("city")["downloads"].mean()
      - mkt_data_all.query("post==0").groupby("city")["downloads"].mean())
df_delta_y = unit_df.set_index("city").join(dy.rename("delta_y"))
outcome_model = sp.regress("delta_y ~ C(region)", data=df_delta_y)
ex8_16 = outcome_model

df_dr = df_delta_y.assign(y_hat=np.asarray(outcome_model.predict(df_delta_y)),
                          ps=np.asarray(ps_model.predict(df_delta_y)))
tr = df_dr.query("treated==1")
co = df_dr.query("treated==0")
dy1_treat = (tr["delta_y"] - tr["y_hat"]).mean()
dy0_treat = np.average(co["delta_y"] - co["y_hat"], weights=co["ps"] / (1 - co["ps"]))
ex8_17 = scalars(att=dy1_treat - dy0_treat)
print("ATT:", dy1_treat - dy0_treat)

# %% [markdown]
# ## Staggered adoption
#
# Region W, cities treated in three cohorts. TWFE with a single
# treated × post dummy is biased; a dummy for every cohort × date cell
# recovers the effect, as does averaging 2×2 DiDs of each cohort against the
# never-treated.
#
# ```stata
# regress downloads c.treated#c.post i.date i.city if region == "W"
# regress downloads i.cg#i.dt#c.tp i.city i.dt if region == "W"   // tp = treated*post
# ```

# %%
mkt_data_cohorts = read("offline_mkt_staggered.csv")
w = mkt_data_cohorts.query("region=='W'").copy()
twfe_model = sp.regress(f"downloads ~ {ATT} + C(date) + C(city)", data=w)
true_tau = w.query("post==1 & treated==1")["tau"].mean()
ex8_18 = coef(twfe_model, {ATT: ATT})
print("True Effect:", true_tau, " Estimated ATT:", twfe_model.params[ATT])


def saturated_effect(df, extra=""):
    """Mean of downloads − Ŷ(0) over treated post cells, from a model with a
    dummy for each cohort × date cell of treated × post."""
    formula = f"downloads ~ treated:post:C(cohort):C(date) + C(city) + C(date){extra}"
    m = sp.regress(formula, data=df)
    # Setting treated = 0 removes exactly the row's cohort × date coefficient,
    # so Ŷ(0) = fitted value − that coefficient. (The book calls predict() on
    # treated = 0 data; StatsPAI 1.47 drops the 190 all-zero cells at fit time
    # and its predict() then refuses any data, the training data included.)
    sel = ((df["post"] == 1) & (df["treated"] == 1)).to_numpy()
    cells = df[sel]
    cell_b = np.array([m.params.get(f"treated:post:C(cohort)[{c}]:C(date)[{d}]", 0.0)
                       for c, d in zip(cells["cohort"], cells["date"])])
    fitted = df["downloads"].to_numpy() - np.asarray(m.residuals())
    y0 = fitted[sel] - cell_b
    return m, (cells["downloads"] - y0).mean(), cells["tau"].mean()


m, eff, tru = saturated_effect(w)
print("Number of param. (non-empty cells):", len(m.params), " True:", tru, " Pred.:", eff)
ex8_19 = scalars(true=tru, effect=eff)


# %%
cohorts = sorted(w["cohort"].unique())
treated_G, nvr_treated = cohorts[:-1], cohorts[-1]


def did_g_vs_nvr_treated(df, cohort, nvr_treated):
    did_g = (df.loc[lambda d: (d["cohort"] == cohort) | (d["cohort"] == nvr_treated)]
             .assign(treated=lambda d: (d["cohort"] == cohort) * 1,
                     post=lambda d: (d["date"] >= cohort) * 1))
    m = sp.regress("downloads ~ treated*post", data=did_g)
    return m.params[ATT], m.std_errors[ATT], len(did_g.query("treated==1 & post==1"))


atts = pd.DataFrame([did_g_vs_nvr_treated(w, c, nvr_treated) for c in treated_G],
                    columns=["att_g", "se", "size"], index=treated_G)
print(atts)
gterms = [f"g{c.replace('-', '')}" for c in treated_G]
ex8_20 = Fit(pd.Series(atts["att_g"].to_numpy(), index=gterms), pd.Series(atts["se"].to_numpy(), index=gterms))
ex8_21 = scalars(att=(atts["att_g"] * atts["size"]).sum() / atts["size"].sum())

# %% [markdown]
# All regions, with region-specific date effects:
#
# ```stata
# regress downloads i.cg#i.dt#c.tp i.region#i.dt i.city i.dt
# ```

# %%
m, eff, tru = saturated_effect(mkt_data_cohorts, " + C(date):C(region)")
print("Number of param. (non-empty cells):", len(m.params), " True:", tru, " Pred.:", eff)
ex8_22 = scalars(true=tru, effect=eff)

# %% [markdown]
# ### Callaway–Sant'Anna
#
# Not in the book: `sp.callaway_santanna` estimates each cohort × date
# ATT(g, t) against the never-treated and averages them (the simple
# aggregation). With `parity="stata"` it follows `csdid`'s defaults.
#
# ```stata
# csdid downloads if region == "W", ivar(city) time(t) gvar(g)
# estat simple
# ```

# %%
start = pd.Timestamp("2021-05-01")
cs_data = w.assign(t=(pd.to_datetime(w["date"]) - start).dt.days + 1,
                   g=lambda d: np.where(d["cohort"] > "2050", 0,
                                        (pd.to_datetime(d["cohort"].where(d["cohort"] < "2050", "2021-05-01"))
                                         - start).dt.days + 1))
cs = sp.callaway_santanna(cs_data, y="downloads", g="g", t="t", i="city", parity="stata")
ex8_23 = effect(cs, ATT)
print("Callaway-Sant'Anna ATT:", cs.estimate, "(", cs.se, ")")

# %% [markdown]
# The 273 ATT(g, t) cells are the same as `csdid`'s, but `estat simple`
# reports 2.1117, not 2.0941. Its Mata code (`csdid_simple`) leaves out every
# cell whose estimate is exactly zero (`b[k]!=0`), and downloads are counts,
# so one post-treatment cell here is exactly 0. Without that cell the
# group-size-weighted average is 2.1117, csdid's number; with it, as the
# definition (and R `did::aggte`) has it, 2.0941.

# %%
cells = cs.detail.query("time >= group").assign(w=lambda d: d["group"].map(cs_data.groupby("g")["city"].nunique()))
print("zero cells:", (cells["att"] == 0).sum(),
      " average without them:", np.average(cells.query("att != 0")["att"], weights=cells.query("att != 0")["w"]))

PARITY_NOTES = {
    "ex8_23": "csdid `estat simple` drops ATT(g,t) cells that are exactly 0 (b[k]!=0 in csdid_simple); "
              "one post cell is 0 here. All 273 cells agree; without the zero cell the average is csdid's 2.1117.",
}
