# %% [markdown]
# # Chapter 4 — Difference-in-differences and event studies
#
# Damian Clarke, *Applied Microeconometrics* (MIT Press, 2026), Chapter 4,
# re-done with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# Stata reference: [`stata/ch04.do`](stata/ch04.do).
#
# Porter and Serra (2020): a difference-in-differences with 12 clusters and
# the wild cluster bootstrap. A three-unit simulation that shows what the
# two-way fixed-effects estimator averages (Goodman-Bacon's decomposition and
# de Chaisemartin and D'Haultfœuille's weights). Stevenson and Wolfers
# (2006): event studies with staggered adoption, by OLS, by the
# interaction-weighted estimator, and by the estimators of Sun and Abraham,
# de Chaisemartin and D'Haultfœuille, Callaway and Sant'Anna, and Borusyak,
# Jaravel and Spiess. Abadie et al. (2010): synthetic control and synthetic
# difference-in-differences.
#
# Original code for this chapter: [`ch04.do`](original/ch04.do),
# [`ch04.py`](original/ch04.py) and [`ch04.R`](original/ch04.R)
# ([sources and licence](original/README.md)).

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statspai as sp

import cl_data
import cl_sim
from clfit import Fit, scalars, vec, bse, f32

warnings.filterwarnings("ignore")

# %% [markdown]
# ## Inference with few clusters
#
# ```stata
# keep if female == 1
# reg econmajor yr_2016 treatment_class treat2016 female_prof instate freshman ///
#     american acumgpa gradeprinciples small_class, cluster(class_fe2)
# ```

# %%
ps = cl_data.read("Porter_Serra_2020.dta")
ps = ps[ps.female == 1].reset_index(drop=True)
xs = ["yr_2016", "treatment_class", "treat2016", "female_prof", "instate", "freshman", "american",
      "acumgpa", "gradeprinciples", "small_class"]
ex4_1_ols = sp.regress("econmajor ~ " + " + ".join(xs), data=ps, cluster="class_fe2")
print(ex4_1_ols.summary())
t_hat = ex4_1_ols.params["treat2016"] / ex4_1_ols.std_errors["treat2016"]

# %% [markdown]
# The book's wild cluster bootstrap by hand: the model is re-estimated
# without `treat2016` (the null imposed), its residuals are flipped by a
# Rademacher draw per cluster, and the full model is fitted to each of 999
# bootstrap outcomes; the p-value is the share of bootstrap |t| above the
# sample |t|. The cluster signs are drawn in Python and shared with the
# do-file, so the two p-values are the same number.

# %%
xr = [x for x in xs if x != "treat2016"]
ps = ps.dropna(subset=["econmajor"] + xs).reset_index(drop=True)
restricted = sp.regress("econmajor ~ " + " + ".join(xr), data=ps, cluster="class_fe2")
fitted_r = restricted.predict(ps)
eps_tilde = f32(ps["econmajor"] - fitted_r)          # predict ..., resid stores a float
clusters = np.sort(ps["class_fe2"].unique())
rng = np.random.default_rng(121316)
signs = np.where(rng.uniform(size=(999, len(clusters))) < 0.5, -1.0, 1.0)
cl_sim.save("ch04_wild_signs", pd.DataFrame(signs.T, columns=[f"s{b}" for b in range(1, 1000)])
            .assign(class_fe2=clusters))


def cluster_t(y, X, g, j):
    """OLS coefficient j and its CR1 t statistic (Stata's regress, cluster())."""
    XtX_inv = np.linalg.inv(X.T @ X)
    b = XtX_inv @ X.T @ y
    u = y - X @ b
    n, k = X.shape
    G = len(np.unique(g))
    meat = np.zeros((k, k))
    for c in np.unique(g):
        s = X[g == c].T @ u[g == c]
        meat += np.outer(s, s)
    V = XtX_inv @ meat @ XtX_inv * (G / (G - 1)) * ((n - 1) / (n - k))
    return b[j], np.sqrt(V[j, j])


X = np.column_stack([ps[xs].to_numpy(float), np.ones(len(ps))])
g = ps["class_fe2"].to_numpy()
j = xs.index("treat2016")
cl_pos = np.searchsorted(clusters, g)
tstats = np.empty(999)
for b in range(999):
    yb = f32(fitted_r + f32(eps_tilde * signs[b, cl_pos]))   # gen berrors / gen beconmajor
    bb, sb = cluster_t(np.asarray(yb, float), X, g, j)
    tstats[b] = bb / sb
p_wild = float(np.mean(np.abs(tstats) > abs(t_hat)))
ex4_1_wild_manual = scalars(p=p_wild)
print(f"manual wild cluster bootstrap p-value: {p_wild:.4f}")

# %% [markdown]
# `boottest` with Webb weights: `sp.wild_cluster_bootstrap`. Both draw
# their own weights, so the p-values agree within Monte Carlo error.
# ```stata
# boottest treat2016, reps(999) weight(webb) bootcluster(class_fe2) nograph
# ```

# %%
wb = sp.wild_cluster_bootstrap(ps, y="econmajor", x=xs, cluster="class_fe2", test_var="treat2016",
                               n_boot=999, weight_type="webb", seed=121316)
ex4_1_boottest = float(wb["p_boot"])
print(f"wild cluster bootstrap (Webb) p-value: {ex4_1_boottest:.4f}")
PARITY_MC = {"ex4_1_boottest": 999}

# %% [markdown]
# The pairs cluster bootstrap, `vce(bootstrap, reps(999) cluster(class_fe2))`:
# whole clusters are resampled. The draws (how often each cluster enters
# each of the 999 samples) are shared with the do-file, which runs the same
# samples with frequency weights; the bootstrap standard error is the
# standard deviation of the 999 estimates. In 12 of the samples a regressor
# does not vary (or is collinear); `regress` then omits it with a
# coefficient of 0, which enters the standard deviation, and so here.

# %%
ccounts = cl_sim.boot_counts(len(clusters), 999, seed=1213)
cl_sim.save("ch04_cluster_boot", pd.DataFrame(ccounts, columns=[f"c{b}" for b in range(1, 1000)])
            .assign(class_fe2=clusters))
y = ps["econmajor"].to_numpy(float)


def wls_stata(X, y, w):
    """Weighted OLS as `regress [fw=w]` does it: a regressor collinear with the
    constant and the regressors before it is omitted, and its coefficient is 0."""
    Xw = X[w > 0]
    order = [X.shape[1] - 1] + list(range(X.shape[1] - 1))      # the constant first
    keep = []
    for j in order:
        if np.linalg.matrix_rank(Xw[:, keep + [j]]) == len(keep) + 1:
            keep.append(j)
    b = np.zeros(X.shape[1])
    Xk = X[:, keep] * w[:, None]
    b[keep] = np.linalg.solve(Xk.T @ X[:, keep], Xk.T @ y)
    return b


bs = np.empty((999, X.shape[1]))
for b in range(999):
    bs[b] = wls_stata(X, y, ccounts[cl_pos, b].astype(float))
ex4_1_bootstrap = bse(ex4_1_ols.params[xs + ["Intercept"]], bs.std(axis=0, ddof=1),
                      xs + ["Intercept"], len(ps))

# %% [markdown]
# ## What two-way fixed effects average: a three-unit example
#
# Unit 1 is never treated, unit 2 from 2006, unit 3 from 2003; effects are
# constant (`y1`) or grow with time since treatment (`y2`).

# %%
sim = pd.DataFrame({"obs": np.arange(1, 31)})
sim["unit"] = np.ceil(sim.obs / 10)
sim["year"] = sim.groupby("unit").cumcount() + 2000
sim["treat"] = sim.unit.map({2: 2006, 3: 2003})
sim["time"] = sim.year - sim.treat
sim["post"] = ((sim.time >= 0) & sim.time.notna()).astype(float)
sim["treat"] = sim.treat.fillna(0)
sim["time"] = sim.time.fillna(0)
sim["y1"] = f32(2 + (sim.year - 2000) * 0.2 + sim.unit + sim.post * sim.unit)
sim["y2"] = f32(2 + (sim.year - 2000) * 0.2 + sim.unit + sim.post * sim.unit + 0.45 * sim.post * sim.unit * sim.time)

ex4_2_twfe_y1 = sp.regress("y1 ~ C(unit) + C(year) + post", data=sim).params["post"]
ex4_2_twfe_y2 = sp.regress("y2 ~ C(unit) + C(year) + post", data=sim).params["post"]
print(f"TWFE: {ex4_2_twfe_y1:.4f} (constant effects), {ex4_2_twfe_y2:.4f} (growing effects)")

# %%
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, v in zip(axes, ("y1", "y2")):
    for u, m in ((1, "o"), (2, "s"), (3, "^")):
        s = sim[sim.unit == u]
        ax.plot(s.year, s[v], marker=m, color="black")
    for x in (2002, 2005):
        ax.axvline(x, color="red", ls="--")
    ax.set_xlabel("Time")
plt.show()

# %% [markdown]
# Goodman-Bacon's four 2x2 comparisons, each a difference-in-differences on
# its subsample, their weights, and their weighted average:
# `sp.bacon_decomposition` gives the same comparisons and weights.
# ```stata
# reg y1 post i.year i.unit if unit != 2           // early vs untreated
# ...
# scalar wkU = ((nk + nu)^2*VkU)/VD ...
# ```

# %%
def bacon_manual(v):
    b_ku = sp.regress(f"{v} ~ post + C(year) + C(unit)", data=sim[sim.unit != 2]).params["post"]
    b_lu = sp.regress(f"{v} ~ post + C(year) + C(unit)", data=sim[sim.unit != 3]).params["post"]
    b_klk = sp.regress(f"{v} ~ post + C(year) + C(unit)", data=sim[(sim.unit != 1) & (sim.year < 2006)]).params["post"]
    b_kll = sp.regress(f"{v} ~ post + C(year) + C(unit)", data=sim[(sim.unit != 1) & (sim.year > 2002)]).params["post"]
    Dk = sim.loc[sim.unit == 3, "post"].mean()
    Dl = sim.loc[sim.unit == 2, "post"].mean()
    VkU = 0.25 * Dk * (1 - Dk)
    VlU = 0.25 * Dl * (1 - Dl)
    Vklk = 0.25 * ((Dk - Dl) / (1 - Dl)) * ((1 - Dk) / (1 - Dl))
    Vkll = 0.25 * (Dl / Dk) * ((Dk - Dl) / Dk)
    VD = np.mean(f32(f32(sp.regress("post ~ C(unit) + C(year)", data=sim).residuals()) ** 2))
    n = 1 / 3
    w = np.array([(2 * n) ** 2 * VkU, (2 * n) ** 2 * VlU, ((2 * n) * (1 - Dl)) ** 2 * Vklk, ((2 * n) * Dk) ** 2 * Vkll]) / VD
    b = np.array([b_ku, b_lu, b_klk, b_kll])
    return b, w


def bacon_fit(v):
    b, w = bacon_manual(v)
    print(v, "2x2 estimates", b.round(4), "weights", w.round(4), "average", round(b @ w, 4))
    return scalars(b_ku=b[0], b_lu=b[1], b_klk=b[2], b_kll=b[3], w_ku=w[0], w_lu=w[1], w_klk=w[2], w_kll=w[3],
                   tau=b @ w)


ex4_2_bacon_y1 = bacon_fit("y1")
ex4_2_bacon_y2 = bacon_fit("y2")

bd = sp.bacon_decomposition(sim, y="y2", treat="post", time="year", id="unit")
print(bd.summary() if hasattr(bd, "summary") else bd)

# %% [markdown]
# de Chaisemartin and D'Haultfœuille: TWFE is a weighted sum of the
# treated cells' effects, with weights proportional to the residual of
# `post` on unit and year effects. `sp.twowayfeweights` returns the same
# weights.

# %%
sim["eps_st"] = f32(sp.regress("post ~ C(unit) + C(year)", data=sim).residuals())
treated = sim.post == 1
sim["w_st"] = f32(np.where(treated, sim.eps_st / sim.loc[treated, "eps_st"].sum(), np.nan))
sim["y1_c"] = f32(2 + (sim.year - 2000) * 0.2 + sim.unit)
sim["Delta_st"] = f32(np.where(treated, sim.y1 - sim.y1_c, np.nan))
sim["Delta_st2"] = f32(np.where(treated, sim.y2 - sim.y1_c, np.nan))
ex4_2_dcdh = scalars(y1=np.nansum(f32(sim.Delta_st * sim.w_st)), y2=np.nansum(f32(sim.Delta_st2 * sim.w_st)))
ex4_2_dcdh_weights = vec(sim.loc[treated, "w_st"], "w")
tw = sp.twowayfeweights(sim, y="y2", group="unit", time="year", treat="post")
print(tw.summary() if hasattr(tw, "summary") else tw)

# %% [markdown]
# ## Event studies: unilateral divorce and female suicide
#
# Leads 21 to 2 and lags 0 to 27 of the reform year, state and year fixed
# effects and three controls, standard errors clustered by state.
# ```stata
# gen timeToTreat = year - _nfd
# reghdfe asmrs Lead21-Lead2 Lag* pcinc asmrh cases, absorb(stfips year) vce(cluster stfips)
# ```

# %%
sw = cl_data.read("Stevenson_Wolfers_2006.dta")
sw["timeToTreat"] = sw.year - sw._nfd
rel = sorted(sw.timeToTreat.dropna().unique().astype(int))
for r in rel:
    sw[f"Lead{-r}" if r < 0 else f"Lag{r}"] = (sw.timeToTreat == r).astype(float)
leads = [f"Lead{k}" for k in range(21, 1, -1)]
lags = [f"Lag{k}" for k in range(0, max(rel) + 1)]
ctrls = ["pcinc", "asmrh", "cases"]
ex4_3_es = sp.feols("asmrs ~ " + " + ".join(leads + lags + ctrls) + " | stfips + year", data=sw,
                    vcov={"CRV1": "stfips"})
print(ex4_3_es.summary())

# %% [markdown]
# The interaction-weighted estimator by hand: one coefficient per cohort and
# relative time (`CATT_E<cohort>_<lead/lag>`), then the share of each cohort
# at each relative time from a regression of the cohort dummy on the
# relative-time dummies, and the weighted sums.

# %%
cohorts = sorted(sw._nfd.dropna().unique().astype(int))
catt = []
for e in cohorts:
    sw[f"E{e}"] = (sw._nfd == e).astype(float)
    for l in leads + lags:
        c = f"CATT_E{e}_{l}"
        v = sw[f"E{e}"] * sw[l]
        if v.mean() != 0:
            sw[c] = v
            catt.append(c)
iw_fit = sp.feols("asmrs ~ " + " + ".join(catt + ctrls) + " | stfips + year", data=sw, vcov={"CRV1": "stfips"})
rows = leads + ["Lead1"] + lags
deltas = pd.DataFrame(np.nan, index=rows, columns=cohorts)
ws = pd.DataFrame(np.nan, index=rows, columns=cohorts)
for e in cohorts:
    for l in leads + lags:
        deltas.loc[l, e] = iw_fit.params.get(f"CATT_E{e}_{l}", np.nan)
        # reg E Lead21-Lead2 Lag*, nocons: each observation has at most one
        # relative-time dummy, so each coefficient is the cohort's share
        share = sw.loc[sw[l] == 1, f"E{e}"].mean()
        ws.loc[l, e] = share if share != 0 else np.nan
iw = (deltas * ws).sum(axis=1, min_count=1).fillna(0)
ex4_3_iw_manual = vec(iw, "iw")

# %% [markdown]
# `eventstudyinteract` (Sun and Abraham) is `sp.sun_abraham`, with the
# never-treated states as the control cohort and the same controls.

# %%
sw["_nfd0"] = sw._nfd.fillna(0)
sa = sp.sun_abraham(sw, y="asmrs", g="_nfd0", t="year", i="stfips", covariates=ctrls, cluster="stfips",
                    parity="stata")
print(sa.summary())


def es_table(res, drop_ref=True):
    """The event-study table of a result, without the reference period -1."""
    t = res.detail.copy()
    t = t.rename(columns={"relative_time": "e", "horizon": "e", "att": "estimate", "coef": "estimate", "delta_l": "estimate"})
    return t[t.e != -1] if drop_ref else t


def es_fit(t):
    return bse(t["estimate"], t["se"], [f"e{int(e)}" for e in t.e])


ex4_3_sa = es_fit(es_table(sa))

# %% [markdown]
# ## Four heterogeneity-robust event studies
#
# Leads binned at 6 or more years before, lags at 15 or more after.
# ```stata
# eventstudyinteract asmrs Lead* Lag*, cohort(_nfd) control_cohort(control) absorb(i.stfips i.year) vce(cluster stfips)
# did_multiplegt_dyn asmrs stfips year post, effects(15) placebo(6) cluster(stfips)
# csdid asmrs, ivar(stfips) time(year) gvar(_nfd2) notyet
# estat event, window(-6 15)
# did_imputation asmrs stfips year _nfd, horizons(0/15) pretrends(6)
# ```

# %%
sa2 = sp.sun_abraham(sw, y="asmrs", g="_nfd0", t="year", i="stfips", cluster="stfips",
                     event_window=(-6, 15), window_rule="bin", parity="stata")
ex4_4_sa = es_fit(es_table(sa2))

dc = sp.did_multiplegt_dyn(sw, "asmrs", group="stfips", time="year", treatment="post", dynamic=15, placebo=6,
                           cluster="stfips")
print(dc.summary())
# StatsPAI labels the first effect (Stata's Effect_1) horizon 0, and with
# dynamic=15 also reports a 16th effect that Stata's effects(15) does not;
# the book's matrix puts a 0 at -1 between the placebos and the effects.
t_dc = es_table(dc, drop_ref=False)
t_dc = pd.concat([t_dc[t_dc.e < 0], pd.DataFrame({"e": [-0.5], "estimate": [0.0], "se": [0.0]}),
                  t_dc[(t_dc.e >= 0) & (t_dc.e < 15)]], ignore_index=True)
ex4_4_dcdh = bse(t_dc["estimate"], t_dc["se"], [f"e{j}" for j in range(1, len(t_dc) + 1)])

cs = sp.callaway_santanna(sw, y="asmrs", g="_nfd0", t="year", i="stfips", control_group="notyettreated",
                          parity="stata")
cs_ev = sp.aggte(cs, type="dynamic", min_e=-6, max_e=15)
print(cs_ev.summary())
ex4_4_cs = es_fit(es_table(cs_ev, drop_ref=False))

bjs = sp.did_imputation(sw, y="asmrs", group="stfips", time="year", first_treat="_nfd", horizon=list(range(16)),
                        pretrends=6, cluster="stfips")
print(bjs.summary())
ex4_4_bjs = es_fit(es_table(bjs, drop_ref=False))

# %% [markdown]
# ## Synthetic control and synthetic difference-in-differences
#
# California's Proposition 99: the synthetic control matched on cigarette
# sales in every year 1970–1988, then `sdid` with its three methods.
# ```stata
# synth cigsale cigsale(1970) ... cigsale(1988), trunit(3) trperiod(1989)
# sdid cigsale statename year treated, method(sdid) vce(placebo)
# ```

# %%
ad = cl_data.read("Abadie_et_al_2010.dta")
sc = sp.synth(ad, outcome="cigsale", unit="state", time="year", treated_unit=3, treatment_time=1989,
              method="classic", placebo=False)
print(sc.summary())
donors = sorted(u for u in ad.state.unique() if u != 3)
wmap = dict(zip(sc.detail.unit, sc.detail.weight))
ex4_5_synth_w = vec([wmap.get(u, 0.0) for u in donors], "w")
ex4_5_synth_rmspe = sc.model_info["pre_treatment_rmse"]
print(sc.detail)

ad["treated"] = ((ad.state == 3) & (ad.year >= 1989)).astype(float)
sdids = {}
for m in ("sdid", "sc", "did"):
    r = sp.sdid(ad, outcome="cigsale", unit="state", time="year", treated_unit=3, treatment_time=1989,
                method=m, se_method="placebo", n_reps=200, seed=121316)
    sdids[m] = r.estimate
ex4_5_sdid = scalars(**{m: v for m, v in sdids.items()})
print(sdids)

# %%
PARITY_NOTES = {
    "ex4_2_dcdh_weights": "the weights of the four last treated cells are zero in exact arithmetic (their "
                          "residual from the unit and year effects is zero), so their differences are "
                          "measured on the scale of the first weight",
    "ex4_5_synth_w": "the predictors are the 19 pre-treatment outcomes themselves, so the donor weights are "
                     "judged by the pre-treatment RMSPE (ex4_5_synth_rmspe); around the optimum it is so flat "
                     "that weights up to 0.013 apart give the same RMSPE",
}
PARITY_OBJECTIVE = {"ex4_5_synth_w": "ex4_5_synth_rmspe"}
PARITY_ZERO = {"ex4_2_dcdh_weights": {f"w{j}": "w1" for j in range(8, 12)}}
