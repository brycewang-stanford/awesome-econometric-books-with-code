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
# # Chapter 6 — Empirical illustrations
#
# Cameron and Trivedi, *Regression Analysis of Count Data* (2nd ed.),
# Chapter 6, re-run with [StatsPAI](https://github.com/brycewang-stanford/StatsPAI).
# The do-file [`stata/ch06.do`](stata/ch06.do) is the Stata reference run;
# [`parity/PARITY.md`](parity/PARITY.md) compares the two. Four data sets:
# office visits to physicians of the elderly (NMES, Deb and Trivedi 1997),
# recreational boating trips (Sellar, Stoll and Chavas 1985), and completed
# fertility in Switzerland and Britain; and the simulated model-selection
# digression of 6.6.
#
# | Stata | StatsPAI |
# |---|---|
# | `nbreg y x, dispersion(constant)` | `sp.nbreg(f, data, dispersion="constant")` |
# | `logit d x` + `tnbreg y x if y > 0` (`hnblogit`) | `sp.hurdle(f, data, count_model="negbin")` |
# | `fmm 2: poisson y x` (`fmm ..., mixtureof(poisson)`) | `sp.fmm(f, data, k=2, family="poisson")` |
# | `zip y x, inflate(x)` / `zinb y x, inflate(_cons)` | `sp.zip_model(f, data, inflate=x)` / `sp.zinb(f, data, inflate=[])` |
# | `predict p, pr(k)` | the Poisson / NB2 probability of the fitted mean (SciPy) |
# | binary Poisson (`ml` program `lfpoissonbinary`) | `sp.cloglog` (the same likelihood) |
#
# The book's own numbers come from the authors' code (and, for some
# tables, from Deb and Trivedi 1997 and Gurmu and Trivedi 1996), and its
# finite mixtures from the user-written `fmm` of Deb; the reference here is
# Stata 18's official `fmm`. The hurdle models are compared part by part:
# Stata fits the binary part (`logit`) and the zero-truncated part
# (`tnbreg`, `tpoisson`) separately. From its default start values Stata
# 18's `fmm` stops at a lower local maximum of the trips mixture (log
# likelihood −938.81); StatsPAI reaches the authors' −938.66, and the
# reference run restarts Stata from there to confirm the maximum. In the
# zero-inflated models some inflation coefficients run off to ±∞ (a flat
# likelihood); they are left out of the comparison and the log likelihoods
# are compared instead.
#
# Not covered: every finite mixture of negative binomials (NB1 and NB2,
# constrained and unconstrained; `sp.fmm` mixes linear, logit and Poisson
# regressions only) and what is built on them (Tables 6.3–6.7, the
# directional gradients, Figure 6.3); the hurdle first parts with an NB1 or
# NB2 binary likelihood (`ml` programs) and the NB1 hurdle (`sp.hurdle` has
# a logit first part and a Poisson or NB2 count part); the intercept-only
# ordered probit (`sp.oprobit` needs a regressor); the Monte Carlo of
# Table 6.18 (50 replications of a Poisson and a mixture fit) and the
# histograms.
#
# Original code for this chapter: [`racd06p1.do`](original/racd06p1.do),
# [`racd06p2.do`](original/racd06p2.do), [`racd06p3.do`](original/racd06p3.do),
# [`racd06p4.do`](original/racd06p4.do)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp
from scipy.stats import nbinom
from scipy.stats import poisson as pois
from racd_data import read
from racdfit import Fit, nbfull, relabel, simfile, summ, vec


def hurdle_parts(h, y, xs, alpha=True):
    """The logit and zero-truncated parts of ``sp.hurdle`` named as Stata's
    ``logit`` (``pex``) and ``tnbreg`` / ``tpoisson`` (``pnz`` / ``pex``)."""
    xc = xs + ["_cons"]
    lg = relabel(h, xc, [f"hurdle_{v}" for v in xs] + ["hurdle_const"])
    if alpha:
        tr = relabel(h, [f"{y}_{v}" for v in xc] + ["/_lnalpha"],
                     [f"count_{v}" for v in xs] + ["count_const", "ln_alpha"])
    else:
        tr = relabel(h, xc, [f"count_{v}" for v in xs] + ["count_const"])
    tr.nobs = None  # sp.hurdle counts every observation, tnbreg / tpoisson the positives
    return lg, tr


def nb2_pmf(k, mu, alpha):
    return nbinom.pmf(k, 1 / alpha, 1 / (1 + alpha * mu))


# %% [markdown]
# ## 6.3 Office visits to physicians (NMES)
#
# ```stata
# poisson OFP $XLIST, vce(robust)
# nbreg OFP $XLIST, vce(robust) dispersion(constant)
# nbreg OFP $XLIST, vce(robust)
# logit DOFP $XLIST, vce(robust)                     // hurdle, first part
# ztnb OFP $XLIST if OFP>0, dispersion(mean) vce(robust)   // second part
# ```

# %%
nmes = read("racd06data1healthcare")
XN = ["EXCLHLTH", "POORHLTH", "NUMCHRON", "ADLDIFF", "NOREAST", "MIDWEST", "WEST", "AGE", "BLACK", "MALE",
      "MARRIED", "SCHOOL", "FAMINC", "EMPLOYED", "PRIVINS", "MEDICAID"]
fN = "OFP ~ " + " + ".join(XN)
sec6_3_summ = summ(nmes, ["OFP"] + XN)
sec6_3_poisson = sp.poisson(fN, data=nmes, robust="robust")
nb1 = sp.nbreg(fN, data=nmes, dispersion="constant", robust="robust")
sec6_3_nb1 = nbfull(nb1, "OFP", XN + ["_cons"])
nb2 = sp.nbreg(fN, data=nmes, robust="robust")
sec6_3_nb2 = nbfull(nb2, "OFP", XN + ["_cons"])
sec6_3_nb1_ll, sec6_3_nb2_ll = nb1.model_info["ll"], nb2.model_info["ll"]
h = sp.hurdle(fN, data=nmes, count_model="negbin", robust="robust")
sec6_3_hurdle_logit, sec6_3_hurdle_ztnb = hurdle_parts(h, "OFP", XN)
sec6_3_hurdle_ll = h.model_info["ll"]
print(h.summary())

# %% [markdown]
# ## 6.4 Recreational trips: Poisson and NB2 (Table 6.11)
#
# ```stata
# poisson TRIPS $XLIST [, vce(robust)]
# quietly glm TRIPS SO SKI I C1 C3 C4 FC3, vce(robust) family(poisson)
# display e(dispers_p) e(dispers)
# regress ystar muhat, noconstant vce(robust)     // NB2 form
# regress ystar, vce(robust)                      // NB1 form
# ```

# %%
rt = read("racd06data2rectrips").astype(float)
XR = ["SO", "SKI", "I", "FC3", "C1", "C3", "C4"]
fR = "TRIPS ~ " + " + ".join(XR)
XRC = XR + ["_cons"]
n, k = len(rt), len(XRC)
sec6_4_summ = summ(rt, ["TRIPS"] + XR)
sec6_4_poisson = sp.poisson(fR, data=rt)
sec6_4_poisson_rob = sp.poisson(fR, data=rt, robust="robust")
g = sp.glm(fR, data=rt, family="poisson", robust="robust")
g0 = sp.glm("TRIPS ~ 1", data=rt, family="poisson", robust="robust")
sec6_4_dispers_p = g.diagnostics["Pearson chi2"] / (n - k)
sec6_4_dispers = g.diagnostics["Deviance"] / (n - k)
mu = np.asarray(g.fitted_values(), dtype=float)
y = rt.TRIPS.to_numpy()
sec6_4_rho2 = float(np.corrcoef(y, mu)[0, 1] ** 2)
sec6_4_pearson_ratio = g.diagnostics["Pearson chi2"] / g0.diagnostics["Pearson chi2"]
sec6_4_deviance_ratio = g.diagnostics["Deviance"] / g0.diagnostics["Deviance"]
od = pd.DataFrame({"muhat": mu, "ystar": ((y - mu) ** 2 - y) / mu})
sec6_4_lm_nb2_rob = sp.regress("ystar ~ -1 + muhat", data=od, robust="hc1")
sec6_4_lm_nb1_rob = sp.regress("ystar ~ 1", data=od, robust="hc1")

# %% [markdown]
# ### Predicted probabilities (Table 6.14) and chi-square goodness of fit
#
# Means over the sample of the fitted Pr(y = k), k = 0, ..., 5, and of the
# fitted probabilities of the cells 6–8, 9–11, 12–14, 15–17 and 18–62.
#
# ```stata
# predict pp`y', pr(`y')
# predict cump`y', pr(0,`y')
# replace pp8 = cump8 - cump5   // ...
# regress one mfit* pres pscore*, noconstant      // Andrews' test: N R²
# ```

# %%
def cell_probs(cdf, prefix):
    out = {f"{prefix}{j}": (cdf(j) - (cdf(j - 1) if j else 0)).mean() for j in range(6)}
    for lo, hi in ((5, 8), (8, 11), (11, 14), (14, 17), (17, 62)):
        out[f"{prefix}{hi}"] = (cdf(hi) - cdf(lo)).mean()
    return vec(out)


sec6_4_pp_poisson = cell_probs(lambda j: pois.cdf(j, mu), "pp")
yc = np.minimum(y, 6)
pf = np.column_stack([pois.pmf(j, mu) for j in range(6)])
pf = np.column_stack([pf, 1 - pf.sum(axis=1)])
dy = np.column_stack([(yc == j) for j in range(7)]).astype(float)
sec6_4_pearson_gof = float(sum(n * (dy[:, j] - pf[:, j]).mean() ** 2 / pf[:, j].mean() for j in range(7)))
an = pd.DataFrame((dy - pf)[:, :6], columns=[f"mfit{j}" for j in range(6)])
an["pres"] = y - mu
for v in XR:
    an[f"pscore{v}"] = an.pres * rt[v].to_numpy()
an["one"] = 1.0
sec6_4_andrews = n * sp.regress("one ~ -1 + " + " + ".join(c for c in an.columns if c != "one"), data=an).r2

# %% [markdown]
# ### NB2, NB1 and NB2 with quadratic costs
#
# ```stata
# nbreg TRIPS $XLIST, dispersion(mean) [vce(robust)]
# nbreg TRIPS $XLIST, vce(robust) dispersion(constant)
# nbreg TRIPS SO I SKI FC3 C*, vce(robust)
# ```

# %%
nb2r = sp.nbreg(fR, data=rt)
sec6_4_nb2 = nbfull(nb2r, "TRIPS", XRC)
sec6_4_nb2_rob = nbfull(sp.nbreg(fR, data=rt, robust="robust"), "TRIPS", XRC)
a2 = nb2r.model_info["dispersion"]
mnb = np.asarray(nb2r.predict(rt), dtype=float)
sec6_4_pp_nb2 = cell_probs(lambda j: nbinom.cdf(j, 1 / a2, 1 / (1 + a2 * mnb)), "pnb")
sec6_4_nb1_rob = nbfull(sp.nbreg(fR, data=rt, dispersion="constant", robust="robust"), "TRIPS", XRC)
for a, b in (("C1", "C1"), ("C3", "C3"), ("C4", "C4"), ("C1", "C3"), ("C1", "C4"), ("C3", "C4")):
    rt[f"{a}sq" if a == b else f"{a}{b}"] = rt[a] * rt[b]
XQ = ["SO", "I", "SKI", "FC3", "C1", "C3", "C4", "C1sq", "C3sq", "C4sq", "C1C3", "C1C4", "C3C4"]
sec6_4_nb2_quad = nbfull(sp.nbreg("TRIPS ~ " + " + ".join(XQ), data=rt, robust="robust"), "TRIPS",
                         XQ + ["_cons"])

# %% [markdown]
# ## 6.4.3 Finite mixture of Poissons (Table 6.12)
#
# ```stata
# fmm TRIPS $XLIST, components(2) mixtureof(poisson) vce(robust) difficult
# ```
# Stata 18: `fmm 2, vce(robust): poisson TRIPS $XLIST`. The authors report
# log likelihood −938.66 with `difficult`.

# %%
fm = sp.fmm(fR, data=rt, k=2, family="poisson", vce="robust", seed=10101)
print(fm.summary())
src = ["2.Class:_cons"] + [f"TRIPS:{c}.Class#{t}" for t in XR + ["_cons"] for c in (1, 2)]
sec6_4_fmm = relabel(fm, [f"t{j}" for j in range(len(src))], src)
sec6_4_fmm.nobs = fm.n_obs
sec6_4_fmm_ll = fm.loglik

# %% [markdown]
# ## 6.4.3 Hurdle NB2, zero-inflated Poisson and NB2 (Table 6.13)
#
# ```stata
# ztnb TRIPS $XLIST if TRIPS>0, dispersion(mean) vce(robust)
# zip TRIPS $XLIST, inflate($XLIST) vce(robust)
# zinb TRIPS $XLIST, inflate(_cons) vce(robust)
# zinb TRIPS $XLIST, inflate($XLIST) vce(robust)
# ```

# %%
hr = sp.hurdle(fR, data=rt, count_model="negbin", robust="robust")
sec6_4_hurdle_logit, sec6_4_hurdle_ztnb = hurdle_parts(hr, "TRIPS", XR)
# Everyone with FC3 = 1 takes a trip, so the logit coefficient of FC3 runs off
# to +infinity. Stata's logit drops FC3 and those 13 people (N = 646);
# sp.hurdle keeps it (63.5, standard error 3.5e6) without a warning. The other
# coefficients are the same either way: they are compared, FC3 is not.
XRnf = [v for v in XR if v != "FC3"]
sec6_4_hurdle_logit = relabel(hr, XRnf + ["_cons"], [f"hurdle_{v}" for v in XRnf] + ["hurdle_const"])
sec6_4_hurdle_logit.nobs = None
# In the zero-inflated models some inflation coefficients run off to
# +-infinity (flat likelihood; both programs stop at arbitrary large values):
# they are left out of the comparison, the log likelihoods are compared.
zp = sp.zip_model(fR, data=rt, inflate=XR, robust="robust")
XRi = [v for v in XR if v != "FC3"]
sec6_4_zip = relabel(zp, [f"TRIPS_{v}" for v in XRC] + [f"inflate_{v}" for v in XRi] + ["inflate__cons"],
                     XR + ["const"] + [f"inflate_{v}" for v in XRi] + ["inflate_const"])
sec6_4_zip_ll = zp.model_info["ll"]
zc = sp.zinb(fR, data=rt, inflate=[], robust="robust")
sec6_4_zinb_int = relabel(zc, [f"TRIPS_{v}" for v in XRC] + ["/_lnalpha"], XR + ["const", "ln_alpha"])
zn = sp.zinb(fR, data=rt, inflate=XR, robust="robust")
XRz = ["I", "C1", "C3", "C4"]
sec6_4_zinb = relabel(zn, [f"TRIPS_{v}" for v in XRC] + [f"inflate_{v}" for v in XRz] + ["/_lnalpha"],
                      XR + ["const"] + [f"inflate_{v}" for v in XRz] + ["ln_alpha"])
sec6_4_zinb_ll = zn.model_info["ll"]
sec6_4_zinb_vuong = sp.vuong(zn, nb2r)["statistic"]
print(zn.summary())

# %% [markdown]
# ## 6.5 Completed fertility: intercept-only models (Tables 6.15–6.17)
#
# ```stata
# nbreg children
# predict nbfit`i', pr(`i')                  // i = 0, ..., 12
# poisson children, vce(robust)
# nbreg children, vce(robust)
# fmm children, components(2) mixtureof(poisson) vce(robust)
# hplogit children, vce(robust)              // here: logit and tpoisson
# hnblogit children, vce(robust)             // here: logit and tnbreg
# zip children, inflate(_cons) vce(robust)
# ```

# %%
swiss = read("racd06data3fertilityswiss").astype(float)
brit = read("racd06data4fertilitybritish").astype(float)
for tag, df in (("swiss", swiss), ("british", brit)):
    m = sp.nbreg("children ~ 1", data=df)
    a, mm = m.model_info["dispersion"], float(np.exp(m.params["_cons"]))
    globals()[f"sec6_5_{tag}_nbfit"] = vec({f"nbfit{i}": nb2_pmf(i, mm, a) for i in range(13)})
sec6_5_poisson = sp.poisson("children ~ 1", data=swiss, robust="robust")
sec6_5_nb = nbfull(sp.nbreg("children ~ 1", data=swiss, robust="robust"), "children", ["_cons"])
fs = sp.fmm("children ~ 1", data=swiss, k=2, family="poisson", vce="robust", seed=10101)
print(fs.summary())
sec6_5_fmm_ll = fs.loglik
hp = sp.hurdle("children ~ 1", data=swiss, count_model="poisson", robust="robust")
sec6_5_hp_logit, sec6_5_hp_tpoisson = hurdle_parts(hp, "children", [], alpha=False)
sec6_5_hp_ll = hp.model_info["ll"]
hn = sp.hurdle("children ~ 1", data=swiss, count_model="negbin", robust="robust")
sec6_5_hnb_logit, _ = hurdle_parts(hn, "children", [])
# underdispersed positives: ln(alpha) runs off to -infinity in both programs
sec6_5_hnb_ztnb = relabel(hn, ["children__cons"], ["count_const"])
sec6_5_hnb_ztnb.nobs = None
sec6_5_hnb_ll = hn.model_info["ll"]
zs = sp.zip_model("children ~ 1", data=swiss, inflate=[], robust="robust")
sec6_5_zip = relabel(zs, ["children__cons", "inflate__cons"], ["const", "inflate_const"])
sec6_5_zip_ll = zs.model_info["ll"]

# %% [markdown]
# ## 6.5 Swiss fertility with regressors
#
# ```stata
# tabulate education, generate(deduc)   // and intlang, religion; drop the first dummy
# poisson children $XLIST, vce(robust)
# zip children $XLIST, inflate($XLIST) vce(robust)
# ```

# %%
for var, pre in (("education", "deduc"), ("intlang", "dlang"), ("religion", "drelig")):
    for j, lev in enumerate(sorted(swiss[var].unique()), start=1):
        if j > 1:
            swiss[f"{pre}{j}"] = (swiss[var] == lev).astype(float)
swiss["agesq"] = swiss.age ** 2
XS = ["age", "agesq"] + [c for c in swiss.columns if c[:5] in ("deduc", "dlang", "dreli")]
fS = "children ~ " + " + ".join(XS)
sec6_5_poisson_x = sp.poisson(fS, data=swiss, robust="robust")
zx = sp.zip_model(fS, data=swiss, inflate=XS, robust="robust")
sec6_5_zip_x = relabel(zx, [f"children_{v}" for v in XS + ["_cons"]] + [f"inflate_{v}" for v in XS + ["_cons"]],
                       XS + ["const"] + [f"inflate_{v}" for v in XS] + ["inflate_const"])
sec6_5_zip_x_ll = zx.model_info["ll"]

# %% [markdown]
# ## 6.6 Model selection: the three data-generating processes
#
# n = 100,000, x ~ U(0, 1): a Poisson with μ = exp(−1.445 + 3x); a hurdle
# Poisson (zeros from μ = exp(−1.6 + 3x), positives from a zero-truncated
# Poisson with μ = exp(−1.35 + 3x)); a 75/25 mixture of Poissons with
# μ = exp(−1.225 + 3x) and exp(−1.5 + 0.75x). NumPy draws (seed 10101), in
# the data cache for the Stata run. The hurdle's binary part is the binary
# Poisson, Pr(y > 0) = 1 − exp(−μ), which is the complementary log-log.
#
# ```stata
# poisson yP x
# fmm yFM x, components(2) mixtureof(poisson)
# ml model lf lfpoissonbinary (dyH = x)          // = cloglog dyH x
# ztp yH x if yH>0
# ```

# %%
rng = np.random.default_rng(10101)
nsim = 100000
x = rng.uniform(size=nsim)
yP = rng.poisson(np.exp(-1.445 + 3.0 * x))
m2 = np.exp(-1.35 + 3.0 * x)
yH = np.zeros(nsim, dtype=int)
while (yH == 0).any():
    z0 = yH == 0
    yH[z0] = rng.poisson(m2[z0])
yH[rng.uniform(size=nsim) < np.exp(-np.exp(-1.6 + 3.0 * x))] = 0
yFM = rng.poisson(np.exp(-1.225 + 3.0 * x))
c2 = rng.uniform(size=nsim) > 0.75
yFM[c2] = rng.poisson(np.exp(-1.5 + 0.75 * x[c2]))
sim = pd.DataFrame({"x": x, "yP": yP, "yH": yH, "yFM": yFM})
sim.to_csv(simfile("sim_ch06"), index=False)
sim["dyH"] = (sim.yH > 0).astype(float)
sec6_6_poisson = sp.poisson("yP ~ x", data=sim)
ff = sp.fmm("yFM ~ x", data=sim, k=2, family="poisson", seed=10101)
src = ["2.Class:_cons"] + [f"yFM:{c}.Class#{t}" for t in ("x", "_cons") for c in (1, 2)]
sec6_6_fmm = relabel(ff, [f"t{j}" for j in range(len(src))], src)
sec6_6_fmm.nobs = ff.n_obs
sec6_6_fmm_ll = ff.loglik
sec6_6_binary_poisson = sp.cloglog("dyH ~ x", data=sim)
hs = sp.hurdle("yH ~ x", data=sim, count_model="poisson")
_, sec6_6_ztp = hurdle_parts(hs, "yH", ["x"], alpha=False)

# %%
PARITY_NOTES = {
    "sec6_5_hnb_ztnb": "StatsPAI 1.48.0 problem: with ln(alpha) running off to -infinity, sp.hurdle's NB "
                       "likelihood loses precision (lgamma cancellation) and stops at ln(alpha) = -17.5; the "
                       "standard error of the count constant is .019469 against Stata's .017950. StatsPAI 1.47.0 "
                       "and StatsPAI main (stable NB likelihood, unreleased) give .017949",
    "sec6_4_hurdle_ztnb":"Convention: tnbreg, vce(robust) on the 242 positive counts scales the sandwich "
                          "by 242/241; sp.hurdle fits both parts on all 659 observations and scales by "
                          "659/658, so its robust standard errors are 0.13% smaller. Coefficients agree "
                          "to 3e-9",
    "sec6_4_zinb": "Flat likelihood: four inflation coefficients run off to infinity (left out), and the "
                   "two programs stop at different points along those directions (inflate SO -135 "
                   "against -38.6), which moves the other estimates by up to 5e-4 relative; the log "
                   "likelihoods agree (-719.36934 and -719.36934). StatsPAI 1.47's numerical Hessian "
                   "adds up to 0.4% on the standard errors (StatsPAI main: 0.07%)",
    "sec6_5_zip_x": "StatsPAI difference: sp.zip_model 1.47 computes the robust standard errors from a "
                    "numerical Hessian whose step does not scale with the regressor; with agesq "
                    "(up to 2,500) in the model the standard errors of age, agesq and the constants are "
                    "up to 1% off (age 0.020504 against 0.020671). Dividing agesq by 100 gives Stata's "
                    "numbers, as does StatsPAI main. Coefficients agree to 3e-5",
}
