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
# # Chapter 6 — Instrumental variables with many instruments and controls
#
# Gaillac and L'Hour, *Machine Learning for Econometrics*, Chapter 6, from
# the authors' R programs
# [`ch06_iv/CardIV.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch06_iv/CardIV.R),
# [`BonusAngristKrueger.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch06_iv/BonusAngristKrueger.R)
# and
# [`BonusBLPhdm.R`](https://github.com/jeremylhour/ml4econometrics/blob/f82e49d03675a7a16fd7446e8dc1a2c85b559faf/ch06_iv/BonusBLPhdm.R).
# Stata reference: [`stata/ch06.do`](stata/ch06.do).
#
# Three applications: the return to schooling with Card's (1995) college
# proximity instruments, extended to 66 instruments; Angrist and Krueger's
# (1991) quarter-of-birth instruments, 3 and then 180; and the demand for
# cars of Berry, Levinsohn and Pakes (1995) with 10 and then 48
# instruments. Each is estimated by OLS, 2SLS (and LIML / Fuller for Card),
# and by the post-lasso IV of Chernozhukov, Hansen and Spindler (2015),
# which selects both the instruments and the controls (`hdm::rlassoIV`;
# `sp.rlasso_iv`; Stata's `ivlasso` from pdslasso).
#
# Not ported: the Nevo cereal application (`NevoIV.R`), whose data are not
# public, the lasso step of the Angrist–Krueger program (a lasso of
# schooling on some 700 dummies for 247,199 men), and the weak-instrument
# simulation of `SimulationsIV.R`, which draws its data with R's random
# number generator and runs `rlassoIV` 500 times.
#
# Original code for this chapter: [`ch06_iv/`](original/ch06_iv/)
# ([sources and licence](original/README.md)).

# %%
import numpy as np
import pandas as pd
import statspai as sp

import gl_data
from glfit import Fit, est, pick, scalars


def coef(res, name, nobs=True):
    """One coefficient of a fitted model, with its standard error (and N)."""
    return pick(res, [name], nobs=nobs)


# %% [markdown]
# ## Card (1995): the return to schooling
#
# Controls: 19 variables (test score, parents' schooling, experience and its
# square, region, race, family). Instruments: IQ and the two college
# proximity dummies; the long list adds powers 2–5 of centred IQ, the
# interactions of every control with `nearc2`, `nearc4` and `IQ`, and
# `IQ × nearc2`, `IQ × nearc4` (66 in all). The book uses `ivmodel`, whose
# k-class standard errors divide by n - k (Stata's `small` option); its
# Fuller estimator is Fuller(1). The data set is `wooldridge`'s `card`,
# the same extract as `ivmodel::card.data`.

# %%
card = gl_data.load("card")
card["expersq"] = card["exper"] ** 2
CONT = ["KWW", "fatheduc", "motheduc", "exper", "expersq", "smsa66", "reg664", "reg665", "reg666",
        "reg667", "reg668", "reg669", "black", "smsa", "south", "momdad14", "sinmom14", "step14", "reg661"]
IV0 = ["IQ", "nearc2", "nearc4"]
c1 = card[["lwage", "educ"] + IV0 + CONT].dropna().reset_index(drop=True)
Z = {v: c1[v] for v in IV0}
for i in range(2, 6):
    Z[f"IQ_{i}"] = (c1["IQ"] - c1["IQ"].mean()) ** i
for v in CONT:
    Z[f"{v}n2"] = c1[v] * c1["nearc2"]
    Z[f"{v}n4"] = c1[v] * c1["nearc4"]
    Z[f"{v}IQ"] = c1[v] * c1["IQ"]
Z["IQ_nearc2"] = c1["IQ"] * c1["nearc2"]
Z["IQ_nearc4"] = c1["IQ"] * c1["nearc4"]
Zc = pd.DataFrame(Z)
Zc.columns = [f"z{j}" for j in range(1, Zc.shape[1] + 1)]
card_iv = pd.concat([c1[["lwage", "educ"] + CONT], Zc], axis=1)
gl_data.csv("sim/ch06_card", card_iv)
zs3, zsall, xs = " + ".join(Zc.columns[:3]), " + ".join(Zc.columns), " + ".join(CONT)
print(f"{len(card_iv)} men, {Zc.shape[1]} instruments")

# %% [markdown]
# ```stata
# regress lwage educ $cont
# ivregress 2sls lwage $cont (educ = z1-z3), small
# ivreg2 lwage $cont (educ = z1-z3), fuller(1) small
# ```
# and the same with `z1-z66`.

# %%
ex6_1_ols = coef(sp.regress(f"lwage ~ educ + {xs}", data=card_iv), "educ")
for tag, zz in (("3", zs3), ("66", zsall)):
    tsls = sp.iv(f"lwage ~ (educ ~ {zz}) + {xs}", data=card_iv, small=True)
    globals()[f"ex6_1_2sls{tag}"] = coef(tsls, "educ")
    liml = sp.liml(f"lwage ~ (educ ~ {zz}) + {xs}", data=card_iv)
    globals()[f"ex6_1_liml{tag}"] = coef(liml, "educ")
    ful = sp.liml(f"lwage ~ (educ ~ {zz}) + {xs}", data=card_iv, fuller=1)
    globals()[f"ex6_1_fuller{tag}"] = coef(ful, "educ")
    print(f"{tag} instruments: 2SLS {tsls.params['educ']:.4f} ({tsls.std_errors['educ']:.4f}), "
          f"LIML {liml.params['educ']:.4f}, Fuller {ful.params['educ']:.4f} ({ful.std_errors['educ']:.4f})")

# %% [markdown]
# The post-lasso IV with selection of the instruments and of the controls.
# `sp.rlasso_iv` ports `hdm::rlassoIV`, the book's call (hdm's loading
# iteration); with `control={"iteration": "lassopack"}` its lasso steps
# follow Stata's `rlasso`, which `ivlasso` calls; that version is compared
# with
# ```stata
# ivlasso lwage ($cont) (educ = z1-z66), post(plasso)
# ```

# %%
yv, dv = card_iv["lwage"].to_numpy(), card_iv["educ"].to_numpy(float)
xm, zm = card_iv[CONT].to_numpy(float), Zc.to_numpy(float)
book = sp.rlasso_iv(yv, dv, zm, x=xm, select_X=True, select_Z=True, post=True)
print(f"rlassoIV (hdm iteration): {float(np.ravel(book.coef)[0]):.4f} ({float(np.ravel(book.se)[0]):.4f})")
lp = sp.rlasso_iv(yv, dv, zm, x=xm, select_X=True, select_Z=True, post=True,
                  control={"iteration": "lassopack"})
ex6_1_rlassoiv = est(np.ravel(lp.coef)[0], np.ravel(lp.se)[0])
print(f"rlassoIV (lassopack iteration): {ex6_1_rlassoiv.params['est']:.4f} ({ex6_1_rlassoiv.std_errors['est']:.4f})")

# %% [markdown]
# ## Angrist and Krueger (1991): quarter of birth
#
# Men born 1930–39 in the 1980 census, born in a state with code up to 50
# (the book's subset). Log weekly wage on years of schooling, by 2SLS with
# hdm's `tsls` (homoskedastic, divisor n - k): first with the three
# quarter-of-birth dummies as instruments, then with the book's long list:
# quarter, year and state of birth dummies and the quarter × state and
# quarter × year interactions, all used as excluded instruments with no
# controls (`tsls(x = NULL, ...)`), as in the book's program. The data are
# Angrist's `asciiqob.txt`, the same men as the book's `NEW7080.dta`.
# ```stata
# ivregress 2sls lwklywge (educ = i.qob), small
# ivregress 2sls lwklywge (educ = i.qob i.yob i.pob i.qob#i.pob i.qob#i.yob), small
# ```

# %%
qob = gl_data.load("qob")
qob["yob"] = qob["yob"] % 100
ak = qob[(qob.pob <= 50) & (qob.yob <= 40)].reset_index(drop=True)
gl_data.csv("sim/ch06_ak", ak)


def dummies(s, prefix):
    lev = sorted(s.unique())[1:]
    return pd.DataFrame({f"{prefix}{v}": (s == v).astype(float) for v in lev})


Q, Y, P = dummies(ak.qob, "q"), dummies(ak.yob, "y"), dummies(ak.pob, "p")
inter = [Q[a].to_numpy() * B[b].to_numpy() for B in (P, Y) for a in Q for b in B]
inter_names = [f"{a}_{b}" for B in (P, Y) for a in Q for b in B]
ZA = pd.concat([Q, Y, P, pd.DataFrame(np.column_stack(inter), columns=inter_names)], axis=1)
keep = ZA.columns[ZA.to_numpy().any(axis=0)]     # interactions of empty cells are all zero
ak_iv = pd.concat([ak[["lwklywge", "educ"]], ZA[keep]], axis=1)
print(f"{len(ak_iv)} men; {len(keep)} instruments in the long list")
ak3 = sp.iv(f"lwklywge ~ (educ ~ {' + '.join(Q.columns)})", data=ak_iv, small=True)
ex6_2_2sls3 = coef(ak3, "educ")
akall = sp.iv(f"lwklywge ~ (educ ~ {' + '.join(keep)})", data=ak_iv, small=True)
ex6_2_2sls_all = coef(akall, "educ")
print(f"2SLS, 3 instruments: {ak3.params['educ']:.4f} ({ak3.std_errors['educ']:.4f}); "
      f"{len(keep)} instruments: {akall.params['educ']:.4f} ({akall.std_errors['educ']:.4f})")
del ak_iv, ZA, inter

# %% [markdown]
# ## Berry, Levinsohn and Pakes (1995): demand for cars
#
# `hdm::BLP`: 2,217 car models, 1971–1990. The book adds 11.761 to the
# (centred) price, multiplies miles per dollar and per gallon by 10, and
# regresses the log market share on price and four characteristics
# (miles per dollar, air conditioning, size, horsepower per weight). The
# baseline instruments are BLP's ten sums of characteristics of the firm's
# other products and of rival products; the augmented model adds the
# interactions of the characteristics up to order three and a trend, with
# hdm's 48 augmented instruments. For each fit the book counts the models
# with inelastic demand (price elasticity `b × price × (1 - share)` of at
# least -1). OLS by `lm`, 2SLS by hdm's `tsls` (divisor n - k).
# ```stata
# regress s price mpd air space hpwt
# ivregress 2sls s mpd air space hpwt (price = z1-z10), small
# ivlasso s (mpd air space hpwt) (price = z1-z10), robust post(plasso)
# ```

# %%
blp = gl_data.load("blp")
B = pd.DataFrame({
    "s": np.log(blp["BLP.share"]), "price": blp["BLP.price"] + 11.761, "mpd": blp["BLP.mpd"] * 10,
    "air": blp["BLP.air"], "space": blp["BLP.space"], "hpwt": blp["BLP.hpwt"], "trend": blp["BLP.trend"],
    "share": blp["BLP.share"]})
for j in range(1, 11):
    B[f"z{j}"] = blp.iloc[:, 62 + j]
for j in range(1, 49):
    B[f"a{j}"] = blp[f"augZ.{j}"]
CTRL = ["mpd", "air", "space", "hpwt"]
inter = {}
for i, a in enumerate(CTRL):
    for b in CTRL[i + 1:]:
        inter[f"{a}_{b}"] = B[a] * B[b]
for i, a in enumerate(CTRL):
    for j, b in enumerate(CTRL[i + 1:], i + 1):
        for c in CTRL[j + 1:]:
            inter[f"{a}_{b}_{c}"] = B[a] * B[b] * B[c]
B = pd.concat([B, pd.DataFrame(inter)], axis=1)
AUGC = CTRL + list(inter) + ["trend"]
gl_data.csv("sim/ch06_blp", B)


def inelastic(b):
    return int((b * B["price"] * (1 - B["share"]) >= -1).sum())


rows = {}
for tag, ctrl, zz in (("baseline", CTRL, [f"z{j}" for j in range(1, 11)]),
                      ("augmented", AUGC, [f"a{j}" for j in range(1, 49)])):
    o = sp.regress("s ~ price + " + " + ".join(ctrl), data=B)
    t = sp.iv(f"s ~ (price ~ {' + '.join(zz)}) + {' + '.join(ctrl)}", data=B, small=True)
    # the book's controls for the augmented selection: the 14 interaction terms and `air`
    # a second time (hdm keeps both copies); the compared version lists `air` once
    xsel = B[ctrl if tag == "baseline" else CTRL + list(inter)].to_numpy(float)
    xbook = xsel if tag == "baseline" else np.c_[xsel, B["air"].to_numpy(float)]
    lz = sp.rlasso_iv(B["s"].to_numpy(), B["price"].to_numpy(), B[zz].to_numpy(float), x=xsel,
                      select_X=True, select_Z=True, control={"iteration": "lassopack"})
    hz = sp.rlasso_iv(B["s"].to_numpy(), B["price"].to_numpy(), B[zz].to_numpy(float), x=xbook,
                      select_X=True, select_Z=True)
    globals()[f"ex6_3_ols_{tag}"] = coef(o, "price")
    globals()[f"ex6_3_2sls_{tag}"] = coef(t, "price")
    globals()[f"ex6_3_rlassoiv_{tag}"] = est(lz.coef[0], lz.se[0])
    globals()[f"ex6_3_inelastic_{tag}"] = scalars(ols=inelastic(o.params["price"]), tsls=inelastic(t.params["price"]),
                                                   rlassoiv=inelastic(lz.coef[0]))
    rows[f"{tag} OLS"] = (o.params["price"], o.std_errors["price"], inelastic(o.params["price"]))
    rows[f"{tag} 2SLS"] = (t.params["price"], t.std_errors["price"], inelastic(t.params["price"]))
    rows[f"{tag} 2SLS selection (hdm iteration)"] = (hz.coef[0], hz.se[0], inelastic(hz.coef[0]))
    rows[f"{tag} 2SLS selection (lassopack iteration)"] = (lz.coef[0], lz.se[0], inelastic(lz.coef[0]))
print(pd.DataFrame(rows, index=["price coefficient", "std. error", "inelastic"]).T)
