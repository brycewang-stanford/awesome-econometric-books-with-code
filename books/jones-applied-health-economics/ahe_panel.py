"""The BHPS sample and variables of Chapters 9 and 10 (the opening blocks of the book's
AHE_2ed_Ch_9.do and AHE_2ed_Ch_10.do; Stata: stata/ah_panel_setup.do)."""
import numpy as np
import pandas as pd
import statspai as sp

from ahe_data import read
from ahefit import Fit

XV = ("male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 "
      "age age2 age3 nonwhite lninc prof mantech skillmn ptskill unskill armed").split()
# Chapter 10 puts lninc last
XV10 = [v for v in XV if v != "lninc"] + ["lninc"]
DUMMIES = {"male", "widowed", "nvrmar", "divsep", "deghdeg", "hndalev", "ocse", "nonwhite",
           "prof", "mantech", "skillmn", "ptskill", "unskill", "armed", "hprobt_1", "hprobt1"}
FIRST = ("male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 nch511 nch1218 age age2 "
         "age3 nonwhite selfemp unemp retired matleave famcare student ltsick prof mantech skillmn "
         "ptskill unskill armed lninc hlghq1 hprob").split()
LAG = FIRST + "sahex sahfair sahpoor sahvpoor".split()
Z1 = [v + "t1" for v in FIRST] + "sexzero sfazero spozero svpzero".split()
XVARD = ["hprobt_1"] + XV10
XVARW = ["hprobt_1"] + XV + ["hprobt1", "mlninc"]


def panel(xvars=XV) -> pd.DataFrame:
    d = read("ch2").sort_values(["pid", "wavenum"]).reset_index(drop=True)
    d["hprob"] = d["hllt"].replace({-9: np.nan, -1: np.nan, 2: 0})
    d["y"] = d["hprob"]
    # the estimation sample of `probit hprob $xvars`
    d["insampm"] = d[["hprob"] + xvars].notna().all(axis=1).astype(int)
    d["Ti"] = d.groupby("pid")["insampm"].transform("sum").where(d["insampm"] == 1)
    g = d.groupby("pid")
    d["nextwavem"] = g["insampm"].shift(-1)              # by pid: insampm[_n+1]
    d["allwavesm"] = (d["Ti"] == 8).astype(int)
    first = g.cumcount() == 0
    new = {f"{v}t1": d[v].where(first).groupby(d["pid"]).transform("max") for v in FIRST}  # X[1]
    new.update({f"{v}t_1": g[v].shift(1) for v in LAG})                                     # X[_n-1]
    return pd.concat([d, pd.DataFrame(new)], axis=1)


def factor_formula(y, xvars):
    """The book's factor-variable list ($xvars_f): i.dummies, c.age##c.age##c.age."""
    terms = [f"C({v})" if v in DUMMIES else v for v in xvars if v not in ("age2", "age3")]
    if "age" in xvars:
        terms += ["I(age**2)", "I(age**3)"]
    return f"{y} ~ " + " + ".join(terms)


def ape(model, data) -> Fit:
    """`margins, dydx(*)`: average partial effects, named as Stata names them (1.male, age)."""
    m = sp.margins(model, data)
    m = m[~m["variable"].str.startswith("I(")]
    return Fit(pd.Series(m["dy/dx"].to_numpy(float), index=m["variable"]),
               pd.Series(m["se"].to_numpy(float), index=m["variable"]))
