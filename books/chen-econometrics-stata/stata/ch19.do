* 陈强《计量经济学及Stata应用》第2版, Chapter 19: Regression control method
* (Chapter_19.do): the effect of Hong Kong's political (1997q3) and economic
* (2004q1) integration with mainland China on its GDP growth (Hsiao, Ching and
* Wan 2012). The graphs of rcm are not exported. The coefficients are written
* in the order of the donor pool (pkeep), the order StatsPAI lists them in.
clear all
do cq_setup.do
parity_open ch19

use "$cq/growth.dta", clear
xtset region time

* 19.2 Political integration: 1997q3 = 150, post-period up to 2003q4 = 175
rcm gdp, trunit(9) trperiod(150) counit(4 10 12 13 14 19 20 22 23 25) postperiod(150/175)
local all `e(predvar_all)'
local sel `e(predvar_sel)'
local ord : list all & sel
pkeep sec19_2_reg `ord' _cons
pnum sec19_2_fit att e(att) r2 e(r2) rmse e(rmse) aicc e(aicc) K e(K_preds_sel)
matrix P = e(pred)
forvalues t = 1/`=rowsof(P)' {
    pnum sec19_2_pred pred`t' P[`t',2] eff`t' P[`t',3]
}
matrix I = e(info)
forvalues k = 1/`=rowsof(I)' {
    pnum sec19_2_aicc aicc`k' I[`k',2]
}

* 19.3 Economic integration (CEPA): 2004q1 = 176, placebo tests in space
* (cutoff 2) and in time (2002q1 = 168)
rcm gdp, trunit(9) trperiod(176) placebo(unit cut(2) period(168)) frame(rcmres)
local all `e(predvar_all)'
local sel `e(predvar_sel)'
local ord : list all & sel
pkeep sec19_3_reg `ord' _cons
pnum sec19_3_fit att e(att) r2 e(r2) rmse e(rmse) aicc e(aicc) K e(K_preds_sel)
matrix P = e(pred)
forvalues t = 1/`=rowsof(P)' {
    pnum sec19_3_pred pred`t' P[`t',2] eff`t' P[`t',3]
}
* in-space placebo: pre MSPE, post MSPE, ratio for the treated unit then each control
matrix M = e(mspe)
forvalues j = 1/`=rowsof(M)' {
    pnum sec19_3_mspe pre`j' M[`j',1] post`j' M[`j',2] ratio`j' M[`j',3] rel`j' M[`j',4]
}
* the two p-values of the note: share of units with a ratio at least the treated unit's,
* among all units and among those with pre MSPE at most 2 times the treated unit's
local n = 0
local k = 0
local nc = 0
local kc = 0
forvalues j = 1/`=rowsof(M)' {
    local hit = M[`j',3] >= M[1,3]
    local ++n
    local k = `k' + `hit'
    if M[`j',4] <= 2 {
        local ++nc
        local kc = `kc' + `hit'
    }
}
pnum sec19_3_pvalue all `k'/`n' cut2 `kc'/`nc'
matrix V = e(pval)
forvalues t = 1/`=rowsof(V)' {
    pnum sec19_3_pointwise two`t' V[`t',2] right`t' V[`t',3] left`t' V[`t',4]
}
* in-time placebo: the effects from 2002q1 on, kept in frame rcmres
frame rcmres {
    * the in-space placebo runs add one tr· variable per control unit; the
    * in-time placebo's is the last one
    quietly ds tr*
    local vl `r(varlist)'
    local v : word `: word count `vl'' of `vl'
    local j = 0
    forvalues i = 1/`=_N' {
        if time[`i'] >= 168 {
            local ++j
            pnum sec19_3_placebo_time eff`j' `v'[`i']
        }
    }
}

parity_close
