* Brooks, Chapter 16 -- VAR, Granger causality, IRF and FEVD (ch16.do)
clear all
do bf_setup.do
parity_open ch16
capture erase ch16_irf.irf

capture program drop pgranger
program define pgranger
    args id
    matrix G = r(gstats)
    local rn : rownames G
    local re : roweq G
    local k = 0
    foreach r of local rn {
        local ++k
        local q : word `k' of `re'
        pnum `id' chi2_`q'_`r' G[`k',1] p_`q'_`r' G[`k',3]
    }
end

use "$bf/currencies.dta", clear
gen double reur = 100*ln(eur/eur[_n-1])
gen double rgbp = 100*ln(gbp/gbp[_n-1])
gen double rjpy = 100*ln(jpy/jpy[_n-1])
drop in 1
gen t = _n
tsset t

var reur rgbp rjpy, lags(1/2)
foreach e in reur rgbp rjpy {
    pex sec16_1_var2_`e', eq(`e')
}
pnum sec16_1_stats ll e(ll) aic e(aic) hqic e(hqic) sbic e(sbic)
vargranger
pgranger sec16_3_granger

varsoc reur rgbp rjpy, maxlag(10)
matrix S = r(stats)
forvalues r = 1/11 {
    local lag = S[`r',1]
    pnum sec16_2_varsoc LL_`lag' S[`r',2]
    if `lag' > 0 pnum sec16_2_varsoc LR_`lag' S[`r',3] p_`lag' S[`r',5]
    pnum sec16_2_varsoc FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}

var reur rgbp rjpy, lags(1)
irf create v1, set(ch16_irf) step(20)
irf create v1r, order(rjpy rgbp reur) step(20)
use ch16_irf.irf, clear
sort irfname impulse response step
forvalues i = 1/`=_N' {
    local s = step[`i']
    local imp = impulse[`i']
    local res = response[`i']
    if irfname[`i'] == "v1" & `s' >= 1 {
        pnum sec16_4_irf `imp'_`res'_`s' irf[`i']
    }
    if inlist(`s', 1, 2, 5, 10, 20) {
        if irfname[`i'] == "v1" pnum sec16_4_fevd `imp'_`res'_`s' fevd[`i']
        else pnum sec16_4_fevd_reversed `imp'_`res'_`s' fevd[`i']
    }
}
erase ch16_irf.irf
parity_close
