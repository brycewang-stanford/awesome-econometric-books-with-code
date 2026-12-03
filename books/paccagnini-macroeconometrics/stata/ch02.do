* Paccagnini, Macroeconometrics, Chapter 2 -- all_examples_VAR.py
clear all
do pa_setup.do
parity_open ch02
capture erase ch02_irf.irf

import delimited using "$pa/qd.csv", clear asdouble
keep if row >= 5
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(cpiaucsl) - ln(L.cpiaucsl))
generate double lc = ln(pcecc96)
generate double li = ln(dpic96)
local V gdp_growth inflation fedfunds

* Example 1
varsoc `V' if !missing(gdp_growth), maxlag(12)
matrix S = r(stats)
forvalues r = 1/13 {
    local lag = S[`r',1]
    pnum ex2_1_varsoc LL_`lag' S[`r',2]
    if `lag' > 0 pnum ex2_1_varsoc LR_`lag' S[`r',3]
    pnum ex2_1_varsoc FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}
var `V' if !missing(gdp_growth), lags(1)
local NV = e(N)
generate byte vsample = e(sample)
foreach e of local V {
    pex ex2_2_var_`e', eq(`e')
}
pnum ex2_2_stats ll e(ll) aic e(aic) hqic e(hqic) sbic e(sbic) detsig e(detsig_ml)
irf create rf, set(ch02_irf) step(20)
local k = 0
foreach e of local V {
    local ++k
    predict double e`k' if e(sample), residuals equation(`e')
}
correlate e1 e2 e3
matrix C = r(C)
pnum ex2_7_corr gdp_growth_inflation C[1,2] gdp_growth_fedfunds C[1,3] inflation_fedfunds C[2,3]

* bivariate Granger tests, as grangercausalitytests(data[[x, y]], 1)
foreach x of local V {
    foreach y of local V {
        if "`x'" == "`y'" continue
        quietly regress `x' L.`x' L.`y' if vsample
        quietly test L.`y'
        pnum ex2_3_granger F_`y'_`x' r(F) p_`y'_`x' r(p)
    }
}

* Example 2
foreach tr in constant rtrend {
    vecrank lc li, lags(2) trend(`tr') max
    matrix T = e(trace)
    matrix M = e(max)
    matrix L = e(lambda)
    pnum ex2_4_johansen_`tr' trace0 T[1,1] trace1 T[1,2] max0 M[1,1] max1 M[1,2] eig1 L[1,1] eig2 L[1,2]
}
regress lc li
pex ex2_5_longrun

* Example 3: simple (reduced-form) IRFs with asymptotic standard errors
use ch02_irf.irf, clear
sort impulse response step
forvalues i = 1/`=_N' {
    if step[`i'] >= 1 {
        local id = "ex2_6_irf_" + impulse[`i'] + "_" + response[`i']
        file write pfile "`id',s`=step[`i']'," %21.0g (irf[`i']) "," %21.0g (stdirf[`i']) _n
    }
}
foreach imp in gdp_growth inflation fedfunds {
    foreach res in gdp_growth inflation fedfunds {
        file write pfile "ex2_6_irf_`imp'_`res',_N,`NV'," _n
    }
}
erase ch02_irf.irf
parity_close
