* Brooks, Chapter 18 -- cointegration and error correction (ch18.do)
clear all
do bf_setup.do
parity_open ch18

capture program drop pbeta
program define pbeta
    args id
    tempname b V
    matrix `b' = e(beta)
    matrix `V' = e(V_beta)
    local eqs : coleq `b'
    local nms : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local e : word `j' of `eqs'
        local n : word `j' of `nms'
        if substr("`e'",1,3) == "_ce" & `V'[`j',`j'] > 0 & !missing(`V'[`j',`j']) {
            file write pfile "`id',`e'_`n'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

use "$bf/SandPhedge.dta", clear
gen t = _n
tsset t
gen double lspot = ln(spot)
gen double lfuture = ln(futures)
regress lspot lfuture
pex sec18_1_eg
predict double u, resid
dfgls u, maxlag(12) notrend
matrix R = r(results)
psc sec18_1_dfgls_resid R[1,5]
gen double rspot = 100*ln(spot/L.spot)
gen double rfuture = 100*ln(futures/L.futures)
gen double lresid = L.u
regress rspot rfuture lresid
pex sec18_2_ecm
regress rspot rfuture lspot lfuture
pex sec18_2_levels

use "$bf/fred.dta", clear
gen t = _n
tsset t
local Y gs3 gs1 gs10 gs5 gs3m gs6m
varsoc `Y', maxlag(12) noconstant
matrix S = r(stats)
* without a constant varsoc has no lag-0 row, and no LR test for lag 1
forvalues r = 1/`=rowsof(S)' {
    local lag = S[`r',1]
    pnum sec18_3_varsoc LL_`lag' S[`r',2]
    if `lag' > 1 pnum sec18_3_varsoc LR_`lag' S[`r',3] p_`lag' S[`r',5]
    pnum sec18_3_varsoc FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}
vecrank `Y', lags(2) trend(trend) max
matrix T = e(trace)
matrix M = e(max)
matrix L = e(lambda)
forvalues r = 0/5 {
    pnum sec18_4_vecrank trace`r' T[1,`=`r'+1']
}
forvalues r = 0/5 {
    pnum sec18_4_vecrank max`r' M[1,`=`r'+1']
}
forvalues r = 1/6 {
    pnum sec18_4_vecrank lambda`r' L[1,`r']
}
vec `Y', rank(5) lags(2) trend(constant)
foreach e of local Y {
    pex sec18_5_vec_`e', eq(D_`e')
}
pbeta sec18_5_beta
psc sec18_5_ll e(ll)
parity_close
