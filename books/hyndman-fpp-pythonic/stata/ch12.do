* FPP, the Pythonic Way -- Chapter 12, vector autoregressions (ch12.do).
* Run ch12_advanced.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch12

capture program drop pvar
program define pvar
    * pvar <id>: every coefficient of e(b) as v1, v2, ... (equation order)
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    forvalues j = 1/`=colsof(`b')' {
        file write pfile "`id',v`j'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

fpload ch12_us_change
local y Consumption Income Production Savings Unemployment
varsoc `y', maxlag(14)
matrix S = r(stats)
* r(stats): lag LL LR df p FPE AIC HQIC SBIC
foreach c in 7 9 8 {
    local nm = cond(`c' == 7, "aic", cond(`c' == 9, "sbic", "hqic"))
    forvalues p = 0/14 {
        pnum sec12_3_varsoc `nm'`=`p'+1' S[`=`p'+1',`c']
    }
}
var `y', lags(1/5)
pvar sec12_3_var5
fcast compute f_, step(8)
foreach v in Consumption Income {
    local s = substr("`v'", 1, 3)
    forvalues h = 1/8 {
        local i = _N - 8 + `h'
        file write pfile "sec12_3_var5_fc,`s'`h'," %21.0g (f_`v'[`i']) "," %21.0g (f_`v'_se[`i']) _n
    }
}
drop f_*
var `y', lags(1)
pvar sec12_3_var1

parity_close
