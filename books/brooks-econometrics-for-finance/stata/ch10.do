* Brooks, Chapter 10 -- diagnostic tests (ch10.do)
clear all
do bf_setup.do
parity_open ch10
use "$bf/macro.dta", clear
gen double dspread = bminusa - bminusa[_n-1]
gen double dcredit = ccredit - ccredit[_n-1]
gen double dprod = indpro - indpro[_n-1]
gen double dmoney = m1supply - m1supply[_n-1]
gen double inflation = 100*ln(cpi/cpi[_n-1])
gen double dinflation = inflation - inflation[_n-1]
gen double term = ustb10y - ustb3m
gen double rterm = term - term[_n-1]
gen double ermsoft = 100*ln(microsoft/microsoft[_n-1]) - ustb3m/12
gen double ersandp = 100*ln(sandp/sandp[_n-1]) - ustb3m/12
drop if missing(dinflation)
gen t = _n
tsset t
local X ersandp dprod dcredit dinflation dmoney dspread rterm

regress ermsoft `X'
estat hettest, rhs iid
local lm = r(chi2)
local lmp = r(p)
estat hettest, rhs fstat
pnum sec10_1_bp lm `lm' lm_p `lmp' f r(F) f_p r(p)

regress ermsoft `X', vce(robust)
pex sec10_2_hc1

regress ermsoft `X'
estat dwatson
psc sec10_3_dw r(dw)
estat bgodfrey, lags(10)
matrix C = r(chi2)
matrix P = r(p)
pnum sec10_3_bg lm C[1,1] p P[1,1]

newey ermsoft `X', lag(6)
pex sec10_4_newey

regress ermsoft `X'
predict double u, resid
summarize u, detail
local S = r(skewness)
local K = r(kurtosis)
local N = r(N)
pnum sec10_5_jb jb `N'/6*((`S')^2+((`K')-3)^2/4) skew `S' kurt `K'

gen apr00dum = date == td(01apr2000)
gen dec00dum = date == td(01dec2000)
regress ermsoft `X' apr00dum dec00dum
pex sec10_6_dummies

local F dprod dcredit dinflation dmoney dspread rterm
forvalues i = 1/6 {
    forvalues j = 1/`=`i'-1' {
        local a : word `i' of `F'
        local b : word `j' of `F'
        quietly correlate `a' `b'
        pnum sec10_7_corr r`i'`j' r(rho)
    }
}

regress ermsoft `X'
estat ovtest
pnum sec10_8_reset f r(F) p r(p)

* the guide's Chow statistic: both halves include January 1996, K = 7
quietly regress ermsoft `X'
local r = e(rss)
quietly regress ermsoft `X' if date <= td(01jan1996)
local r1 = e(rss)
local n1 = e(N)
quietly regress ermsoft `X' if date >= td(01jan1996)
local r2 = e(rss)
local n2 = e(N)
psc sec10_9_chow_guide ((`r'-(`r1'+`r2'))/7)/((`r1'+`r2')/(`n1'+`n2'-14))
* textbook Chow test: second regime from January 1996, k = 8
quietly regress ermsoft `X' if date < td(01jan1996)
local r1 = e(rss)
local n1 = e(N)
local cf = ((`r'-(`r1'+`r2'))/8)/((`r1'+`r2')/(`n1'+`n2'-16))
pnum sec10_9_chow f `cf' p Ftail(8,`n1'+`n2'-16,`cf')

quietly regress ermsoft `X'
estat sbcusum, ols
psc sec10_9_cusum r(cusum)

* recursive estimates on the first i + 11 observations
forvalues i = 0/372 {
    quietly regress ermsoft `X' in 1/`=`i'+11'
    file write pfile "sec10_9_recursive,b`=`i'+11'," %21.0g (_b[ersandp]) "," %21.0g (_se[ersandp]) _n
}
parity_close
