* What If, Chapter 16 (programs 16.1-16.5): instrumental variables -- Stata
* reference run of chapter16.do.
clear all
do wif_setup.do
parity_open ch16

use "$wif/nhefs.dta", clear
psum ex16_1_price price82
foreach var of varlist wt82 price82 {
    drop if `var' == .
}
gen byte highprice = (price82 > 1.5 & price82 < .)
forvalues z = 0/1 {
    qui summarize qsmk if highprice == `z'
    psc ex16_1_pa`z' r(mean)
    qui summarize wt82_71 if highprice == `z'
    psc ex16_1_ey`z' r(mean)
    psc ex16_1_n`z' r(N)
}
ttest wt82_71, by(highprice)
psc ex16_1_ttest r(t)
qui summarize qsmk if highprice == 0
local p0 = r(mean)
qui summarize qsmk if highprice == 1
local p1 = r(mean)
qui summarize wt82_71 if highprice == 0
local y0 = r(mean)
qui summarize wt82_71 if highprice == 1
local y1 = r(mean)
psc ex16_1_iv (`y1' - `y0')/(`p1' - `p0')

ivregress 2sls wt82_71 (qsmk = highprice)
pex ex16_2_iv

gen psi = 2.396
gen hspi = wt82_71 - psi*qsmk
logit highprice hspi
pex ex16_3_logit

local k = 0
foreach cut in 1.6 1.7 1.8 1.9 {
    local ++k
    replace highprice = (price82 > `cut' & price82 < .)
    ivregress 2sls wt82_71 (qsmk = highprice)
    pex ex16_4_cut`k'
}
replace highprice = (price82 > 1.5 & price82 < .)
ivregress 2sls wt82_71 sex race c.age c.smokeintensity c.smokeyrs i.exercise i.active c.wt71 (qsmk = highprice)
* exogenous regressors first, then the instrumented one, as sp.iv lists them
matrix b = e(b)
matrix V = e(V)
foreach v in sex race age smokeintensity smokeyrs 1.exercise 2.exercise 1.active 2.active wt71 qsmk _cons {
    local j = colnumb(b, "`v'")
    file write pfile "ex16_5_iv,`v'," %21.0g (b[1, `j']) "," %21.0g (sqrt(V[`j', `j'])) _n
}
file write pfile "ex16_5_iv,_N," %21.0g (e(N)) "," _n

parity_close
