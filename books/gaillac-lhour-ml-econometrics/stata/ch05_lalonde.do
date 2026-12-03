* Section 5.5: the experimental benchmark and the ATT by double machine learning
* with a logit propensity score and an OLS outcome model, on the folds written
* by ch05_methodology.py (the book's seed); scores outside [0.01, 0.99] dropped.
import delimited using "$gl/nsw.csv", clear asdouble varnames(1)
regress re78 treated if inlist(sample, "treated", "experimental")
pex sec5_5_experimental

import delimited using "$gl/sim/ch05_nsw.csv", clear asdouble
local X age education black hispanic married nodegree re74 re75 noincome74 noincome75
gen double gam = .
forvalues k = 1/5 {
    quietly logit treated `X' if fold != `k'
    quietly predict double ps if fold == `k', pr
    quietly regress re78 `X' if fold != `k'
    quietly predict double yh if fold == `k'
    gen byte cs = fold == `k' & ps >= .01 & ps <= .99
    quietly summarize treated if cs
    quietly replace gam = (treated - (1 - treated)*ps/(1 - ps))*(re78 - yh)/r(mean) if cs
    drop ps yh cs
}
summarize gam
file write pfile "sec5_5_dml,est," %21.0g (r(mean)) "," %21.0g (r(sd)/sqrt(r(N))) _n
file write pfile "sec5_5_dml,_N," %21.0g (r(N)) "," _n
