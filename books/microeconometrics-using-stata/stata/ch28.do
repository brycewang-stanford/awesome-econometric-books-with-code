* Microeconometrics Using Stata (2nd ed.), Chapter 28: prediction and model
* selection -- Stata reference run of the comparable parts of
* mus228prediction.do. The data, split and folds come from mus_data.py.
* Cross-validated, adaptive and plug-in lasso, elastic net, neural nets,
* random forests, boosting, po/ds/xpo regressions are left out.
clear all
do mus_setup.do
parity_open ch28

import delimited using "$mus/ch28_split.csv", clear
tempfile split
save `split'
import delimited using "$mus/sim_ch28_sim.csv", clear asdouble
generate double x1 = z1
generate double x2 = 0.5*z1 + sqrt(1 - 0.5^2)*z2
generate double x3 = 0.5*z1 + (0.5 - 0.25)/sqrt(0.75)*z2 + sqrt(1 - 0.25 - (0.25^2)/0.75)*z3
generate double y = 2 + 1*x1 + 3*e
merge 1:1 _n using `split', nogenerate
psum sec28_2_summ y x1 x2 x3
regress y x1 x2 x3, vce(robust)
pex sec28_2_ols
global xlist1
global xlist2 x1
global xlist3 x2
global xlist4 x3
global xlist5 x1 x2
global xlist6 x2 x3
global xlist7 x1 x3
global xlist8 x1 x2 x3
qui regress y $xlist8
scalar s2full = e(rmse)^2
forvalues k = 1/8 {
    qui regress y ${xlist`k'}
    psc sec28_2_mse`k' e(rss)/e(N)
    psc sec28_2_r2adj`k' e(r2_a)
    psc sec28_2_aic`k' -2*e(ll) + 2*e(rank)
    psc sec28_2_bic`k' -2*e(ll) + e(rank)*ln(e(N))
    psc sec28_2_cp`k' e(rss)/s2full - e(N) + 2*e(rank)
}
forvalues k = 1/8 {
    qui regress y ${xlist`k'} if dtrain == 1
    qui predict double yh
    qui generate double es = (yh - y)^2
    summarize es if dtrain == 0, meanonly
    psc sec28_3_test`k' r(mean)
    drop yh es
}
forvalues k = 1/8 {
    scalar cv = 0
    forvalues f = 1/5 {
        qui regress y ${xlist`k'} if foldnum != `f'
        qui predict double yh
        qui generate double es = (yh - y)^2
        summarize es if foldnum == `f', meanonly
        scalar cv = cv + r(mean)/5
        drop yh es
    }
    psc sec28_3_cv`k' cv
}

* The lasso at fixed penalties
qui lasso linear y x1 x2 x3, selection(none)
lassoselect lambda = 0.1
matrix b = e(b)
local names : colnames b
forvalues j = 1/`=colsof(b)' {
    local nm : word `j' of `names'
    file write pfile "sec28_4_lasso01,`nm'," %21.0g (b[1,`j']) ",0" _n
}
lassoselect lambda = 0.5
matrix b = e(b)
local names : colnames b
forvalues j = 1/`=colsof(b)' {
    local nm : word `j' of `names'
    file write pfile "sec28_4_lasso05,`nm'," %21.0g (b[1,`j']) ",0" _n
}

* Principal components of the standardized regressors
foreach var in x1 x2 x3 {
    qui egen double z`var' = std(`var')
}
pca x1 x2 x3
matrix ev = e(Ev)
matrix L = e(L)
forvalues j = 1/3 {
    psc sec28_5_ev`j' ev[1,`j']
    psc sec28_5_load1_`j' abs(L[`j',1])
}
predict double pc1, score
regress y pc1
psc sec28_5_r2_pc1 e(r2)

* Expenditure data: small and full OLS
use "$mus/mus203mepsmedexp", clear
keep if ltotexp != .
global xlist2 income educyr age famsze totchr
global dlist2 female white hisp marry northe mwest south msa phylim actlim injury priolist hvgg
global rlist2 c.($xlist2)##c.($xlist2) i.($dlist2) c.($xlist2)#i.($dlist2)
regress ltotexp suppins $xlist2 $dlist2, vce(robust)
pkeep sec28_8_small suppins
regress ltotexp suppins $rlist2, vce(robust)
pkeep sec28_8_full suppins

* Acemoglu-Johnson-Robinson with the controls the lasso selects
use "$mus/mus228ajr", clear
summarize logpgp95 avexpr logem4
ivregress 2sls logpgp95 (avexpr = logem4) edes1975 avelf temp2 iron zinc, vce(robust)
endoglast
pex sec28_9_iv

parity_close
