* Imai, Quantitative Social Science, Chapter 7 -- uncertainty (ch07.do).
* Simulations read the draws written by ch07_uncertainty.py (<cache>/sim/).
clear all
do qss_setup.do
parity_open ch07

* 7.1.1 SATE: one sample of potential outcomes, 5,000 assignments
import delimited using "$qss/sim/ch07_sate_y.csv", varnames(1) asdouble clear
putmata y0 y1, replace
import delimited using "$qss/sim/ch07_sate_treat.csv", varnames(nonames) clear
putmata T = (v*), replace
mata: SATE = mean(y1 - y0)
mata: st_numscalar("SATE", SATE)
pnum sec7_1_sate SATE SATE
clear
set obs 5000
mata: st_store(., st_addvar("double", "err"), T*y1/50 - (1 :- T)*y0/50 :- SATE)
psumr sec7_1_sate_error err

* PATE: 5,000 samples
foreach f in y0 y1 treat {
    import delimited using "$qss/sim/ch07_pate_`f'.csv", varnames(nonames) asdouble clear
    putmata P`f' = (v*), replace
}
clear
set obs 5000
mata: m1 = rowsum(Ptreat :* Py1)/50
mata: m0 = rowsum((1 :- Ptreat) :* Py0)/50
mata: se = sqrt(rowsum(Ptreat :* (Py1 :- m1):^2)/49/50 + rowsum((1 :- Ptreat) :* (Py0 :- m0):^2)/49/50)
mata: st_store(., st_addvar("double", "diff"), m1 - m0)
mata: st_store(., st_addvar("double", "se"), se)
gen double err = diff - 1
psumr sec7_1_pate_error err
gen double sq = (diff - SATE)^2
summarize diff
local sd = r(sd)
summarize sq
local rmse = sqrt(r(mean))
summarize se
pnum sec7_1_pate sd `sd' rmse `rmse' mean_se r(mean)

* 7.1.3 confidence intervals and their coverage
local se6 = sqrt(0.6*0.4/1000)
pnum sec7_1_ci 99_lo 0.6-invnormal(0.995)*`se6' 99_hi 0.6+invnormal(0.995)*`se6' ///
    95_lo 0.6-invnormal(0.975)*`se6' 95_hi 0.6+invnormal(0.975)*`se6' ///
    90_lo 0.6-invnormal(0.95)*`se6' 90_hi 0.6+invnormal(0.95)*`se6'
gen double c95 = diff - invnormal(0.975)*se <= 1 & diff + invnormal(0.975)*se >= 1
gen double c90 = diff - invnormal(0.95)*se <= 1 & diff + invnormal(0.95)*se >= 1
summarize c95
local c95 = r(mean)
summarize c90
pnum sec7_1_ci_coverage ci95 `c95' ci90 r(mean)
import delimited using "$qss/sim/ch07_coverage.csv", varnames(nonames) asdouble clear
local terms
local j = 0
foreach s in 50 100 1000 {
    local ++j
    gen double xbar = v`j'/`s'
    gen double sej = sqrt(xbar*(1 - xbar)/`s')
    gen double cov = 0.6 >= xbar - invnormal(0.975)*sej & 0.6 <= xbar + invnormal(0.975)*sej
    summarize cov
    local terms `terms' n`s' `r(mean)'
    drop xbar sej cov
}
pnum sec7_1_coverage `terms'

* 7.1.4 sample size for a margin of error; polls
pnum sec7_1_moe moe1 1.96^2*0.25/0.01^2 moe3 1.96^2*0.25/0.03^2 moe5 1.96^2*0.25/0.05^2
qssimport UNCERTAINTY polls08.csv
gen double days = date("2008-11-04", "YMD") - date(middate, "YMD")
bysort state: egen double mind = min(days)
keep if days == mind
collapse (mean) pred = obama, by(state)
replace pred = pred/100
tempfile pred
save `pred'
qssimport UNCERTAINTY pres08.csv
gen long order = _n
merge 1:1 state using `pred', nogenerate
sort order
gen double actual = obama/100
forvalues j = 1/51 {
    pnum sec7_1_poll_pred s`j' pred[`j']
}
gen double sep = sqrt(pred*(1 - pred)/1000)
gen double cov = pred - invnormal(0.975)*sep <= actual & pred + invnormal(0.975)*sep >= actual
gen double dev = pred - actual
summarize dev
local bias = r(mean)
gen double pb = pred - `bias'
gen double seb = sqrt(pb*(1 - pb)/1000)
gen double covb = pb - invnormal(0.975)*seb <= actual & pb + invnormal(0.975)*seb >= actual
summarize cov
local cov = r(mean)
summarize covb
pnum sec7_1_poll coverage `cov' bias `bias' coverage_bias r(mean)

* 7.1.5-7.1.6 STAR
qssimport UNCERTAINTY STAR.csv
foreach c in 1:small 2:regular {
    gettoken k lab : c, parse(":")
    local lab = substr("`lab'", 2, .)
    summarize g4reading if classtype == `k'
    local n_`lab' = r(N)
    local est_`lab' = r(mean)
    local se_`lab' = r(sd)/sqrt(r(N))
    local q_`lab' = invttail(r(N) - 1, 0.025)
}
foreach lab in small regular {
    local e = `est_`lab''
    local s = `se_`lab''
    pnum sec7_1_star n_`lab' `n_`lab'' est_`lab' `e' se_`lab' `s' lo_`lab' `e'-invnormal(0.975)*`s' ///
        hi_`lab' `e'+invnormal(0.975)*`s' tlo_`lab' `e'-`q_`lab''*`s' thi_`lab' `e'+`q_`lab''*`s'
}
local ate = `est_small' - `est_regular'
local ate_se = sqrt(`se_small'^2 + `se_regular'^2)
pnum sec7_1_star_ate ate `ate' se `ate_se' lo `ate'-invnormal(0.975)*`ate_se' hi `ate'+invnormal(0.975)*`ate_se'
ttest g4reading if inlist(classtype, 1, 2), by(classtype) unequal
ptt sec7_1_star_welch

* 7.2.1 lady tasting tea
forvalues k = 0/4 {
    pnum sec7_2_tea_true c`=`k'+1' comb(4,`k')*comb(4,4-`k')/70
}
preserve
import delimited using "$qss/sim/ch07_tea.csv", varnames(nonames) clear
local g 0 1 1 0 0 1 1 0
gen correct = 0
forvalues j = 1/8 {
    local gj : word `j' of `g'
    replace correct = correct + (v`j' == `gj')
}
forvalues k = 0/4 {
    count if correct == 2*`k'
    local s`k' = r(N)/_N
}
restore
forvalues k = 0/4 {
    pnum sec7_2_tea_sim c`=`k'+1' `s`k''
}
forvalues k = 0/4 {
    pnum sec7_2_tea_diff c`=`k'+1' `s`k''-comb(4,`k')*comb(4,4-`k')/70
}
tabi 4 0 \ 0 4, exact
local px = r(p1_exact)
tabi 3 1 \ 1 3, exact
pnum sec7_2_fisher x_greater `px' y_two r(p_exact)

* 7.2.3 one-sample tests: 550 of 1,018
local xbar = 550/1018
local se5 = sqrt(0.25/1018)
local z = (`xbar' - 0.5)/`se5'
pnum sec7_2_ztest upper 1-normal(`z') two 1-normal(`z')+normal(-`z') z `z' p_one 1-normal(`z') ///
    p_two 2*(1-normal(`z')) lo99 `xbar'-invnormal(0.995)*`se5' hi99 `xbar'+invnormal(0.995)*`se5' ///
    lo95 `xbar'-invnormal(0.975)*`se5' hi95 `xbar'+invnormal(0.975)*`se5'
prtesti 1018 550 0.5, count
local z = r(z)
cii proportions 1018 550, wilson
pnum sec7_2_proptest chi2 `z'^2 p 2*normal(-abs(`z')) lo r(lb) hi r(ub)
* R's prop.test() with the continuity correction, by its formulas
foreach lv in 95 99 {
    local x = 550
    local n = 1018
    local est = `x'/`n'
    local yates = min(0.5, abs(`x' - `n'*0.5))
    local chi2 = (abs(`x' - `n'*0.5) - `yates')^2/(`n'*0.25)
    local zz = invnormal(1 - (1 - `lv'/100)/2)
    local z22n = `zz'^2/(2*`n')
    local pc = `est' + `yates'/`n'
    local hi = cond(`pc' >= 1, 1, (`pc' + `z22n' + `zz'*sqrt(`pc'*(1 - `pc')/`n' + `z22n'/(2*`n')))/(1 + 2*`z22n'))
    local pc = `est' - `yates'/`n'
    local lo = cond(`pc' <= 0, 0, (`pc' + `z22n' - `zz'*sqrt(`pc'*(1 - `pc')/`n' + `z22n'/(2*`n')))/(1 + 2*`z22n'))
    local id = cond(`lv' == 95, "sec7_2_proptest_cc", "sec7_2_proptest_cc99")
    pnum `id' chi2 `chi2' p chi2tail(1,`chi2') lo `lo' hi `hi'
}
ttest g4reading == 710
local q = invttail(r(df_t), 0.025)
file write pfile "sec7_2_ttest710,est," %21.0g (r(mu_1)) "," %21.0g (r(se)) _n
pnum sec7_2_ttest710 stat r(t) p r(p) lo r(mu_1)-`q'*r(se) hi r(mu_1)+`q'*r(se) df r(df_t)

* 7.2.4 two-sample tests
pnum sec7_2_star_p one normal(-abs(`ate')/`ate_se') two 2*normal(-abs(`ate')/`ate_se')
qssimport UNCERTAINTY resume.csv
prtest call, by(race)
local est = r(P_2) - r(P_1)
local zr = -r(z)
pnum sec7_2_resume est `est' se `est'/`zr' z `zr' p normal(-abs(`zr'))
pnum sec7_2_resume_nocc chi2 `zr'^2 p 1-normal(`zr')
* continuity-corrected chi-squared of table(race, call), R's prop.test()
count if race == "black"
local n0 = r(N)
count if race == "white"
local n1 = r(N)
count if race == "black" & call == 0
local a = r(N)
count if race == "white" & call == 0
local c = r(N)
local b = `n0' - `a'
local d = `n1' - `c'
local N = `n0' + `n1'
local delta = `a'/`n0' - `c'/`n1'
local yates = min(0.5, abs(`delta')/(1/`n0' + 1/`n1'))
local chi2 = 0
foreach cell in a:n0:ac b:n0:bd c:n1:ac d:n1:bd {
    tokenize "`cell'", parse(":")
    local o = ``1''
    local r = ``3''
    local colsum = cond("`5'" == "ac", `a' + `c', `b' + `d')
    local E = `r'*`colsum'/`N'
    local chi2 = `chi2' + (abs(`o' - `E') - `yates')^2/`E'
}
pnum sec7_2_resume_cc chi2 `chi2' p 1-normal(sign(`delta')*sqrt(`chi2'))

* 7.2.6 power
local cr = invnormal(0.975)
local ses = sqrt(0.48*0.52/250)
local se0 = sqrt(0.25/250)
local pw1 = normal((0.5 - `cr'*`se0' - 0.48)/`ses') + 1 - normal((0.5 + `cr'*`se0' - 0.48)/`ses')
local sep = sqrt(0.075*0.925*(1/500 + 1/500))
local ses2 = sqrt(0.05*0.95/500 + 0.1*0.9/500)
local pw2 = normal((-`cr'*`sep' + 0.05)/`ses2') + 1 - normal((`cr'*`sep' + 0.05)/`ses2')
pnum sec7_2_power_hand one `pw1' two `pw2'
power twoproportions 0.05 0.1, n(1000)
local pw = r(power)
power twoproportions 0.05 0.1, power(0.9)
pnum sec7_2_power_prop power `pw' n r(N)
power twoproportions 0.05 0.1, power(0.9) nfractional
power onemean 0 0.25, n(100) sd(1)
local pw = r(power)
power onemean 0 0.25, sd(1) power(0.9)
local n = r(N)
power onemean 0 0.25, sd(1) power(0.9) nfractional
local nx = r(N)
power twomeans 0 0.25, sd(1) power(0.9) onesided
local n2 = r(N)
power twomeans 0 0.25, sd(1) power(0.9) onesided nfractional
pnum sec7_2_power_t power `pw' n `n' n_exact `nx' n2 `n2' n2_exact r(N)

* 7.3 regression: minimum wage (chain dummies first, as in the Python design)
qssimport UNCERTAINTY minwage.csv
gen double fullpropbefore = fullbefore/(fullbefore + partbefore)
gen double fullpropafter = fullafter/(fullafter + partafter)
gen double nj = location != "PA"
encode chain, gen(ch)
regress fullpropafter ibn.ch nj fullpropbefore wagebefore, noconstant
pex sec7_3_minwage
predict double f0
local lo = _b[nj] - invttail(e(df_r), 0.025)*_se[nj]
local hi = _b[nj] + invttail(e(df_r), 0.025)*_se[nj]
regress fullpropafter i.ch nj fullpropbefore wagebefore
pex sec7_3_minwage1
predict double f1
pnum sec7_3_minwage_pred noint f0[1] withint f1[1] nj_lo `lo' nj_hi `hi'
qssimport UNCERTAINTY women.csv
regress water reserved
pex sec7_3_women
local q = invttail(e(df_r), 0.025)
pnum sec7_3_women_ci cons_lo _b[_cons]-`q'*_se[_cons] cons_hi _b[_cons]+`q'*_se[_cons] ///
    res_lo _b[reserved]-`q'*_se[reserved] res_hi _b[reserved]+`q'*_se[reserved]

* RD for Tory MPs: each side's fit at a margin of 0
qssimport UNCERTAINTY MPs.csv
regress lnnet margin if party == "tory" & margin < 0
pex sec7_3_tory1
lincom _cons
local f0 = r(estimate)
local s0 = r(se)
pnum sec7_3_tory_y0 fit r(estimate) se r(se) lwr r(lb) upr r(ub)
regress lnnet margin if party == "tory" & margin > 0
pex sec7_3_tory2
lincom _cons
pnum sec7_3_tory_y1 fit r(estimate) se r(se) lwr r(lb) upr r(ub)
local d = r(estimate) - `f0'
local s = sqrt(r(se)^2 + `s0'^2)
pnum sec7_3_rd diff `d' se `s' lo `d'-invnormal(0.975)*`s' hi `d'+invnormal(0.975)*`s' p 2*normal(-abs(`d'/`s'))

parity_close
