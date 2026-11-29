* What If, Chapter 15 (programs 15.1-15.4): outcome regression and propensity
* scores -- Stata reference run of chapter15.do. The bootstrap reads the
* resamples drawn by whatif_data.py.
clear all
do wif_setup.do
parity_open ch15

global X sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71

* Program 15.1
use "$wif/nhefs.dta", clear
gen qsmkintensity = qsmk*smokeintensity
regress wt82_71 qsmk qsmkintensity c.smokeintensity##c.smokeintensity sex race c.age##c.age ///
    ib(last).education c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71
pex ex15_1_inter
lincom 1*_b[qsmk] + 5*1*_b[qsmkintensity]
plc ex15_1_int5
lincom 1*_b[qsmk] + 40*1*_b[qsmkintensity]
plc ex15_1_int40
regress wt82_71 qsmk c.smokeintensity##c.smokeintensity sex race c.age##c.age ///
    ib(last).education c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71
pex ex15_1_main
psc ex15_1_gcomp _b[qsmk]

* Program 15.2  Propensity score
logit qsmk $X
pex ex15_2_logit
predict ps, pr
forvalues a = 0/1 {
    preserve
    keep if qsmk == `a'
    psum ex15_2_ps`a' ps
    restore
}
preserve
sort ps
forvalues j = 1/5 {
    psc ex15_2_low`j' ps[`j']
    psc ex15_2_lowid`j' seqn[`j']
    psc ex15_2_high`j' ps[_N - 5 + `j']
    psc ex15_2_highid`j' seqn[_N - 5 + `j']
}
restore

* Program 15.3  Deciles of the propensity score
xtile ps_dec = ps, nq(10)
forvalues k = 1/10 {
    qui summarize ps if ps_dec == `k'
    psc ex15_3_n`k' r(N)
    psc ex15_3_meanps`k' r(mean)
    qui ttest wt82_71 if ps_dec == `k', by(qsmk)
    psc ex15_3_t`k' r(t)
    psc ex15_3_diff`k' r(mu_1) - r(mu_2)
}
regress wt82_71 qsmk ib(last).ps_dec
pex ex15_3_reg

* Program 15.4  Standardization on the propensity score
use "$wif/nhefs.dta", clear
qui logit qsmk $X
predict ps, pr
expand 2, generate(interv)
expand 2 if interv == 0, generate(interv2)
replace interv = -1 if interv2 == 1
drop interv2
replace wt82_71 = . if interv != -1
replace qsmk = 0 if interv == 0
replace qsmk = 1 if interv == 1
regress wt82_71 qsmk##c.ps
pex ex15_4_reg
predict predY, xb
qui summarize predY if interv == -1
psc ex15_4_observed r(mean)
qui summarize predY if interv == 0
local m0 = r(mean)
psc ex15_4_a0 r(mean)
qui summarize predY if interv == 1
local m1 = r(mean)
psc ex15_4_a1 r(mean)
psc ex15_4_diff `m1' - `m0'

import delimited using "$wif/boot_ch15.csv", clear
tempfile draws
save `draws'
tempname pf
tempfile res
postfile `pf' a0 a1 diff using `res'
forvalues r = 1/500 {
    qui use `draws', clear
    qui keep if rep == `r'
    qui merge m:1 seqn using "$wif/nhefs.dta", keep(match) nogenerate
    qui expand 2, generate(interv_b)
    qui expand 2 if interv_b == 0, generate(interv2_b)
    qui replace interv_b = -1 if interv2_b == 1
    drop interv2_b
    qui replace wt82_71 = . if interv_b != -1
    qui replace qsmk = . if interv_b != -1
    qui logit qsmk $X
    qui predict ps_b, pr
    qui replace qsmk = 0 if interv_b == 0
    qui replace qsmk = 1 if interv_b == 1
    qui regress wt82_71 qsmk##c.ps_b
    qui predict predY_b, xb
    qui summarize predY_b if interv_b == 0
    local b0 = r(mean)
    qui summarize predY_b if interv_b == 1
    post `pf' (`b0') (r(mean)) (r(mean) - `b0')
}
postclose `pf'
use `res', clear
foreach v in a0 a1 diff {
    qui summarize `v'
    psc ex15_4_mean_`v' r(mean)
    psc ex15_4_se_`v' r(sd)
    _pctile `v', percentiles(2.5 97.5)
    psc ex15_4_lo_`v' r(r1)
    psc ex15_4_hi_`v' r(r2)
}
parity_close
