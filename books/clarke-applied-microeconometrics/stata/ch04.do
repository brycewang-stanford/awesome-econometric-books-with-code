* Clarke, Applied Microeconometrics, Chapter 4 -- difference-in-differences (ch04.do)
* The author's Stata code. Changes, all marked: the wild cluster bootstrap
* and the cluster bootstrap read their random draws from the files
* ch04_difference_in_differences.py writes (run it first); the graphs are
* left out; results are exported for tools/compare.py.
clear all
do cl_setup.do
parity_open ch04

* -- inference with few clusters
use "$cl/Porter_Serra_2020.dta", clear
keep if female == 1
local xs yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class
reg econmajor `xs', cluster(class_fe2)
pex ex4_1_ols
scalar t_beta3_hat = _b["treat2016"] / _se["treat2016"]
reg econmajor yr_2016 treatment_class female_prof instate freshman american acumgpa gradeprinciples small_class, cluster(class_fe2)
matrix LPM_r = e(b)
predict eps_tilde, resid
* book: a Rademacher sign per cluster from runiform(); here the shared signs s1..s999
merge m:1 class_fe2 using "$sim/ch04_wild_signs.dta", nogen
local exceed = 0
local nb = 0
forvalues b = 1/999 {
    quietly {
        gen berrors = eps_tilde * s`b'
        gen beconmajor = LPM_r[1, 10] + LPM_r[1, 1] * yr_2016 + LPM_r[1, 2] * treatment_class + ///
            LPM_r[1, 3] * female_prof + LPM_r[1, 4] * instate + LPM_r[1, 5] * freshman + ///
            LPM_r[1, 6] * american + LPM_r[1, 7] * acumgpa + LPM_r[1, 8] * gradeprinciples + ///
            LPM_r[1, 9] * small_class + berrors
        reg beconmajor `xs', cluster(class_fe2)
        if abs(_b["treat2016"] / _se["treat2016"]) > abs(t_beta3_hat) local ++exceed
        drop berrors beconmajor
    }
}
pnum ex4_1_wild_manual p `exceed'/999

use "$cl/Porter_Serra_2020.dta", clear
keep if female == 1
reg econmajor `xs', cluster(class_fe2)
* the installed boottest library was compiled by Stata 19.5; compile its
* Mata source into memory for Stata 18 (without rewriting the library)
tempfile bt
filefilter "`c(sysdir_plus)'b/boottest.mata" `bt', from("mata mlib") to("// mata mlib") replace
quietly do `bt'
set seed 121316
boottest treat2016, reps(999) weight(webb) bootcluster(class_fe2) nograph
psc ex4_1_boottest r(p)
* book: vce(bootstrap, reps(999) cluster(class_fe2)); here the same pairs
* cluster bootstrap with the shared cluster counts as frequency weights
merge m:1 class_fe2 using "$sim/ch04_cluster_boot.dta", nogen
reg econmajor `xs'
matrix B0 = e(b)
local nobs = e(N)
matrix BS = J(999, 11, .)
forvalues b = 1/999 {
    quietly reg econmajor `xs' [fw=c`b']
    matrix BS[`b', 1] = e(b)
}
preserve
clear
svmat BS
matrix SE = J(1, 11, .)
forvalues j = 1/11 {
    quietly sum BS`j'
    matrix SE[1, `j'] = r(sd)
}
restore
local names : colnames B0
local j = 0
foreach t of local names {
    local ++j
    file write pfile "ex4_1_bootstrap,`t'," %21.0g (B0[1,`j']) "," %21.0g (SE[1,`j']) _n
}
file write pfile "ex4_1_bootstrap,_N," %21.0g (`nobs') "," _n

* -- three-unit simulation
clear
set obs 30
gen obs  = _n
gen unit = ceil(obs/10)
bys unit: gen year = _n+1999
gen treat = 2006 if unit==2
replace treat = 2003 if unit==3
gen time = year - treat
gen post = time>=0 & time!=.
replace treat = 0 if treat==.
replace time  = 0 if time==.
replace post  = 0 if post==.
gen y1 = 2 + (year - 2000) * 0.2 + 1 * unit + 1 * post * unit + 0 * post * unit * time
gen y2 = 2 + (year - 2000) * 0.2 + 1 * unit + 1 * post * unit + 0.45 * post * unit * time
qui reg y1 i.unit i.year post
psc ex4_2_twfe_y1 _b[post]
qui reg y2 i.unit i.year post
psc ex4_2_twfe_y2 _b[post]

* Goodman-Bacon: the book computes the 2x2 for the later group from means
* (y1) and by regression (y2); both are exported in the same order
foreach v in y1 y2 {
    qui reg `v' post i.year i.unit if unit != 2
    scalar bku = _b[post]
    if "`v'" == "y1" {
        qui sum y1 if unit == 2 & post == 1
        scalar y1treatmeanpost = r(mean)
        qui sum y1 if unit == 2 & post == 0
        scalar y1treatmeanpre = r(mean)
        qui sum y1 if unit == 1 & year >= 2006
        scalar y1controlmeanpost = r(mean)
        qui sum y1 if unit == 1 & year < 2006
        scalar y1controlmeanpre = r(mean)
        scalar blu = (y1treatmeanpost - y1treatmeanpre) - (y1controlmeanpost - y1controlmeanpre)
    }
    else {
        qui reg y2 post i.year i.unit if unit != 3
        scalar blu = _b[post]
    }
    qui reg `v' post i.year i.unit if unit != 1 & year < 2006
    scalar bklk = _b[post]
    qui reg `v' post i.year i.unit if unit != 1 & year > 2002
    scalar bkll = _b[post]
    scalar nk = 1/3
    scalar nl = 1/3
    scalar nu = 1/3
    qui sum post if unit == 3
    scalar Dk = r(mean)
    qui sum post if unit == 2
    scalar Dl = r(mean)
    scalar VkU = 0.5*0.5*(Dk)*(1-Dk)
    scalar VlU = 0.5*0.5*(Dl)*(1-Dl)
    scalar Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
    scalar Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
    qui reg post i.unit i.year
    predict residuals, residuals
    gen residuals2 = residuals^2
    qui sum residuals2
    scalar VD = r(mean)
    drop residuals residuals2
    scalar wkU = ((nk + nu)^2*VkU)/VD
    scalar wlU = ((nl + nu)^2*VlU)/VD
    scalar wklk = (((nk + nl)*(1-Dl))^2*Vklk)/VD
    scalar wkll = (((nk + nl)*Dk)^2*Vkll)/VD
    scalar tau = wkU * bku + wlU * blu + wklk * bklk + wkll * bkll
    pnum ex4_2_bacon_`v' b_ku bku b_lu blu b_klk bklk b_kll bkll w_ku wkU w_lu wlU w_klk wklk w_kll wkll tau tau
}

* de Chaisemartin and D'Haultfoeuille
gen y1_c = 2 + (year - 2000) * 0.2 + 1 * unit + 0 * post * unit + 0 * post * unit * (time)
gen Delta_st = y1 - y1_c if post == 1
quietly {
    reg post i.unit i.year
    predict eps_st, residuals
    replace eps_st = . if post != 1
    sum eps_st
    gen w_st = eps_st / r(sum)
}
gen Delta_times_w = Delta_st * w_st
sum Delta_times_w
local d1 = r(sum)
gen Delta_st2 = y2 - y1_c if post == 1
gen Delta_times_w2 = Delta_st2 * w_st
sum Delta_times_w2
local d2 = r(sum)
pnum ex4_2_dcdh y1 `d1' y2 `d2'
mkmat w_st if post == 1, matrix(W)
pvec ex4_2_dcdh_weights w W

* -- event study: unilateral divorce and female suicide
use "$cl/Stevenson_Wolfers_2006.dta", clear
gen timeToTreat = year - _nfd
levelsof timeToTreat, local(RelTimes)
foreach i of local RelTimes {
    if `i' < 0 local num = abs(`i')
    if `i' < 0 gen Lead`num' = (timeToTreat == `i')
    if `i' >= 0 gen Lag`i' = (timeToTreat == `i')
}
reghdfe asmrs Lead21-Lead2 Lag* pcinc asmrh cases, absorb(stfips year) vce(cluster stfips)
pex ex4_3_es

* interaction-weighted estimator by hand
levelsof _nfd, local(Cohorts)
foreach i of local Cohorts {
    gen E`i' = (_nfd == `i')
}
foreach e of varlist E* {
    foreach l of varlist Lead21-Lead2 Lag* {
        gen CATT_`e'_`l' = `e' * `l'
    }
}
foreach CATT of varlist CATT* {
    qui sum `CATT'
    if r(mean) == 0 drop `CATT'
}
qui reghdfe asmrs CATT* pcinc asmrh cases, absorb(stfips year) vce(cluster stfips)
levelsof _nfd, local(Cohorts)
local n_cohorts = r(r)
levelsof timeToTreat, local(RelTimes)
local n_reltime = r(r)
matrix deltas = J(`n_reltime', `n_cohorts', .)
local col = 0
foreach e of varlist E* {
    local col = `col' + 1
    local row = 0
    foreach l of varlist Lead* Lag* {
        local row = `row' + 1
        if "`l'" == "Lead1" matrix deltas[`row', `col'] = 0
        cap matrix deltas[`row', `col'] = _b[CATT_`e'_`l']
    }
}
matrix w1 = J(`n_reltime', `n_cohorts', .)
local col = 0
foreach e of varlist E* {
    local col = `col' + 1
    qui reg `e' Lead21-Lead2 Lag*, nocons
    local row = 0
    foreach l of varlist Lead* Lag* {
        local row = `row' + 1
        if "`l'" == "Lead1" matrix w1[`row', `col'] = 0
        if "`l'" == "Lead1" continue
        cap matrix w1[`row', `col'] = _b[`l']
        if w1[`row', `col'] == 0  matrix w1[`row', `col'] = .
    }
}
matrix ws = w1
matrix coefs = J(`n_reltime', 1, .)
local row = 0
foreach l of varlist Lead* Lag* {
    local row = `row' + 1
    if "`l'" == "Lead1" matrix coefs[`row', 1] = 0
    if "`l'" == "Lead1" continue
    local suma = 0
    forvalues i = 1/`n_cohorts' {
        if deltas[`row', `i'] == . continue
        local suma = `suma' + deltas[`row', `i'] * ws[`row', `i']
    }
    matrix coefs[`row', 1] = `suma'
}
pvec ex4_3_iw_manual iw coefs
gen control = (_nfd == .)
eventstudyinteract asmrs Lead21-Lead2 Lag*, cohort(_nfd) control_cohort(control) absorb(i.stfips i.year) covariates(pcinc asmrh cases) vce(cluster stfips)
matrix bIW = e(b_iw)
matrix VIW = e(V_iw)
pbv ex4_3_sa e bIW VIW

* -- four heterogeneity-robust event studies (leads binned at -6, lags at 15)
use "$cl/Stevenson_Wolfers_2006.dta", clear
gen timeToTreat = year - _nfd
gen Lead6 = timeToTreat<=-6
foreach l of numlist 5(-1)2 {
    gen Lead`l' = timeToTreat==-`l'
}
foreach l of numlist 0(1)14 {
    gen Lag`l'  = timeToTreat==`l'
}
gen Lag15  = timeToTreat>=15&timeToTreat!=.
gen control = (_nfd == .)
qui eventstudyinteract asmrs Lead* Lag*, cohort(_nfd) control_cohort(control) absorb(i.stfips i.year) vce(cluster stfips)
matrix bSA = e(b_iw)
matrix VSA = e(V_iw)
pbv ex4_4_sa e bSA VSA

did_multiplegt_dyn asmrs stfips year post, effects(15) placebo(6) cluster(stfips)
matrix dCDH = J(22, 2, .)
local rowcounter = 0
forvalues i = -6/15 {
    local rowcounter = `rowcounter' + 1
    if `i' < 0 local ename "Placebo_`=abs(`i')'"
    if `i' >= 0 local ename "Effect_`i'"
    matrix define dCDH[`rowcounter', 1] = e(estimates)["`ename'",1]
    matrix define dCDH[`rowcounter', 2] = e(variances)["`ename'",1]
}
pbm ex4_4_dcdh e dCDH

gen _nfd2 = _nfd
replace _nfd2 = 0 if _nfd == .
csdid asmrs, ivar(stfips) time(year) gvar(_nfd2) notyet
estat event, window(-6 15)
matrix CSb = r(b)
matrix CSV = r(V)
local names : colnames CSb
local j = 0
local k = 0
foreach t of local names {
    local ++j
    if inlist("`t'", "Pre_avg", "Post_avg") continue
    local ++k
    file write pfile "ex4_4_cs,e`k'," %21.0g (CSb[1,`j']) "," %21.0g (sqrt(CSV[`j',`j'])) _n
}

did_imputation asmrs stfips year _nfd, horizons(0/15) pretrends(6)
matrix BJS = J(22, 2, .)
local rowcounter = 0
forvalues i = -6/15 {
    local rowcounter = `rowcounter' + 1
    if `i' < 0 local ename "pre`=abs(`i')'"
    if `i' >= 0 local ename "tau`i'"
    matrix define BJS[`rowcounter', 1] = e(b)[1,"`ename'"]
    matrix define BJS[`rowcounter', 2] = e(V)["`ename'","`ename'"]
}
pbm ex4_4_bjs e BJS

* -- synthetic control and synthetic difference-in-differences
use "$cl/Abadie_et_al_2010.dta", clear
tsset state year
synth cigsale cigsale(1970) cigsale(1971) cigsale(1972) cigsale(1973) ///
              cigsale(1974) cigsale(1975) cigsale(1976) cigsale(1977) ///
              cigsale(1978) cigsale(1979) cigsale(1980) cigsale(1981) ///
              cigsale(1982) cigsale(1983) cigsale(1984) cigsale(1985) ///
              cigsale(1986) cigsale(1987) cigsale(1988),              ///
   trunit(3) trperiod(1989)
matrix SW = e(W_weights)
matrix SWt = SW[1..., 2]'
pvec ex4_5_synth_w w SWt
psc ex4_5_synth_rmspe e(RMSPE)[1,1]
gen treated = state==3&year>=1989
decode state, gen(statename)
foreach m in sdid sc did {
    set seed 121316
    sdid cigsale statename year treated, method(`m') vce(placebo)
    local att_`m' = e(ATT)
}
pnum ex4_5_sdid sdid `att_sdid' sc `att_sc' did `att_did'

parity_close
