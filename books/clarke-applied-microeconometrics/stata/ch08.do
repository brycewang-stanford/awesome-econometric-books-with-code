* Clarke, Applied Microeconometrics, Chapter 8 -- QTEs and MTEs (ch08.do)
* The author's Stata code. Left out: graphs, the mtefe estimates (no
* StatsPAI counterpart) and the f(P|X) surface; results are exported for
* tools/compare.py. Needs lprobust (nprobust, net install from
* https://raw.githubusercontent.com/nppackages/nprobust/master/stata).
clear all
do cl_setup.do
parity_open ch08

* -- experimental QTEs
use "$cl/Dehejia_Wahba_2002.dta", clear
keep if data_id == "Dehejia-Wahba Sample"
_pctile re78 if treat == 1, p(80)
scalar q80_treated = r(r1)
_pctile re78 if treat == 0, p(80)
scalar q80_control = r(r1)
_pctile re78 if treat==1, p(25, 50, 75)
local FY1_25 = r(r1)
local FY1_50 = r(r2)
local FY1_75 = r(r3)
_pctile re78 if treat==0, p(25, 50, 75)
local FY0_25 = r(r1)
local FY0_50 = r(r2)
local FY0_75 = r(r3)
summarize re78 if treat == 1
scalar mean_treated = r(mean)
summarize re78 if treat == 0
scalar mean_control = r(mean)
pnum ex8_1_qte q80_t q80_treated q80_c q80_control qte80 q80_treated-q80_control qte25 `FY1_25'-`FY0_25' qte50 `FY1_50'-`FY0_50' qte75 `FY1_75'-`FY0_75' ate mean_treated-mean_control
gen FY1      = .
gen FY0      = .
gen quantile = .
forvalues q=1/99 {
    qui centile re78 if treat == 1, centile(`q')
    qui replace FY1 = r(c_1) in `q'
    qui centile re78 if treat == 0, centile(`q')
    qui replace FY0 = r(c_1) in `q'
    qui replace quantile = `q' in `q'
}
mkmat FY1 FY0 in 1/99, matrix(C)
pvec ex8_1_centiles c C
qreg re78 treat, quantile(0.8)
pex ex8_1_qreg80
* qreg's solution need not be unique: the check function at Stata's own
* coefficients is exported too (*_obj)
capture program drop qobj
program define qobj          // qobj <tau> [<equation>]: scalar qobj
    args tau eq
    tempvar xb rho
    if "`eq'" == "" qui predict double `xb' if e(sample), xb
    else            qui predict double `xb' if e(sample), equation(`eq')
    qui gen double `rho' = (re78 - `xb') * (`tau' - (re78 < `xb'))
    qui summarize `rho'
    scalar qobj = r(sum)
end
qobj 0.8
psc ex8_1_qreg80_obj scalar(qobj)
sort treat re78
drop in 1
foreach p of numlist 25 50 70 {
    qreg re78 treat, quantile(`p')
    pex ex8_1_qreg`p'
    _pctile re78 if treat == 1, p(`p')
    local F1 = r(r1)
    _pctile re78 if treat == 0, p(`p')
    local F0 = r(r1)
    pnum ex8_1_pct`p' treat `F1' control `F0'
}

* -- observational QTEs
use "$cl/Dehejia_Wahba_2002.dta", clear
keep if data_id=="CPS1"|treat==1
gen age2    = age*age
gen age3    = age*age*age
gen educ2   = education*education
gen u74     = (re74==0)
gen u75     = (re75==0)
gen edure74 = education*re74
local xvars age age2 age3 education educ2 black hisp marr re74 re75 u74 u75 edure74
set seed 121316
sqreg re78 treat `xvars', quantile(0.25 0.5 0.75 0.8) reps(100)
matrix SQ = e(b)
pvec ex8_2_sqreg b SQ
foreach t in 25 50 75 80 {
    qobj 0.`t' q`t'
    pnum ex8_2_sqreg_obj q`t' scalar(qobj)
}
local i = 1
forvalues q=20/95 {
    qui qreg re78 treat `xvars', quantile(0.`q')
    file write pfile "ex8_2_cqte,q`q'," %21.0g (_b[treat]) "," %21.0g (_se[treat]) _n
    qobj 0.`q'
    pnum ex8_2_cqte_obj q`q' scalar(qobj)
}
foreach t in 25 50 75 {
    ivqte re78 `xvars' (treat), quantiles(0.`t') variance
    pnum ex8_2_ivqte_cond`t' treat el(e(b),1,1)
}
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) variance
matrix FQ = e(b)
pvec ex8_2_firpo q FQ
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) trim(0) variance
ivqte re78 (treat), quantiles(0.25 0.5 0.75 0.8) continuous(age age2 age3 education educ2 re74 re75  edure74) dummy(black hisp marr u74 u75) trim(0.05) variance

* -- Londono-Velez et al. (2020)
use "$cl/LondonoVelez_et_al_2020", clear
keep if icfes_per==20142
keep if eligible_saber11==1
egen cut = cut(running_sisben), at(-50(2)50)
bysort cut: egen bin =  mean(beneficiary_spp)
preserve
keep if cut < .
collapse (first) bin, by(cut)
mkmat bin, matrix(BINS)
pvec ex8_3_bins b BINS
restore

* -- extrapolating the effect away from the cut-off (lprobust)
gen c0 = 40.75 in 1
lprobust spadies_any sisben_score if sisben_area==3&sisben_score < 40.75, eval(c0)
matrix R0 = e(Result)
local mu_0_l_l = e(Result)[1,5]
local v_0_l_l = e(Result)[1,8]^2
gen c1 = 50 in 1
lprobust spadies_any sisben_score if sisben_area==3&sisben_score >= 40.75, eval(c1)
matrix R1 = e(Result)
local mu_1_l_x = e(Result)[1,5]
local v_1_l_x = e(Result)[1,8]^2
generate c2 = 40.75 in 1
replace  c2 = 50    in 2
lprobust spadies_any sisben_score if sisben_area==1&sisben_score < 57.21, eval(c2) covgrid bwselect("mse-dpi")
matrix R2 = e(Result)
local mu_0_h_l = e(Result)[1,5]
local mu_0_h_x = e(Result)[2,5]
local v_0_h_l  = e(Result)[1,8]^2
local v_0_h_x  = e(Result)[2,8]^2
local cov      = e(cov_rb)[2,1]
* h, N, tau_us, tau_bc, se_us, se_rb of each point, in the order of the Python table
matrix LP = (R0[1,2..8] \ R1[1,2..8] \ R2[1..2,2..8])
matrix LP = (LP[1...,1], LP[1...,3..7])
pvec ex8_3_lprobust r LP
local effect = `mu_1_l_x'-(`mu_0_h_x'+`mu_0_l_l'-`mu_0_h_l')
local variance = `v_0_l_l'+`v_1_l_x'+`v_0_h_l'+`v_0_h_x'-2*`cov'
pnum ex8_3_extrap50 effect `effect' variance `variance'
local j = 0
foreach num of numlist 41(0.8)57.2 {
    qui lprobust spadies_any sisben_score if sisben_area==3&sisben_score < 40.75, eval(c0)
    local mu_0_l_l = e(Result)[1,5]
    local v_0_l_l = e(Result)[1,8]^2
    qui replace c1 = `num' in 1
    qui lprobust spadies_any sisben_score if sisben_area==3&sisben_score >= 40.75, eval(c1)
    local mu_1_l_x = e(Result)[1,5]
    local v_1_l_x = e(Result)[1,8]^2
    qui replace  c2 = `num' in 2
    qui lprobust spadies_any sisben_score if sisben_area==1&sisben_score < 57.21, eval(c2) covgrid bwselect("mse-dpi")
    local mu_0_h_l = e(Result)[1,5]
    local mu_0_h_x = e(Result)[2,5]
    local v_0_h_l  = e(Result)[1,8]^2
    local v_0_h_x  = e(Result)[2,8]^2
    local cov      = e(cov_rb)[2,1]
    local effect =  `mu_1_l_x'-(`mu_0_h_x'+`mu_0_l_l'-`mu_0_h_l')
    local variance = `v_0_l_l'+`v_1_l_x'+`v_0_h_l'+`v_0_h_x'-2*`cov'
    local ++j
    file write pfile "ex8_3_extrap,x`j'," %21.0g (`effect') "," %21.0g (sqrt(`variance')) _n
}

* -- Carneiro et al. (2017)
use "$cl/Carneiro_et_al_2017.dta", clear
local X age age2 r_protest r_cathol r_other elem_f jsec_f edumiss_f elem_m jsec_m edumiss_m rural kmsd prov_*
egen nmiss = rowmiss(`X' learnhr00 dschool kmsmp)
keep if nmiss == 0
logit dschool kmsmp INT_* `X'
pex ex8_4_logit
predict ps_manual
summarize ps_manual if dschool==1, meanonly
local min1 = r(min)
local max1 = r(max)
summarize ps_manual if dschool==0, meanonly
local min0 = r(min)
local max0 = r(max)
local CS_min = max(`min1', `min0')
local CS_max = min(`max1', `max0')
gen CS_dummy = (ps_manual >= `CS_min' & ps_manual <= `CS_max')
count if CS_dummy == 1
local n_in = r(N)
count if CS_dummy == 0
pnum ex8_4_support cs_min `CS_min' cs_max `CS_max' n_in `n_in' n_out r(N)
keep if CS_dummy == 1
foreach v of varlist `X' {
    gen PX_`v' = ps_manual * `v'
}
reg learnhr00 `X' PX_* c.ps_manual##c.ps_manual##c.ps_manual##c.ps_manual, vce(robust)
margins, dydx(ps_manual) at(ps_manual=(0(0.01)1)) saving("$sim/mte_grid", replace)
matrix MB = r(b)
matrix MV = r(V)
forvalues j = 0(5)100 {
    local c = `j' + 1
    file write pfile "ex8_5_mte,p`j'," %21.0g (MB[1,`c']) "," %21.0g (sqrt(MV[`c',`c'])) _n
}
gen _at = round(ps_manual*100)+1
merge m:1 _at using "$sim/mte_grid", keep(master match) nogen
sum _margin if ps_manual>=0.05 & ps_manual<0.2 & dschool==0
local low = r(mean)
sum _margin if ps_manual>=0.55 & ps_manual<0.7 & dschool==0
local high = r(mean)
logit dschool kmsmp INT_* `X'
predict xb_orig_idx, xb
gen kmsmp_policy = max(kmsmp - 0.1, 0)
gen xb_policy_idx = xb_orig_idx - _b[kmsmp]*kmsmp + _b[kmsmp]*kmsmp_policy
gen ps_policy = invlogit(xb_policy_idx)
gen shifted = (dschool==0 & ps_policy > ps_manual)
count if shifted == 1
local nsh = r(N)
sum _margin if shifted==1
pnum ex8_5_prte mte_low `low' mte_high `high' n_shifted `nsh' prte r(mean)

parity_close
