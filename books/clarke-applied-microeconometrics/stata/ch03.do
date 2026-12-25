* Clarke, Applied Microeconometrics, Chapter 3 -- matching and weighting (ch03.do)
* The author's Stata code. Two changes, both marked: the random order of the
* third matching loop is read from the draws ch03_matching.py writes (run it
* first), and `sort pscore' is made stable in the smoking example.
clear all
do cl_setup.do
parity_open ch03

use "$cl/Dehejia_Wahba_2002.dta", clear
gen long obsno = _n
merge 1:1 _n using "$sim/ch03_random.dta", nogen
gen age2    = age*age
gen age3    = age*age*age
gen educ2   = education*education
gen u74     = (re74!=0)
gen u75     = (re75!=0)
gen edure74 = education*re74
gen observational = data_id=="CPS1"|treat==1
gen experimental  = data_id=="Dehejia-Wahba Sample"
logit treat age age2 age3 education educ2 ///
      married nodegree black hispanic re74 ///
      re75 u74 u75 edure74 if observational==1, noconstant
pex ex3_1_logit
predict pscore if observational==1
sum pscore, d
pnum ex3_1_pscore mean r(mean) sd r(sd) p1 r(p1) p25 r(p25) p50 r(p50) p75 r(p75) p99 r(p99) max r(max)

local xvars age age2 age3 education educ2 ///
     married nodegree black hispanic re74 ///
     re75 u74 u75 edure74

* -- nearest neighbour without replacement: ascending, descending, random order
foreach version in NN NN_a NN_r {
    frame create `version'
    frame `version' {
        foreach var in re78 pscore treat `xvars' {
            gen `var' = .
        }
    }
    count if treat==1
    local N_tc = r(N)*2
    frame `version': qui set obs `N_tc'
    preserve
    if "`version'" == "NN" {
        gen treatAlt = treat==0
        sort treatAlt pscore, stable
    }
    if "`version'" == "NN_a" {
        gen treatAlt = treat==0
        gen pscoreAlt = pscore*-1
        sort treatAlt pscoreAlt, stable
    }
    if "`version'" == "NN_r" {
        * book: set seed 1213 / gen random = rnormal() (here read from the shared draws)
        gsort -treat random
    }
    gen unit_sorted = _n
    local j = 1
    forvalues i = 1/185 {
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_t = `var'[`i']
        }
        qui gen double pscore_diff = abs(pscore-`pscore_t') if treat==0
        sort pscore_diff, stable
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_c = `var'[1]
        }
        frame `version' {
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_t' in `j'
            }
            local ++j
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_c' in `j'
            }
            local ++j
        }
        qui drop in 1
        drop pscore_diff
        sort unit_sorted
    }
    restore
}

* -- with replacement
frame create NN_rep
frame NN_rep {
    foreach var in re78 pscore treat `xvars' {
        gen `var' = .
    }
}
qui count if treat==1
local N_tc = r(N)*2
frame NN_rep: qui set obs `N_tc'
preserve
gen treatAlt = treat==0
sort treatAlt, stable
gen unit_sorted = _n
local j = 1
forvalues i = 1/185 {
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_t = `var'[`i']
    }
    qui gen pscore_diff = abs(pscore-`pscore_t') if treat==0
    sort pscore_diff, stable
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_c = `var'[1]
    }
    frame NN_rep {
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_t' in `j'
        }
        local ++j
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_c' in `j'
        }
        local ++j
    }
    drop pscore_diff
    sort unit_sorted
}
restore

* -- callipers
gen treatAlt = treat==0
sort treatAlt, stable
gen unit_sorted = _n
foreach cal in 1 5 10 {
    local caliper = `cal'/100000
    frame create caliper_`cal'
    frame caliper_`cal' {
        foreach var in re78 pscore treat `xvars' {
            gen `var' = .
        }
    }
    frame caliper_`cal': qui set obs 370
    local j = 1
    forvalues i = 1/185 {
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_t = `var'[`i']
        }
        preserve
        qui gen pscore_diff = abs(pscore-`pscore_t') if treat==0
        sort pscore_diff, stable
        qui count if pscore_diff<=`caliper'
        if r(N)>0 qui keep if pscore_diff<=`caliper'
        else      qui keep in 1
        collapse pscore re78 `xvars' treat
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_c = `var'[1]
        }
        frame caliper_`cal' {
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_t' in `j'
            }
            local ++j
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_c' in `j'
            }
            local ++j
        }
        restore
        sort unit_sorted, stable
    }
}

* -- the table: experimental and CPS rows, then every matched sample
matrix M = J(1, 32, .)
local k = 0
foreach var in re78 pscore `xvars' {
    local ++k
    qui sum `var' if treat==1 & experimental==1
    matrix M[1, `k'] = r(mean)
}
foreach var in re78 pscore `xvars' {
    local ++k
    qui sum `var' if observational==1&treat==0
    matrix M[1, `k'] = r(mean)
}
pvec ex3_2_means m M
reg re78 treat if experimental==1
pex ex3_2_nsw
reg re78 treat if observational==1
pex ex3_2_cps

matrix T = J(7, 12, .)
local r = 0
foreach line in NN NN_a NN_r NN_rep caliper_1 caliper_5 caliper_10 {
    local ++r
    cwf `line'
    qui regress re78 treat
    local id = lower("ex3_2_`line'")
    pex `id'
    gen effect = _b[treat]
    qui keep if treat==0
    collapse pscore age education black hispanic nodegree married re74 re75 u74 u75 effect
    local c = 0
    foreach v in pscore age education black hispanic nodegree married re74 re75 u74 u75 effect {
        local ++c
        matrix T[`r', `c'] = `v'[1]
    }
}
cwf default
pvec ex3_2_table t T

* -- maternal smoking
use "$cl/Almond_et_al_2005.dta", clear
gen mmarried_num  = mmarried =="Married"
gen mbsmoke_num   = mbsmoke  =="Smoker"
gen fbaby_num     = fbaby    =="Yes"
local covariates mmarried_num mage fage mrace frace medu fbaby_num monthslb ///
                 fhisp foreign order prenatal deadkids lbweight
logit mbsmoke_num `covariates'
pex ex3_3_logit
predict pscore, pr
* book: sort pscore (unstable: tied scores would be ordered arbitrarily)
sort pscore, stable
gen cdf = _n/_N

capture program drop nnmatch
program define nnmatch
    * nnmatch <frame> <covariates>: the book's loop without replacement
    gettoken fr covariates : 0
    frame create `fr'
    frame `fr' {
        foreach var in mbsmoke_num bweight pscore `covariates' {
            gen `var' = .
        }
    }
    qui count if mbsmoke_num==1
    local N_t  = r(N)
    local N_tc = r(N)*2
    frame `fr': qui set obs `N_tc'
    preserve
    gen treatAlt = mbsmoke_num==0
    sort treatAlt pscore, stable
    gen unit_sorted = _n
    local j = 1
    forvalues i = 1/`N_t' {
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            local `var'_t = `var'[`i']
        }
        qui gen double pscore_diff = abs(pscore-`pscore_t') if mbsmoke_num==0
        sort pscore_diff, stable
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            local `var'_c = `var'[1]
        }
        frame `fr' {
            foreach var of varlist pscore bweight mbsmoke_num `covariates' {
                qui replace `var' = ``var'_t' in `j'
            }
            local ++j
            foreach var of varlist pscore bweight mbsmoke_num `covariates' {
                qui replace `var' = ``var'_c' in `j'
            }
            local ++j
        }
        qui drop in 1
        drop pscore_diff
        sort unit_sorted
    }
    restore
end
nnmatch matched_data `covariates'
frame matched_data {
    count if mbsmoke_num == 1
    local nt = r(N)
    count if mbsmoke_num == 0
    local nc = r(N)
    sum bweight if mbsmoke_num == 1
    local bt = r(mean)
    sum bweight if mbsmoke_num == 0
    local bc = r(mean)
}
pnum ex3_3_matched n_treated `nt' n_control `nc' bweight_t `bt' bweight_c `bc'

quietly summarize pscore if mbsmoke_num == 1
local min_treat = r(min)
scalar lo1 = r(min)
local max_treat = r(max)
scalar hi1 = r(max)
quietly summarize pscore if mbsmoke_num == 0
local min_control = r(min)
scalar lo0 = r(min)
local max_control = r(max)
scalar hi0 = r(max)
* The author keeps the limits in macros. A macro holds 15 significant digits, so
* the treated minimum comes back above the score it was taken from, and that birth
* leaves the common support. Scalars hold the numbers exactly.
gen in_support = pscore>=max(lo1, lo0) & pscore<=min(hi1, hi0)
count if in_support
local k1 = r(N)
count if mbsmoke_num == 1 & in_support
local k2 = r(N)
count if mbsmoke_num == 0 & in_support
local k3 = r(N)
pnum ex3_4_support min_t `min_treat' max_t `max_treat' min_c `min_control' max_c `max_control' kept `k1' kept_t `k2' kept_c `k3'

kdensity pscore if mbsmoke_num==0, at(pscore) gen(pscorefit0 density0) kernel(gaussian) nograph
kdensity pscore if mbsmoke_num==1, at(pscore) gen(pscorefit1 density1) kernel(gaussian) nograph
count
local ntotal = r(N)
count if density1>0.05 & density0>0.05
local p05 = r(N)/`ntotal'*100
count if density1>0.25 & density0>0.25
local p25 = r(N)/`ntotal'*100
local pkeep = 100
local cq = 0
local delta = 0.0001
quietly {
    while `pkeep' > 98 {
        local cq = `cq' + `delta'
        count if (density1 > `cq' & density0 > `cq')
        local nkeep = r(N)
        local pkeep = (`nkeep'/`ntotal') * 100
    }
}
gen smith_todd_keep = (density1 > `cq' & density0 > `cq')
count if smith_todd_keep==1 & mbsmoke_num==1
pnum ex3_4_trim pkeep_05 `p05' pkeep_25 `p25' cq `cq' nkeep `nkeep' kept_t r(N)

global covariates "mmarried_num mage fage mrace frace medu fbaby_num monthslb fhisp foreign order prenatal deadkids lbweight"
capture program drop ttests
program define ttests
    args id
    matrix B = J(14, 2, .)
    local row = 1
    foreach var of global covariates {
        quietly ttest `var', by(mbsmoke_num) unequal
        matrix B[`row', 1] = r(t)
        matrix B[`row', 2] = r(p)
        local ++row
    }
    pvec `id' t B
end
ttests ex3_5_ttest_before
frame matched_data: ttests ex3_5_ttest_after

capture program drop calc_smd
program define calc_smd, rclass
    syntax varname, treat(varname)
    quietly summarize `varlist' if `treat' == 1
    local mean1 = r(mean)
    local var1 = r(Var)
    quietly summarize `varlist' if `treat' == 0
    local mean0 = r(mean)
    local var0 = r(Var)
    local pooled_std = sqrt((`var1' + `var0') / 2)
    return scalar smd = (`mean1' - `mean0') / `pooled_std'
end
capture program drop smds
program define smds
    args id fr
    matrix S = J(14, 2, .)
    local row = 1
    foreach var of global covariates {
        quietly calc_smd `var', treat(mbsmoke_num)
        matrix S[`row', 1] = r(smd)
        frame `fr': quietly calc_smd `var', treat(mbsmoke_num)
        matrix S[`row', 2] = r(smd)
        local ++row
    }
    pvec `id' s S
end
smds ex3_5_smd matched_data
keep if smith_todd_keep==1
nnmatch matched_data_trimmed `covariates'
smds ex3_5_smd_trimmed matched_data_trimmed

* -- GATT/WTO and CO2
use "$cl/Millimet_Tchernis_2009.dta", clear
replace rgdpch = rgdpch / 1000
gen rgdpchXareap = rgdpch * areap
gen rgdpchXpolity = rgdpch * polity
gen areapXpolity = areap * polity
local covariates rgdpch polity areap rgdpchXareap rgdpchXpolity areapXpolity
local treatment gattwto
local outcome co2perc
logit `treatment' `covariates'
pex ex3_6_logit
predict pscore, pr
keep if pscore >= 0.05 & pscore <= 0.95
teffects psmatch (`outcome') (`treatment' `covariates')
file write pfile "ex3_6_psm_ate,effect," %21.0g (_b[ATE:r1vs0.gattwto]) "," %21.0g (_se[ATE:r1vs0.gattwto]) _n
file write pfile "ex3_6_psm_ate,_N," %21.0g (e(N)) "," _n
teffects psmatch (`outcome') (`treatment' `covariates'), atet
file write pfile "ex3_6_psm_att,effect," %21.0g (_b[ATET:r1vs0.gattwto]) "," %21.0g (_se[ATET:r1vs0.gattwto]) _n
file write pfile "ex3_6_psm_att,_N," %21.0g (e(N)) "," _n

foreach var of local covariates {
    sum `var'
    replace `var' = `var' - r(mean)
}
local interaction_terms
foreach var of local covariates {
    gen `var'_T = `var' * `treatment'
    local interaction_terms `interaction_terms' `var'_T
}
reg `outcome' `covariates' `interaction_terms' `treatment'
pex ex3_7_ra
reg `outcome' `covariates' if `treatment' == 0
pex ex3_7_r0
predict Y0hat, xb
reg `outcome' `covariates' if `treatment' == 1
pex ex3_7_r1
predict Y1hat, xb
gen tau_i = Y1hat - Y0hat
sum tau_i
local ate = r(mean)
gen tau_ii = `treatment' * (`outcome' - Y0hat) + (1 - `treatment') * (Y1hat - `outcome')
sum tau_ii
local tii = r(mean)
summ tau_i if `treatment' == 1
pnum ex3_7_tau ate `ate' mean_tau_ii `tii' att r(mean)

gen weights = .
replace weights = 1/pscore     if `treatment' == 1
replace weights = 1/(1-pscore) if `treatment' == 0
gen Y_w = .
replace Y_w = `outcome'/pscore if `treatment'==1
replace Y_w = `outcome'/(1-pscore) if `treatment'==0
gen W_w = .
replace W_w = 1/pscore if `treatment'==1
replace W_w = 1/(1-pscore) if `treatment'==0
sum Y_w if `treatment'==1
scalar NT = r(sum)
sum Y_w if `treatment'==0
scalar NC = r(sum)
sum W_w if `treatment'==1
scalar DT = r(sum)
sum W_w if `treatment'==0
scalar DC = r(sum)
scalar ATE = (NT/DT) - (NC/DC)
reg `outcome' `treatment' [aw = weights]
pex ex3_8_ipw
gen weightsATT = .
replace weightsATT = 1 if `treatment' == 1
replace weightsATT = pscore / (1 - pscore) if `treatment' == 0
gen Y_w_ATT = .
replace Y_w_ATT = `outcome' if `treatment' == 1
replace Y_w_ATT = `outcome' * pscore / (1 - pscore) if `treatment' == 0
sum Y_w_ATT if `treatment' == 1
scalar NT = r(sum)
sum Y_w_ATT if `treatment' == 0
scalar NC = r(sum)
sum weightsATT if `treatment' == 1
scalar DT = r(sum)
sum weightsATT if `treatment' == 0
scalar DC = r(sum)
scalar ATT = (NT/DT) - (NC/DC)
reg `outcome' `treatment' [aw = weightsATT]
pex ex3_8_ipw_att
pnum ex3_8_manual ate ATE att ATT

parity_close
