* Clarke, Applied Microeconometrics, Chapter 2 -- randomised experiments (ch02.do)
* The author's Stata code; bootstrap samples are read from the draws that
* ch02_experiments.py writes (run it first).
clear all
do cl_setup.do
parity_open ch02

use "$cl/Bari_et_al_2024.dta", clear
reg biz_ta A if wave==1, robust
pex ex2_1_ols
summarize biz_ta if A==1 & wave==1
scalar mean_treatment = r(mean)
summarize biz_ta if A==0 & wave==1
scalar mean_control = r(mean)
pnum ex2_1_diff mean_treatment mean_treatment mean_control mean_control diff mean_treatment-mean_control

gen temp = mpall if wave==0
bys id: egen manage = mean(temp)
sum manage
replace manage = manage-r(mean)
gen Amanage = A*manage
reg biz_ta A Amanage manage if wave==1, robust
pex ex2_2_het

clear
input Y W
34 1
27 1
29 1
14 0
18 0
24 0
end
sum Y if W == 1
local mean_Y1 = r(mean)
sum Y if W == 0
local mean_Y0 = r(mean)
local tau_hat = `mean_Y1' - `mean_Y0'
frame create permutations
cwf permutations
set obs 20
gen permutation = _n
gen effect      = .
cwf default
gen Wperm = .
local t1 = 1
local t2 = 2
local t3 = 3
local j=1
while `t1'<=4 {
    while `t2'<=5 {
        while `t3'<= 6 {
            qui replace Wperm = 0
            qui replace Wperm = 1 in `t1'
            qui replace Wperm = 1 in `t2'
            qui replace Wperm = 1 in `t3'
            qui reg Y Wperm
            qui frame permutations: replace effect = _b[Wperm] in `j'
            local ++j
            local ++t3
        }
        local ++t2
        local t3=`t2'+1
    }
    local ++t1
    local t2=`t1'+1
    local t3=`t2'+1
}
cwf permutations
mkmat effect, matrix(E)
pvec ex2_3_effects perm E
count if effect >= effect[1]
local p1side = `r(N)' / 20
count if abs(effect) >= effect[1]
local p2side = `r(N)' / 20
pnum ex2_3_exact tau_hat `tau_hat' p_one_sided `p1side' p_two_sided `p2side'
cwf default

use "$cl/Banerjee_et_al_2021.dta", clear
regress asset_ind_tot_el1 treatment, robust
pex ex2_4_assets
local assetEffect = _b[treatment]
regress ind_fin_el1 treatment, robust
pex ex2_4_fin
local finEffect = _b[treatment]
set seed 121316
local Npermut = 10000
foreach v in asset_ind_tot_el1 ind_fin_el1 {
    local eff = cond("`v'"=="asset_ind_tot_el1", `assetEffect', `finEffect')
    local pval = 0
    forvalues i=1/`Npermut' {
        qui {
            gen epsilon = rnormal()
            sort epsilon
            generate Wperm = 1 in 1/525
            replace  Wperm = 0 in 526/991
            regress `v' Wperm
        }
        if abs(_b[Wperm])>abs(`eff') local ++pval
        drop epsilon Wperm
    }
    local id = cond("`v'"=="asset_ind_tot_el1", "ex2_4_ri_assets", "ex2_4_ri_fin")
    psc `id' `pval'/`Npermut'
}

use "$cl/Chong_et_al_2016.dta", clear
keep if wii_total != . & treat != .
reg wii_total treat
pex ex2_5_ols
reg wii_total treat, robust
pex ex2_5_robust
gen long row = _n
merge 1:1 _n using "$sim/ch02_chong_boot.dta", nogen
matrix taus = J(1000, 1, .)
forvalues i = 1/1000 {
    quietly reg wii_total treat [fw=w`i']
    matrix taus[`i',1] = _b[treat]
}
clear
svmat taus, names("taus")
qui sum taus1
local sd = r(sd)
local mean = r(mean)
_pctile taus1, percentiles(2.5 97.5)
pnum ex2_5_boot sd `sd' p2_5 r(r1) p97_5 r(r2) mean `mean'

parity_close
