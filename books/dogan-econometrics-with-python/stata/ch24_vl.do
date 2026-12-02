* Dogan and Taspinar, Chapter 24 -- the very large case (ch24_vl.do).
* Run after ch24.do: appends to ../parity/stata_results/ch24.csv. Kept apart
* because it takes about an hour (Stata's pca with 2059 variables and the
* lasso of every training fold).
clear
do dg_setup.do
capture file close pfile
file open pfile using "../parity/stata_results/ch24.csv", write append

use "$dg/ca_school_testscore_insample.dta", clear
append using "$dg/ca_school_testscore_outofsample.dta"
gen byte insample = _n <= 1966
* np.array_split(1966, 10): six folds of 197, then four of 196
gen byte fold = cond(_n <= 6*197, ceil(_n/197), 6 + ceil((_n - 6*197)/196)) if insample
summarize testscore if insample
scalar ybar = r(mean)
gen double testscore_dm = testscore - ybar

do ch24_programs.do

matrix RG = J(1, 16, .)
forvalues j = 1/16 {
    matrix RG[1, `j'] = 10^(3 + 0.75*(`j' - 1)/15)
}

* ========================== the very large case ===============================
local vl str_s te_avgyr_s exp_1000_1999_d med_income_z frpm_frac_s ///
    ell_frac_s freem_frac_s enrollment_s fep_frac_s edi_s ///
    re_aian_frac_s re_asian_frac_s re_baa_frac_s re_fil_frac_s ///
    re_hl_frac_s re_hpi_frac_s re_tom_frac_s re_nr_frac_s ///
    te_fte_s te_1yr_frac_s te_2yr_frac_s te_tot_fte_rat_s ///
    exp_2000_2999_d exp_3000_3999_d exp_4000_4999_d exp_5000_5999_d ///
    exp_6000_6999_d exp_7000_7999_d exp_8000_8999_d expoc_1000_1999_d ///
    expoc_2000_2999_d expoc_3000_3999_d expoc_4000_4999_d ///
    expoc_5000_5999_d revoc_8010_8099_d revoc_8100_8299_d ///
    revoc_8300_8599_d revoc_8600_8799_d age_frac_5_17_z ///
    age_frac_18_24_z age_frac_25_34_z age_frac_35_44_z ///
    age_frac_45_54_z age_frac_55_64_z age_frac_65_74_z ///
    age_frac_75_older_z pop_1_older_z sex_frac_male_z ///
    ms_frac_now_married_z ms_frac_now_divorced_z ///
    ms_frac_now_widowed_z ed_frac_hs_z ed_frac_sc_z ///
    ed_frac_ba_z ed_frac_grd_z hs_frac_own_z ///
    moved_frac_samecounty_z moved_frac_difcounty_z ///
    moved_frac_difstate_z moved_frac_abroad_z
local binary charter_s yrcal_s unified_d la_unified_d sd_unified_d
local school str_s te_avgyr_s exp_1000_1999_d frpm_frac_s ell_frac_s ///
    freem_frac_s enrollment_s fep_frac_s edi_s ///
    re_aian_frac_s re_asian_frac_s re_baa_frac_s re_fil_frac_s ///
    re_hl_frac_s re_hpi_frac_s re_tom_frac_s re_nr_frac_s ///
    te_fte_s te_1yr_frac_s te_2yr_frac_s te_tot_fte_rat_s
local K : word count `vl'
local XV
forvalues i = 1/`K' {
    zin V_x_`i' = `: word `i' of `vl''
    local XV `XV' V_x_`i'
}
forvalues i = 1/`K' {
    forvalues j = `i'/`K' {
        if !(`i' == 1 & `j' == 19) {
            zin V_xx_`i'_`j' = `: word `i' of `vl''*`: word `j' of `vl''
            local XV `XV' V_xx_`i'_`j'
        }
    }
}
forvalues i = 1/`K' {
    zin V_xxx_`i' = `: word `i' of `vl''^3
    local XV `XV' V_xxx_`i'
}
forvalues i = 1/5 {
    zin V_bx_`i' = `: word `i' of `binary''
    local XV `XV' V_bx_`i'
}
forvalues i = 1/5 {
    forvalues j = 1/21 {
        zin V_bxy_`i'_`j' = `: word `i' of `binary''*`: word `j' of `school''
        local XV `XV' V_bxy_`i'_`j'
    }
}
display "`: word count `XV'' predictors"

cv_pcr `XV', pmax(70)
matrix M = r(mspe)
ppath sec24_6_vlarge_pcr_cv p M
argmin M
local p = r(j)
scalar cvp = sqrt(M[1, `p'])
fit_pcr `XV', p(`p')
pnum sec24_6_vlarge_pcr p `p' rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvp
fit_pcr `XV', p(54)
pnum sec24_6_vlarge_pcr54 rmspe_in r(in) rmspe_oos r(oos)
quietly pca `XV' if insample, components(20)
matrix Ev = e(Ev)
forvalues j = 1/20 {
    pnum sec24_6_vlarge_scree pc`j' Ev[1,`j']/`: word count `XV''
}

cv_ridge `XV', grid(RG)
matrix M = r(mspe)
ppath sec24_7_vlarge_ridge_cv a M
argmin M
local j = r(j)
scalar cvr = sqrt(M[1, `j'])
scalar pen = RG[1, `j']
fit_ridge `XV', penalty(`=pen')
pnum sec24_7_vlarge_ridge penalty pen rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvr

* The full 75-point path takes hours in Stata with 2059 predictors (the
* smallest penalties converge slowly), so cross-validation is checked on
* grid points 50-62, around the minimum (point 57 in sp.shrinkage's search
* over all 75 points).
lasso_grid `XV'
matrix LW = LG[1, 50..62]
cv_pen `XV', grid(LW)
matrix M = r(mspe)
ppath sec24_8_vlarge_lasso_cv l M 49
argmin M
local j = r(j)
scalar cvl = sqrt(M[1, `j'])
scalar pen = LW[1, `j']
fit_pen `XV', penalty(`=pen')
pnum sec24_8_vlarge_lasso penalty pen nonzero r(nonzero) rmspe_in r(in) rmspe_oos r(oos) rmspe_cv cvl

parity_close
