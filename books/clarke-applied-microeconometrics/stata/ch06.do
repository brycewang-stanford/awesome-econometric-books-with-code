* Clarke, Applied Microeconometrics, Chapter 6 -- regression discontinuity (ch06.do)
* The author's Stata code. Changes, all marked: the simulation errors are
* read from the draws ch06_regression_discontinuity.py writes (run it
* first); graphs are left out; curves are exported at every 10th of their
* 500 points for tools/compare.py.
clear all
set maxvar 12000
do cl_setup.do
parity_open ch06

capture program drop pcurves
program define pcurves
    * pcurves <id> <prefix> <var> [<var> ...]: every 10th of the first 500 values, row by row
    gettoken id 0 : 0
    gettoken prefix 0 : 0
    local k = 0
    forvalues i = 1(10)500 {
        foreach v of local 0 {
            local ++k
            file write pfile "`id',`prefix'`k'," %21.0g (`v'[`i']) ",0" _n
        }
    }
end

* -- simulated curve (book: set seed 121316 / gen eps = rnormal(0, 0.1))
use "$sim/ch06_eps.dta", clear
gen x = -3 + (_n - 1) * (6 / 499)
gen eps = eps0
gen y = sin(x) + eps

kdensity y, kernel(rectangle) gen(d_unif d_y_unif) n(500) nograph
kdensity y, kernel(triangle)  gen(d_tri d_y_tri)   n(500) nograph
kdensity y, kernel(gaussian)  gen(d_norm d_y_norm) n(500) nograph
kdensity y, kernel(epan)      gen(d_epan d_y_epan) n(500) nograph
pnum ex6_1_bw h r(bwidth)
pcurves ex6_1_kernels d d_y_unif d_y_tri d_y_norm d_y_epan
pcurves ex6_1_grid g d_unif
kdensity y, kernel(triangle) bwidth(0.1) gen(d_01 d_y_01) n(500) nograph
kdensity y, kernel(triangle) bwidth(0.2) gen(d_02 d_y_02) n(500) nograph
kdensity y, kernel(triangle) bwidth(0.4) gen(d_04 d_y_04) n(500) nograph
kdensity y, kernel(triangle) bwidth(0.8) gen(d_08 d_y_08) n(500) nograph
pcurves ex6_1_bandwidths d d_y_01 d_y_02 d_y_04 d_y_08

* Python order: (triangle, NW), (epan, NW), (triangle, LL), (epan, LL)
lpoly y x, kernel(triangle) gen(x_nw_t y_nw_t) nograph n(500)
local h1 = r(bwidth)
lpoly y x, kernel(epan) gen(x_nw_e y_nw_e) nograph n(500)
local h2 = r(bwidth)
lpoly y x, kernel(triangle) degree(1) gen(x_llr_t y_llr_t) nograph n(500)
local h3 = r(bwidth)
lpoly y x, kernel(epan) degree(1) gen(x_llr_e y_llr_e) nograph n(500)
local h4 = r(bwidth)
pcurves ex6_2_default m y_nw_t y_nw_e y_llr_t y_llr_e
pnum ex6_2_default_bw h1 `h1' h2 `h2' h3 `h3' h4 `h4'
* Python order: (0.25, NW), (0.5, NW), (0.25, LL), (0.5, LL)
lpoly y x, kernel(triangle) bwidth(0.25) gen(x_nw025 y_nw025) nograph n(500)
lpoly y x, kernel(triangle) bwidth(0.5) gen(x_nw05 y_nw05) nograph n(500)
lpoly y x, kernel(triangle) bwidth(0.25) degree(1) gen(x_ll025 y_ll025) nograph n(500)
lpoly y x, kernel(triangle) bwidth(0.5) degree(1) gen(x_ll05 y_ll05) nograph n(500)
pcurves ex6_2_bandwidths m y_nw025 y_nw05 y_ll025 y_ll05

* -- discontinuity (book: set seed 121316 again, so the same errors)
replace y = y + 1 if x > 0
lpoly y x if x<=0, kernel(triangle) gen(x_nw_l y_nw_l) nograph n(500)
lpoly y x if x > 0, kernel(triangle) gen(x_nw_r y_nw_r) nograph n(500)
lpoly y x if x <= 0, kernel(triangle) degree(1) gen(x_ll_l y_ll_l) nograph n(500)
lpoly y x if x > 0, kernel(triangle) degree(1) gen(x_ll_r y_ll_r) nograph n(500)
* Python order: (l, NW), (r, NW), (l, LL), (r, LL)
pcurves ex6_3_sides m y_nw_l y_nw_r y_ll_l y_ll_r
drop y_* x_*
local Nsim = 1000
local pars kernel(epan) bwidth(0.25)
forvalues i = 1/`Nsim' {
    quietly {
        drop eps y
        * book: gen eps = rnormal(0, 0.1)
        gen eps = e`i'
        gen y = sin(x) + (x > 0) + eps
        lpoly y x if x <= 0, `pars' gen(x_t y_nw_l_`i') nograph n(500)
        drop x_t
        lpoly y x if x > 0 , `pars' gen(x_t y_nw_r_`i') nograph n(500)
        drop x_t
        lpoly y x if x <= 0, `pars' degree(1) gen(x_t y_ll_l_`i') nograph n(500)
        if `i'<`Nsim' drop x_t
        else rename x_t x_fit_l
        lpoly y x if x > 0 , `pars' degree(1) gen(x_t y_ll_r_`i') nograph n(500)
        if `i'<`Nsim' drop x_t
        else rename x_t x_fit_r
    }
}
egen p2_5_nw_l  = rowpctile(y_nw_l_*), p(2.5)
egen p2_5_nw_r  = rowpctile(y_nw_r_*), p(2.5)
egen p97_5_nw_l = rowpctile(y_nw_l_*), p(97.5)
egen p97_5_nw_r = rowpctile(y_nw_r_*), p(97.5)
egen p2_5_ll_l  = rowpctile(y_ll_l_*), p(2.5)
egen p2_5_ll_r  = rowpctile(y_ll_r_*), p(2.5)
egen p97_5_ll_l = rowpctile(y_ll_l_*), p(97.5)
egen p97_5_ll_r = rowpctile(y_ll_r_*), p(97.5)
pcurves ex6_3_bands q p2_5_nw_l p2_5_nw_r p97_5_nw_l p97_5_nw_r p2_5_ll_l p2_5_ll_r p97_5_ll_l p97_5_ll_r

* -- Hansen (2015)
use "$cl/Hansen_2015.dta", clear
gen dui = (bac1 >= 0.08)
replace bac1 = bac1 - 0.08
rdrobust recidivism bac1, kernel(uniform)
prd ex6_4_rd_uniform
gen bacXabove = bac1*dui
reg recidivism dui bac1 bacXabove
pex ex6_4_ols_all
rdrobust recidivism bac1, kernel(uniform)
reg recidivism dui bac1 c.bac1#dui if bac1 > -e(h_l) & bac1 < e(h_r)
pex ex6_4_manual_uniform
rdrobust recidivism bac1
prd ex6_4_rd_triangular
gen K = e(h_l)-abs(bac1)
replace K = . if K<0
sort bac1
reg recidivism dui bac1 c.bac1#dui [pw=K]
pex ex6_4_manual_triangular
gen bac_sq = bac1*bac1
gen bac_sqXabove = bac_sq*dui
rdrobust recidivism bac1, p(2) kernel(uniform)
prd ex6_4_rd_quadratic
reg recidivism dui bac1 bacXabove bac_sq bac_sqXabove if bac1 > -e(h_l) & bac1 < e(h_r)
pex ex6_4_manual_quadratic

* -- Angrist and Lavy (1999)
use "$cl/Angrist_Lavy_1999.dta", clear
rdrobust classize c_size, c(40)
prd ex6_5_first_stage
local coef_first_stage = e(tau_cl)
local bandwidth_fs = e(h_l)
rdrobust avgverb c_size, c(40) h(`bandwidth_fs')
prd ex6_5_reduced_form
local coef_reduced_form = e(tau_cl)
rdrobust avgverb c_size, c(40) fuzzy(classize) h(`bandwidth_fs')
prd ex6_5_fuzzy
pnum ex6_5_ratio ratio `coef_reduced_form'/`coef_first_stage'
rdrobust avgverb c_size, c(40) fuzzy(classize)
prd ex6_5_fuzzy_opt
local fuzzy_bandwidth = e(h_l)
rdrobust avgverb c_size, c(40) h(`fuzzy_bandwidth')
local RF = e(tau_cl)
rdrobust classize c_size, c(40) h(`fuzzy_bandwidth')
local FS = e(tau_cl)
pnum ex6_5_ratio_opt rf `RF' fs `FS' ratio `RF'/`FS'

* -- Holden (2016)
use "$cl/Holden_2016.dta", clear
keep if stype == "E"
gen norm = api_rank - 643
egen z_mathscore = std(mathscore)
egen z_readscore = std(readingscore)
egen average_score = rowmean(z_mathscore z_readscore)
rddensity norm if year>2004
prdens ex6_6_density
preserve
keep if year>2004
rddensity norm, bino_w(2)
restore
rdrobust average_score norm if year>2004, scalepar(-10)
prd ex6_6_outcome
local covars average_score total pct_hi pct_wh pct_other fte_t fte_a fte_p classsize
matrix M = J(1, 9, .)
local i = 1
foreach covar of local covars {
    qui sum `covar' if year<2004
    matrix M[1, `i'] = r(mean)
    qui rdrobust `covar' norm if year<2004, scalepar(-1)
    prd ex6_7_balance_`covar'
    local ++i
}
pvec ex6_7_means mean M
foreach r of numlist 0(1)6 {
    qui rdrobust average_score norm if year>2004&abs(norm)>`r', scalepar(-1)
    prd ex6_8_donut_`r'
}

parity_close
