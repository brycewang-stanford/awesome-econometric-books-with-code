* Doğan and Taşpınar, Chapter 23 -- experiments and quasi-experiments (ch23.do).
* Run ch23_experiments.py first: it writes the simulated RD data to $dg/sim/.
clear all
do dg_setup.do
parity_open ch23
set type double

* ---------------------------------------------------------------- Project STAR
* The CSV has an unnamed first column (row names) and "NA" for missing values.
import delimited using "$dg/STAR.csv", varnames(nonames) rowrange(2) stringcols(_all) clear
rename (v1-v48) (rowid gender ethnicity birth stark star1 star2 star3 readk read1 read2 read3 ///
    mathk math1 math2 math3 lunchk lunch1 lunch2 lunch3 schoolk school1 school2 school3 ///
    degreek degree1 degree2 degree3 ladderk ladder1 ladder2 ladder3 ///
    experiencek experience1 experience2 experience3 tethnicityk tethnicity1 tethnicity2 tethnicity3 ///
    systemk system1 system2 system3 schoolidk schoolid1 schoolid2 schoolid3)
foreach v of varlist _all {
    replace `v' = "" if `v' == "NA"
}
destring readk-math3 experiencek-experience3 systemk-schoolid3, replace

foreach g in k 1 2 3 {
    preserve
    keep if !missing(read`g', math`g', star`g', schoolid`g')
    gen score = read`g' + math`g'
    gen aide = star`g' == "regular+aide"
    gen small = star`g' == "small"
    regress score aide small, vce(cluster schoolid`g')
    local G = upper("`g'")
    pex sec23_1_grade`G'
    restore
}

gen black = ethnicity == "afam"
gen race = !inlist(ethnicity, "afam", "cauc")
gen boy = gender == "male"
keep if !missing(readk, mathk, stark, schoolidk, experiencek, lunchk)
gen score = readk + mathk
gen aide = stark == "regular+aide"
gen small = stark == "small"
gen lunchfree = lunchk == "free"
regress score aide small, vce(cluster schoolidk)
pex sec23_2_m1
regress score aide small experiencek, vce(cluster schoolidk)
pex sec23_2_m2
* StatsPAI lists the factor terms C(...) before the numeric regressors: same order here
regress score aide small i.schoolidk experiencek, vce(cluster schoolidk)
pex sec23_2_m3
regress score aide small i.schoolidk experiencek boy lunchfree black race, vce(cluster schoolidk)
pex sec23_2_m4

* ---------------------------------------------------------- Card and Krueger
use "$dg/CK1994.dta", clear
gen fte = empft + emppt/2 + nmgrs
drop if missing(fte)
bysort store: keep if _N == 2
local s1 nj
local s0 pa
forvalues s = 0/1 {
    summarize fte if state == `s' & time == 0, meanonly
    local `s`s''_before = r(mean)
    summarize fte if state == `s' & time == 1, meanonly
    local `s`s''_after = r(mean)
}
pnum sec23_3_means nj_before `nj_before' nj_after `nj_after' nj_diff `nj_after'-`nj_before' ///
    pa_before `pa_before' pa_after `pa_after' pa_diff `pa_after'-`pa_before' ///
    did (`nj_after'-`nj_before')-(`pa_after'-`pa_before')

gen D = state
gen Period = time
gen DP = D*Period
regress fte D Period DP, vce(cluster store)
pex sec23_4_pooled
reghdfe fte DP, absorb(store time) vce(cluster store)
pex sec23_4_twfe
preserve
sort store time
by store: gen DeltaY = fte - fte[_n-1]
keep if time == 1
regress DeltaY D, robust
pex sec23_4_fd
restore

* ------------------------------------------------- Di Tella and Schargrodsky
use "$dg/DS2004.dta", clear
rename sameblock D
gen Period = month > 7
psum sec23_5_summ thefts D Period
drop if month == 7
gen DP = D*Period
reghdfe thefts DP, absorb(block month) vce(cluster block)
pex sec23_6_twfe

gen lead4 = D == 1 & month == 4
gen lead3 = D == 1 & month == 5
gen lead2 = D == 1 & month == 6
gen lead0 = D == 1 & month == 8
gen lag1 = D == 1 & month == 9
gen lag2 = D == 1 & month == 10
gen lag3 = D == 1 & month == 11
gen lag4 = D == 1 & month == 12
reghdfe thefts lead4 lead3 lead0 lag1 lag2 lag3 lag4, absorb(block month) vce(cluster block)
pex sec23_7_event_fe
* The block dummies' standard errors are numerically zero (one dummy per cluster):
* only the leads, lags and month effects are compared.
regress thefts lead4 lead3 lead0 lag1 lag2 lag3 lag4 i.month i.block, vce(cluster block)
pex23 sec23_7_event_ols lead4 lead3 lead0 lag1 lag2 lag3 lag4 5.month 6.month 8.month 9.month 10.month 11.month 12.month

local out
foreach v in public gasstation bank {
    summarize `v' if D == 1
    local mt = r(mean)
    local vt = r(Var)
    summarize `v' if D == 0
    local mc = r(mean)
    local vc = r(Var)
    local out `out' mt_`v' `mt' mc_`v' `mc' vt_`v' `vt' vc_`v' `vc' nd_`v' (`mt'-`mc')/sqrt((`vt'+`vc')/2)
}
pnum sec23_8_balance `out'

* ------------------------------------------------------ RD, simulated design
import delimited using "$dg/sim/ch23_rd_sim.csv", asdouble clear
regress y w if w < 2
pex sec23_9_left
regress y w if w >= 2
pex sec23_9_right

* ------------------------------------------------------- Ludwig and Miller
use "$dg/LM2007.dta", clear
psum sec23_10_summ mort_age59_related_postHS povrate60
rdrobust mort_age59_related_postHS povrate60, c(59.1984)
prd23 sec23_11_rd

parity_close
