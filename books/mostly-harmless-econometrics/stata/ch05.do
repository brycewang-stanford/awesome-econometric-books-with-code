* Angrist and Pischke, Mostly Harmless Econometrics (2009), Chapter 5 --
* Stata reference run. Card and Krueger (1994) for Table 5.2.1; Card (1992)
* for Table 5.2.2 (xstate.sas, Myth and Measurement Table 4.4); Pischke
* (2007) for Figure 5.2.3 (graderep.do, with its Stata 5 `for` and `reshape`
* syntax written in current Stata); Autor (2003) for Figure 5.2.4 (Autor's
* JOLEcluster-runs_table7.do). Run `python mhe_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mhe" == "" {
    local cache : env MHE_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mhe-data"
    global mhe "`cache'"
}
parity_open ch05

* Table 5.2.1  Average employment per store before and after the New Jersey
*              minimum wage increase (full-time equivalents)
infile SHEET CHAIN CO_OWNED STATE SOUTHJ CENTRALJ NORTHJ PA1 PA2      ///
       SHORE NCALLS EMPFT EMPPT NMGRS WAGE_ST INCTIME FIRSTINC BONUS  ///
       PCTAFF MEALS OPEN HRSOPEN PSODA PFRY PENTREE NREGS NREGS11     ///
       TYPE2 STATUS2 DATE2 NCALLS2 EMPFT2 EMPPT2 NMGRS2 WAGE_ST2      ///
       INCTIME2 FIRSTIN2 SPECIAL2 MEALS2 OPEN2R HRSOPEN2 PSODA2 PFRY2 ///
       PENTREE2 NREGS2 NREGS112 using "$mhe/public.dat", clear
gen double FTE  = EMPFT  + 0.5 * EMPPT  + NMGRS
gen double FTE2 = EMPFT2 + 0.5 * EMPPT2 + NMGRS2
tabstat FTE FTE2, by(STATE) stat(mean semean n)
foreach v in FTE FTE2 {
    forvalues s = 0/1 {
        sum `v' if STATE == `s'
        psc ex5_2_1_`v'_s`s'_mean r(mean)
        psc ex5_2_1_`v'_s`s'_se r(sd)/sqrt(r(N))
        psc ex5_2_1_`v'_s`s'_n r(N)
    }
    * NJ minus PA, unequal variances
    ttest `v', by(STATE) unequal
    psc ex5_2_1_`v'_diff r(mu_2) - r(mu_1)
    psc ex5_2_1_`v'_diff_se r(se)
}
* changes within state and the difference-in-differences, from the stacked
* store-level data with standard errors clustered by store (SHEET numbers
* repeat in the file, so stores are numbered by row)
gen store = _n
keep store STATE FTE FTE2
rename (FTE FTE2) (FTE1 FTE2)
reshape long FTE, i(store) j(wave)
gen byte after = wave == 2
gen byte nj_after = STATE * after
forvalues s = 0/1 {
    reg FTE after if STATE == `s', cluster(store)
    pex ex5_2_1_change_s`s'
}
reg FTE STATE after nj_after, cluster(store)
pex ex5_2_1_dd

* Table 5.2.2  Regression-DD estimates of minimum wage effects on teens,
*              1989 to 1992 (state data, weighted by the 1989 sample size)
import delimited using "$mhe/tn8992.csv", clear asdouble
gen double dtemp2 = temp92 - temp89
gen double demp2  = emp92 - emp89
gen double dwage2 = lwage92 - lwage89
gen double dwmen  = lwmen92 - lwmen89
reg dwage2 affect2 [aw=n_89]
pex ex5_2_2_c1
reg dwage2 affect2 demp2 [aw=n_89]
pex ex5_2_2_c2
reg dwage2 affect2 demp2 dwmen [aw=n_89]
pex ex5_2_2_c3
reg dtemp2 affect2 [aw=n_89]
pex ex5_2_2_c4
reg dtemp2 affect2 demp2 [aw=n_89]
pex ex5_2_2_c5
reg dtemp2 affect2 demp2 dwmen [aw=n_89]
pex ex5_2_2_c6

* Figure 5.2.3  Grade repetition in West Germany around the short school
*               years of 1966-67 (graderep.do)
use "$mhe/graderep", clear
foreach v of varlist stud* repeat* {
    replace `v' = . if `v' == 0
}
forvalues g = 1/4 {
    gen rq`g' = repeat`g'/stud`g'
}
replace rq4 = . if bula=="saar" & year==1961
tempfile temp
save `temp'

drop if bula=="ns"
gen treat = 1                                    // short school year states
replace treat = 2 if bula=="bay"                 // Bavaria, no transition
replace treat = 3 if bula=="ber" | bula=="hh"    // Berlin, Hamburg: no short years
collapse (sum) repeat1-repeat4 stud1-stud4, by(year treat)
foreach v of varlist repeat* {
    replace `v' = . if year >= 1962 & year <= 1964
}
forvalues g = 1/4 {
    gen rq`g' = repeat`g'/stud`g'
}
forvalues i = 1/`=_N' {
    local y = year[`i']
    local t = treat[`i']
    forvalues g = 1/4 {
        if !missing(rq`g'[`i']) psc ex5_2_3_rate_t`t'_g`g'_`y' rq`g'[`i']
    }
}

* regressions of the repetition rate on the short-school-year indicator
use `temp', clear
drop if year >= 1962 & year <= 1964
keep bula year rq* stud*
reshape long rq stud, i(bula year) j(grade)
gen ksj = 0
replace ksj = 1 if year == 1966
replace ksj = 1 if year == 1967 & grade >= 2
replace ksj = 1 if year == 1968 & grade >= 3
replace ksj = 1 if year == 1969 & grade == 4
replace ksj = 0 if bula=="bay" | bula=="ber" | bula=="hh"
gen ksj2 = ksj
replace ksj2 = 0 if bula=="ns"
gen ns = bula=="ns"
encode bula, gen(land)

sum rq [aw=stud]
psc ex5_2_3_mean_rq r(mean)
local r = 0
foreach spec in "i.land i.grade i.year" "i.land##i.grade i.year" ///
                "i.land##i.grade i.land##i.year i.grade##i.year" {
    local ++r
    foreach k in ksj ksj2 {
        reg rq `k' `spec' [aw=stud]
        psc ex5_2_3_r`r'_`k'_b _b[`k']
        psc ex5_2_3_r`r'_`k'_se _se[`k']
    }
    reg rq ksj `spec' if ns==0 [aw=stud]
    psc ex5_2_3_r`r'_nons_b _b[ksj]
    psc ex5_2_3_r`r'_nons_se _se[ksj]
}
* grades 2-4 only
foreach k in ksj ksj2 {
    reg rq `k' i.land##i.grade i.year if grade >= 2 [aw=stud]
    psc ex5_2_3_g24_`k'_b _b[`k']
    psc ex5_2_3_g24_`k'_se _se[`k']
}
* standard errors clustered by state
foreach k in ksj ksj2 {
    reg rq `k' i.land i.grade i.year [aw=stud], cluster(land)
    psc ex5_2_3_cl_`k'_b _b[`k']
    psc ex5_2_3_cl_`k'_se _se[`k']
}

* Figure 5.2.4  Estimated impact of implied-contract exceptions to the
*               employment-at-will doctrine on the use of temporary workers
*               (Autor 2003, Table 7: leads and lags, with and without state
*               trends; standard errors clustered by state)
use "$mhe/autor-jole-2003", clear
gen lnemp = ln(annemp)
gen t = year - 78
drop if state == 98
keep if year >= 79 & year <= 95
local leads "admico_2 admico_1 admico0 admico1 admico2 admico3 mico4"
local others "admppa_2 admppa_1 admppa0 admppa1 admppa2 admppa3 mppa4 admgfa_2 admgfa_1 admgfa0 admgfa1 admgfa2 admgfa3 mgfa4"
reg lnths lnemp `leads' `others' i.year i.state, cluster(state)
foreach v in lnemp `leads' {
    psc ex5_2_4_nt_`v'_b _b[`v']
    psc ex5_2_4_nt_`v'_se _se[`v']
}
reg lnths lnemp `leads' `others' i.year i.state i.state#c.t, cluster(state)
foreach v in lnemp `leads' {
    psc ex5_2_4_tr_`v'_b _b[`v']
    psc ex5_2_4_tr_`v'_se _se[`v']
}
psc ex5_2_4_tr_n e(N)

parity_close
