* Stock and Watson 4e, Chapter 10 -- traffic fatalities and beer taxes
* (ch10.do). gen creates float variables, as in the authors' program.
clear all
do sw_setup.do
parity_open ch10

use "$sw/fatality.dta", clear
forvalues y = 82/88 {
    gen y`y' = (year == 19`y')
}
gen da18 = (mlda < 19)
gen da19 = (mlda >= 19)*(mlda < 20)
gen da20 = (mlda >= 20)*(mlda < 21)
gen da21 = (mlda >= 21)
gen vfrall = 10000*mrall
gen incperc = perinc/1000
gen lincperc = ln(incperc)
gen vmilespd = vmiles/1000
gen jailcom = ((jaild+comserd) > 0)
gen mjailcom = (jaild == .)*(comserd == .)
mvdecode mjailcom, mv(1)
replace jailcom = jailcom + mjailcom
psum sec10_0_summ vfrall beertax

regress vfrall beertax if year == 1982, r
pex sec10_1_y1982
pnum sec10_1_y1982_fit r2a e(r2_a)
regress vfrall beertax if year == 1988, r
pex sec10_1_y1988
pnum sec10_1_y1988_fit r2a e(r2_a)

preserve
sort state year
foreach v in vfrall beertax {
    gen d`v' = `v' - `v'[_n-6]
}
keep if year == 1988
regress dvfrall dbeertax, r
pex sec10_2_diff
pnum sec10_2_diff_fit r2a e(r2_a)
restore

xtset state year
xtreg vfrall beertax, fe vce(cluster state)
pex sec10_3_fe
xtreg vfrall beertax y82 y83 y84 y85 y86 y87, fe vce(cluster state)
pex sec10_3_twoway

regress vfrall beertax, r
pex sec10_4_col1
pnum sec10_4_col1_fit r2a e(r2_a)
local c2 beertax
local c3 beertax y82 y83 y84 y85 y86 y87
local c4 beertax da18 da19 da20 jailcom vmilespd unrate lincperc y82 y83 y84 y85 y86 y87
local c5 beertax da18 da19 da20 jailcom vmilespd y82 y83 y84 y85 y86 y87
local c6 beertax mlda jailcom vmilespd unrate lincperc y82 y83 y84 y85 y86 y87
local c7 beertax da18 da19 da20 jailcom vmilespd unrate lincperc y82
forvalues k = 2/7 {
    preserve
    if `k' == 7 keep if year == 1988 | year == 1982
    xtreg vfrall `c`k'', fe vce(cluster state)
    pex sec10_4_col`k'
    if `k' == 7 {
        test y82
        pnum sec10_4_col`k'_years F r(F) p r(p) df r(df_r)
    }
    else if `k' > 2 {
        test y82 y83 y84 y85 y86 y87
        pnum sec10_4_col`k'_years F r(F) p r(p) df r(df_r)
    }
    if inlist(`k', 4, 5, 7) {
        test da18 da19 da20
        pnum sec10_4_col`k'_age F r(F) p r(p) df r(df_r)
    }
    if inlist(`k', 4, 6, 7) {
        test unrate lincperc
        pnum sec10_4_col`k'_econ F r(F) p r(p) df r(df_r)
    }
    quietly areg vfrall `c`k'', absorb(state)
    pnum sec10_4_col`k'_fit r2a e(r2_a)
    restore
}

parity_close
