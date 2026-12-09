* Henderson and Parmeter, Chapter 1 -- Stata reference run for ch01_introduction.py
* (needs `python anp_data.py` and `python ch01_introduction.py` first: the
* bandwidths and the bootstrap multipliers come from <cache>/derived)
clear all
do anp_setup.do
parity_open ch01

import delimited using "$der/ch01_bw.csv", clear asdouble
foreach v in h60 h05 h_ullah h_ag {
    local `v' = `v'[1]
}

* 1.1 CO2 emissions: Gaussian KDE at the sorted sample points
import delimited using "$csv/co2_emissions.csv", clear asdouble
foreach yr in 1960 2005 {
    preserve
    keep pcemission_`yr'
    sort pcemission_`yr'
    local h = cond(`yr' == 1960, `h60', `h05')
    kdensity pcemission_`yr', kernel(gaussian) bwidth(`h') at(pcemission_`yr') generate(f) nograph
    pvec sec1_1_co2_`yr' f
    restore
}

* 1.2 Ullah (1985): quadratic OLS and local constant at the rule of thumb
import delimited using "$csv/age_income.csv", clear asdouble
gen double agesq = age^2
regress log_income age agesq
pex sec1_2_ols
lpoly log_income age, degree(0) kernel(gaussian) bwidth(`h_ullah') at(age) generate(m) nograph
pvec sec1_2_lcls m

* 1.3 Anglin and Gencay (1996): local linear at the LSCV bandwidth, wild bootstrap
import delimited using "$der/ch01_wild.csv", clear asdouble
gen long id = _n
tempfile wild
save `wild'
import delimited using "$csv/anglin_gencay_1996.csv", clear asdouble
sort lot, stable
replace sell = ln(sell)
replace lot = ln(lot)
gen long id = _n
merge 1:1 id using `wild', nogenerate assert(match)
* the LSCV bandwidth of the local-linear fit (npregress's default stops early)
npregress kernel sell lot, estimator(linear) kernel(gaussian) noderivatives tolerance(1e-10) ltolerance(1e-12) iterate(200)
psc sec1_3_lscv_bw el(e(bwidth), 1, 1)
lpoly sell lot, degree(1) kernel(gaussian) bwidth(`h_ag') at(lot) generate(m) nograph
pvec sec1_3_llls m
gen double e = sell - m
* the bootstrap fits, one variable per draw, then their standard deviation by row
forvalues b = 1/399 {
    quietly gen double ystar = m + w`b' * e
    quietly lpoly ystar lot, degree(1) kernel(gaussian) bwidth(`h_ag') at(lot) generate(fb`b') nograph
    drop ystar
}
egen double bse = rowsd(fb1-fb399)
pvec sec1_3_boot_se bse

parity_close
