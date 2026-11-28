* Angrist and Pischke, Mastering 'Metrics (2014), Chapter 5 -- Stata reference run.
* The book's code (master_banks.do, analysis.do) plus the export lines;
* graphs and outreg2 output are replaced by psc. The DD regressions carry state
* and year dummies (and state trends), so the coefficients the book reports
* (legal, beer tax) are exported one by one. Run `python mm_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mm" == "" {
    local cache : env MM_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mastering-metrics-data"
    global mm "`cache'"
}
parity_open ch05

* ---------------------------------------------------------------------------
* Figures 5.1-5.3  Bank failures in Mississippi's 6th and 8th Federal Reserve
*                  districts (Richardson and Troost 2009; master_banks.do)
* ---------------------------------------------------------------------------
insheet using "$mm/banks.csv", clear
keep if month == 7 & day == 1
sort year
gen diff = bib8 - bib6
gen bibc = bib6*(year==1929) + (bib8 - diff[2])*(year>=1930)
forvalues y = 1929/1934 {
    foreach v in bib6 bib8 bibc {
        qui sum `v' if year == `y'
        psc ex5_1_`v'_`y' r(mean)
    }
}
* the DD estimate of the effect of the Atlanta Fed's lending on banks in business in 1931
qui sum bib6 if year == 1931
local b6_31 = r(mean)
qui sum bibc if year == 1931
psc ex5_1_dd_1931 `b6_31' - r(mean)

* ---------------------------------------------------------------------------
* Table 5.2  Regression DD estimates of MLDA-induced deaths among 18-20
*            year olds, 1970-1983 (analysis.do)
* ---------------------------------------------------------------------------
use "$mm/deaths.dta", clear
* death cause: 1=all, 2=MVA, 3=suicide, 6=internal
foreach i in 1 2 3 6 {
    qui xi: reg mrate legal i.state i.year if year <= 1983 & agegr == 2 & dtype == `i', cluster(state)
    psc ex5_2_d`i'_1 _b[legal]
    psc ex5_2_d`i'_1_se _se[legal]
    psc ex5_2_d`i'_1_n e(N)
    qui xi: reg mrate legal i.state*year i.year if year <= 1983 & agegr == 2 & dtype == `i', cluster(state)
    psc ex5_2_d`i'_2 _b[legal]
    psc ex5_2_d`i'_2_se _se[legal]
    qui xi: reg mrate legal i.state i.year if year <= 1983 & agegr == 2 & dtype == `i' [aw=pop], cluster(state)
    psc ex5_2_d`i'_3 _b[legal]
    psc ex5_2_d`i'_3_se _se[legal]
    qui xi: reg mrate legal i.state*year i.year if year <= 1983 & agegr == 2 & dtype == `i' [aw=pop], cluster(state)
    psc ex5_2_d`i'_4 _b[legal]
    psc ex5_2_d`i'_4_se _se[legal]
}

* ---------------------------------------------------------------------------
* Table 5.3  Regression DD estimates controlling for beer taxes (analysis.do)
* The book's code writes -beertax-; the variable is beertaxa, which Stata
* finds because it accepts unambiguous abbreviations.
* ---------------------------------------------------------------------------
foreach i in 1 2 3 6 {
    qui xi: reg mrate legal beertax i.state i.year if year <= 1983 & agegr == 2 & dtype == `i', cluster(state)
    psc ex5_3_d`i'_1 _b[legal]
    psc ex5_3_d`i'_1_se _se[legal]
    psc ex5_3_d`i'_1_tax _b[beertaxa]
    psc ex5_3_d`i'_1_tax_se _se[beertaxa]
    qui xi: reg mrate legal beertax i.state*year i.year if year <= 1983 & agegr == 2 & dtype == `i', cluster(state)
    psc ex5_3_d`i'_2 _b[legal]
    psc ex5_3_d`i'_2_se _se[legal]
    psc ex5_3_d`i'_2_tax _b[beertaxa]
    psc ex5_3_d`i'_2_tax_se _se[beertaxa]
}

parity_close
