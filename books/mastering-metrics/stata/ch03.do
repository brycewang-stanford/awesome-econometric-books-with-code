* Angrist and Pischke, Mastering 'Metrics (2014), Chapter 3 -- Stata reference run.
* The book's code (MDVE_Table33.do) plus the export lines; estpost/mat2txt
* output is replaced by counts exported with psc. Run `python mm_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mm" == "" {
    local cache : env MM_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mastering-metrics-data"
    global mm "`cache'"
}
parity_open ch03

* Table 3.3  Assigned and delivered treatments in the Minneapolis Domestic
*            Violence Experiment (MDVE_Table33.do)
use "$mm/mdve.dta", clear
gen d_other=(T_FINAL == 4)
keep if d_other == 0
psc ex3_3_n _N
* rows: assigned (T_RANDOM 1 arrest, 2 advise, 3 separate);
* columns: delivered (T_FINAL 1 arrest, 2 advise, 3 separate)
forvalues a = 1/3 {
    count if T_RANDOM == `a'
    local na = r(N)
    psc ex3_3_n_assigned`a' `na'
    forvalues d = 1/3 {
        count if T_RANDOM == `a' & T_FINAL == `d'
        psc ex3_3_n_`a'_`d' r(N)
        psc ex3_3_pct_`a'_`d' 100*r(N)/`na'
    }
}
forvalues d = 1/3 {
    count if T_FINAL == `d'
    psc ex3_3_n_delivered`d' r(N)
}

* The first stage of the IV analysis in the text: assignment to a
* "coddling" treatment (advise or separate) and its delivery.
gen z_coddled = (T_RANDOM != 1)
gen d_coddled = (T_FINAL != 1)
reg d_coddled z_coddled, robust
pex ex3_3_first

parity_close
