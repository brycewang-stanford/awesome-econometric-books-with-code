* Thompson, Bayesian Analysis with Stata, Chapter 11 (ch11.do).
clear all
do bas_setup.do
parity_open ch11

use "$bas/larynx.dta", clear
keep if centre == "Poland" & gender == "male"
foreach v in a p c {
    local pre = upper("`v'")
    levelsof `v', local(lev)
    local first : word 1 of `lev'
    local `pre'list ""
    foreach k of local lev {
        if `k' == `first' continue
        gen `pre'`k' = `v' == `k'
        local `pre'list "``pre'list' `pre'`k'"
    }
}
poisson cases `Alist' `Plist', exposure(pyrs)
pex sec11_1_ap
poisson cases `Alist' `Clist', exposure(pyrs)
pex sec11_1_ac

parity_close
