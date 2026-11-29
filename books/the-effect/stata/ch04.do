* The Effect (2e), Chapter 4: describing relationships -- Stata reference run
* of the chapter's code (graphs left out).
clear all
do effect_setup.do
parity_open ch04

use "$fx/Mroz.dta", clear
keep if lfp == 1
generate earn = exp(lwg)
drop if inc < 0
psum ex4_1_summ inc lwg earn
table wc, stat(mean earn)
foreach w in 0 1 {
    summarize earn if wc == `w'
    psc ex4_2_wc`w' r(mean)
}
egen inc_cut = cut(inc), group(10) label
forvalues g = 0/9 {
    summarize earn if inc_cut == `g'
    psc ex4_3_bin`g' r(mean)
}
generate loginc = log(inc)
regress lwg loginc
pex ex4_4_reg
regress lwg loginc wc k5
pex ex4_5_reg_controls
parity_close
