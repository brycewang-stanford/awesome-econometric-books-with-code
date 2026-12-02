* 陈强《计量经济学及Stata应用》2e, Chapter 2 -- Getting started with Stata
* (Chapter_02.do): summarize, tabulate, pwcorr and generate on grilic_small.dta.
* The do-file has no section numbers, so the ids number its commands in order.
* Dropped: describe, list, sort/gsort (with list), histogram, scatter, help,
* display of log(2) and 2^0.5 (a calculator), log, sysdir.
clear all
do cq_setup.do
parity_open ch02

use "$cq/grilic_small.dta", clear
summarize s
pnum ex2_1_sum_s N r(N) mean r(mean) sd r(sd) min r(min) max r(max)
sum
foreach v of varlist s expr lnw {
    quietly summarize `v'
    pnum ex2_2_sum N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
tabulate s, matcell(f) matrow(v)
forvalues j = 1/`=rowsof(f)' {
    pnum ex2_3_tab_s f`=v[`j',1]' f[`j',1]
}
pnum ex2_3_tab_s N r(N)
pwcorr lnw s expr, sig star(.05)
matrix C = r(C)
matrix P = r(sig)
local vars lnw s expr
forvalues i = 2/3 {
    forvalues j = 1/`=`i'-1' {
        local a : word `i' of `vars'
        local b : word `j' of `vars'
        pnum ex2_4_pwcorr r_`a'_`b' C[`i',`j'] p_`a'_`b' P[`i',`j']
    }
}

generate lns=log(s)
gen s2=s^2
gen exprs=s*expr
gen w=exp(lnw)
gen colleg=(s>=16)
rename colleg college
summarize college
pnum ex2_5_college mean16 r(mean)
replace college=(s>=15)
foreach v of varlist lns s2 exprs w college {
    quietly summarize `v'
    pnum ex2_5_gen mean_`v' r(mean) sd_`v' r(sd)
}

parity_close
