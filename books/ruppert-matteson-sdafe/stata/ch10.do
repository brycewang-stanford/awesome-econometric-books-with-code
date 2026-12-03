* Ruppert & Matteson, SDAFE 2e, Chapter 10 (ch10.do).
clear all
do sd_setup.do
parity_open ch10

capture program drop pinfl
program define pinfl
    * pinfl <id>: largest leverage, |rstudent| and Cook's D after regress, with their rows
    args id
    tempvar h r c n
    quietly predict double `h' if e(sample), leverage
    quietly predict double `r' if e(sample), rstudent
    quietly replace `r' = abs(`r')
    quietly predict double `c' if e(sample), cooksd
    quietly gen long `n' = sum(e(sample))
    local out
    foreach k in h r c {
        quietly summarize ``k''
        scalar mx = r(max)
        quietly summarize `n' if ``k'' == scalar(mx)
        local nm = cond("`k'"=="h","lev",cond("`k'"=="r","rstu","cook"))
        local out `out' max_`nm' `=scalar(mx)' at_`nm' `=r(min)'
    }
    pnum `id' `out'
end

import delimited using "$csv/WeekInt.csv", clear asdouble case(preserve)
foreach v in cm10 aaa cm30 ff {
    gen double `v'_dif = `v' - `v'[_n-1]
}
drop in 1
quietly regress aaa_dif cm10_dif cm30_dif
pex ex10_1_aaa
pinfl ex10_1_infl

import delimited using "$csv/CPS1988.csv", clear asdouble case(preserve)
gen double afam = ethnicity == "afam"
gen double lwage = ln(wage)
gen double exper2 = experience^2
quietly regress wage education experience afam
pex ex10_2_cps
pinfl ex10_2_infl
quietly regress lwage education experience exper2 afam
pex ex10_3_cpslog
pinfl ex10_3_infl

parity_close
