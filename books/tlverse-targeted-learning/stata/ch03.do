* Targeted Learning in R (tlverse handbook), Chapter 3: the WASH Benefits data.
do tl_setup.do
parity_open ch03
import delimited using "$tl/washb.csv", clear asdouble varnames(1) bindquote(strict)

* 3.1 skim(): numeric columns
foreach v of varlist _all {
    capture confirm numeric variable `v'
    if _rc continue
    quietly summarize `v', detail
    local n = r(N)
    local m = r(mean)
    local s = r(sd)
    local lo = r(min)
    local q1 = r(p25)
    local q2 = r(p50)
    local q3 = r(p75)
    local hi = r(max)
    quietly count if missing(`v')
    pnum ex3_1 `v'_n `n' `v'_mean `m' `v'_sd `s' `v'_min `lo' `v'_p25 `q1' `v'_p50 `q2' `v'_p75 `q3' `v'_max `hi' `v'_miss r(N)
}

* 3.2 factors: number of levels and counts in sorted order
foreach v in tr fracode sex momedu hfiacat {
    quietly levelsof `v', local(lv)
    local k : word count `lv'
    pnum ex3_2 `v'_nlev `k'
    local j = 0
    foreach l of local lv {
        local ++j
        quietly count if `v' == `"`l'"'
        pnum ex3_2 `v'_`j' r(N)
    }
}
parity_close
