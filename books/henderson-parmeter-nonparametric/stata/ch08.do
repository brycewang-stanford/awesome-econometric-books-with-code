* Henderson and Parmeter, Chapter 8 -- Stata reference run for ch08_mixed_regression.py
* (the bootstrap multipliers come from <cache>/derived/ch08_wild.csv)
clear all
do anp_setup.do
parity_open ch08
set maxvar 10000

import delimited using "$der/ch08_wild.csv", clear asdouble
gen long id = _n
tempfile wild
save `wild'

hpdata
foreach v in y k h {
    bymean `v'
}
gen double k2 = k^2
gen double h2 = h^2
gen double kh = k*h
forvalues r = 2/7 {
    gen double dr`r' = region == `r'
}
forvalues j = 2/12 {
    gen double dy`j' = year == 1950 + 5*(`j' - 1)
}
gen long id = _n
merge 1:1 id using `wild', nogenerate assert(match)

local rhs k h k2 h2 kh dr2-dr7 dy2-dy12
regress y `rhs'
pex ex8_1_gq
predict double fit
gen double e = y - fit
gen double sk = (_b[k] + 2*_b[k2]*k + _b[kh]*h)*(k/fit)
gen double sh = (_b[h] + 2*_b[h2]*h + _b[kh]*k)*(h/fit)
gen double srts = sk + sh
local args
foreach s in sk sh srts {
    local nm = cond("`s'" == "sk", "k", cond("`s'" == "sh", "h", "rts"))
    quietly summarize `s'
    local args `args' `nm'_mean `r(mean)'
    foreach p in 25 50 75 {
        pq7 `s', p(`=`p'/100')
        local q = cond(`p' == 25, "q1", cond(`p' == 50, "q2", "q3"))
        local args `args' `nm'_`q' `r(q)'
    }
}
pnum ex8_1_gq_shares `args'

forvalues b = 1/399 {
    quietly {
        gen double ystar = fit + w`b'*e
        regress ystar `rhs'
        predict double fb
        gen double bk`b' = (_b[k] + 2*_b[k2]*k + _b[kh]*h)*(k/fb)
        gen double bh`b' = (_b[h] + 2*_b[h2]*h + _b[kh]*k)*(h/fb)
        gen double br`b' = bk`b' + bh`b'
        drop fb ystar
    }
}
foreach s in k h r {
    egen double se = rowsd(b`s'*)
    local nm = cond("`s'" == "r", "rts", "`s'")
    pvec ex8_1_gq_se_`nm' se
    drop se
}

parity_close
