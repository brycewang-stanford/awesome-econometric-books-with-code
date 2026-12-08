* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 10 (ch10.do).
clear all
do hrpa_setup.do
parity_open ch10

import delimited using "$csv/job_retention.csv", clear asdouble case(preserve)
gen sentiment_category = cond(sentiment >= 7, "High", "NotHigh")
stset month, failure(left)

foreach pair in "ex10_1 gender" "ex10_2 sentiment_category" {
    tokenize `pair'
    sts generate s = s se = se(s), by(`2')
    preserve
    collapse (min) s se, by(`2' month)
    local list
    forvalues i = 1/`=_N' {
        local list `list' `=`2'[`i']'_`=month[`i']' s[`i'] se[`i']
    }
    pnse `1' `list'
    restore
    drop s se
}

encode gender, gen(g)
encode field, gen(f)
encode level, gen(l)
stcox i.g i.f i.l sentiment, efron nohr
pex ex10_3
estat phtest, km detail
matrix P = r(phtest)
local list
local j = 0
forvalues i = 1/`=rowsof(P)' {
    if !missing(P[`i',2]) {
        local ++j
        local list `list' t`j' P[`i',2]
    }
}
pnum ex10_4 `list' all r(chi2)

parity_close
