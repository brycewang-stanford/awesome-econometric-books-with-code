* Facure, Causal Inference in Python, Chapter 2 -- Randomized Experiments
* and Stats Review (ch02.do).
clear all
do cip_setup.do
parity_open ch02

cipcsv cross_sell_email.csv
local out
foreach g in long no_email short {
    foreach c in gender age conversion {
        quietly summarize `c' if cross_sell_email == "`g'"
        local out `out' `c'_`g' `r(mean)'
        local mu_`c'_`g' = r(mean)
        local v_`c'_`g' = r(Var)
    }
}
pnum ex2_1 `out'
local out
foreach g in long short {
    foreach c in gender age {
        local out `out' `c'_`g' (`mu_`c'_`g''-`mu_`c'_no_email')/sqrt((`v_`c'_`g''+`v_`c'_no_email')/2)
    }
}
pnum ex2_2 `out'

local m
local s
foreach g in short long no_email {
    quietly ttest conversion == 0 if cross_sell_email == "`g'"
    local m `m' mean_`g' `r(mu_1)'
    local s `s' se_`g' `r(se)'
    local mean_`g' = r(mu_1)
    local se_`g' = r(se)
}
pnum ex2_3 `m' `s'
local z = abs(invnormal((1-.99)/2))
local lo
local hi
foreach g in short long no_email {
    local lo `lo' lo95_`g' `mean_`g''-2*`se_`g''
    local hi `hi' hi95_`g' `mean_`g''+2*`se_`g''
}
pnum ex2_4 `lo' `hi' lo99_short `mean_short'-`z'*`se_short' hi99_short `mean_short'+`z'*`se_short' z99 `z'

ttest conversion if cross_sell_email != "long", by(cross_sell_email) unequal
* by() orders the groups alphabetically: mu_1 is no_email, mu_2 short
local d = r(mu_2) - r(mu_1)
local se = r(se)
local t = `d'/`se'
pnum ex2_5 diff `d' se `se' lo95 `d'-1.96*`se' hi95 `d'+1.96*`se' lo95_shifted `d'-0.01-1.96*`se' t `t' p_normal 2*(1-normal(`t')) p_welch r(p)

quietly summarize conversion if cross_sell_email == "no_email"
pnum ex2_6 power normal(0.84) n ceil(16*(r(sd)/0.08)^2)

parity_close
