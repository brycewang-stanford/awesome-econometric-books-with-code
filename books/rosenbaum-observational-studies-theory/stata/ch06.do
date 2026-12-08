* Rosenbaum, An Introduction to the Theory of Observational Studies (2025),
* balance of the matched sample bingeM (ch06.do).
clear all
do itos_setup.do
parity_open ch06

import delimited using "$csv/bingeM.csv", clear asdouble case(preserve)

* medians and means by group
foreach g in B N P {
    foreach v in age bmi {
        quietly summarize `v' if AlcGroup == "`g'", detail
        pnum ex6_1_desc med_`v'_`g' r(p50)
    }
    foreach v in education female smokenow vigor smokeQuit {
        quietly summarize `v' if AlcGroup == "`g'"
        pnum ex6_1_desc mean_`v'_`g' r(mean)
    }
}

* evalBal: rank-sum test with R's continuity correction, or a 2 x 2
* chi-square test with Yates' correction (chisq.test's default)
capture program drop balp
program define balp, rclass
    args v
    quietly tabulate `v'
    if r(r) <= 2 {
        quietly tabulate `v' z, matcell(O)
        mata: O = st_matrix("O"); E = rowsum(O) * colsum(O) / sum(O); Y = min((.5, min(abs(O - E))))
        mata: st_numscalar("balp_p", chi2tail(1, sum((abs(O - E) :- Y):^2 :/ E)))
        return scalar p = balp_p
    }
    else {
        quietly ranksum `v', by(z)
        return scalar p = 2 * normal(-abs(abs(r(sum_obs) - r(sum_exp)) - .5) / sqrt(r(Var_a)))
    }
end

local covs age female education bmi waisthip vigor smokenow bpRX smokeQuit
foreach s in bp all {
    preserve
    if "`s'" == "bp" {
        keep if AlcGroup != "N"
        local trunc .2
    }
    else local trunc 1
    local minp 1
    local tprod 1
    local plist
    foreach v of local covs {
        balp `v'
        local p = r(p)
        pnum ex6_2_`s' `v' `p'
        local minp = min(`minp', `p')
        if `p' <= `trunc' local tprod = `tprod' * `p'
        local plist `plist' `p'
    }
    pnum ex6_2_`s' minP `minp' tProduct `tprod'
    local plist_`s' = subinstr(trim("`plist'"), " ", ",", .)
    restore
}
mata: st_matrix("R", (itos_truncp((`plist_bp'), .2), itos_truncp((`plist_bp'), 1), itos_truncp((`plist_all'), 1)))
pvec ex6_3_tprod R bp_02 bp_1 all_1

parity_close
