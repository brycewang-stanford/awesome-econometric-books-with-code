* Ding, Chapter 15 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch15

program define ols_table
    syntax varlist, tag(string)
    gettoken y rest : varlist
    gettoken z xs : rest
    quietly regress `y' `z', vce(hc2)
    pnum sec15_5_`tag'_neyman est _b[`z'] se _se[`z']
    quietly regress `y' `z' `xs', vce(hc2)
    pnum sec15_5_`tag'_fisher est _b[`z'] se _se[`z']
    preserve
    local cx
    foreach v of local xs {
        quietly summarize `v'
        quietly generate double c_`v' = (`v' - r(mean)) / r(sd)
        local cx `cx' c_`v'
    }
    quietly regress `y' `z' `cx' c.`z'#c.(`cx'), vce(hc2)
    pnum sec15_5_`tag'_lin est _b[`z'] se _se[`z']
    restore
end

* 15.5.1 the NSW experiment
use "$dd/lalonde.dta", clear
local xs age educ black hisp married nodegr re74 re75
ols_table re78 treat `xs', tag(nsw)
teffects nnmatch (re78 `xs') (treat), atet biasadj(`xs') metric(ivariance)
scalar sc_b = _b[ATET:r1vs0.treat]
scalar sc_s = _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `xs') (treat), atet biasadj(`xs') metric(ivariance) vce(iid)
pnum sec15_5_nsw_match est scalar(sc_b) se scalar(sc_s) se_iid _se[ATET:r1vs0.treat]

* 15.5.2 the observational data
use "$dd/cps1re74.dta", clear
generate double u74 = re74 == 0
generate double u75 = re75 == 0
local xs age educ black hispan married nodegree re74 re75 u74 u75
ols_table re78 treat `xs', tag(cps)
teffects nnmatch (re78 `xs') (treat), atet biasadj(`xs') metric(ivariance) vce(iid)
scalar s_iid = _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `xs') (treat), atet biasadj(`xs') metric(ivariance) generate(nn)
pnum sec15_5_cps_match est _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] se_iid scalar(s_iid)

* matched pairs: one row per (treated unit, matched control), ties kept
generate long obs = _n
tempfile full
save `full'
keep if treat == 1
keep obs nn*
reshape long nn, i(obs) j(k)
drop if missing(nn)
display "matched pairs: " _N
rename obs obs_t
rename nn obs
merge m:1 obs using `full', keep(match) keepusing(re78 `xs') nogenerate
foreach v in re78 `xs' {
    rename `v' c_`v'
}
rename obs obs_c
rename obs_t obs
merge m:1 obs using `full', keep(match) keepusing(re78 `xs') nogenerate
generate double diff = re78 - c_re78
tempfile pairs
save `pairs'
foreach v of local xs {
    replace `v' = `v' - c_`v'
}
regress diff
pex sec15_5_pairs
regress diff `xs'
pex sec15_5_pairs_adj

* 15.5.3 balance before and after matching
use `full', clear
regress treat `xs'
pex sec15_5_balance_before
use `pairs', clear
keep obs_c
rename obs_c obs
tempfile ctl
save `ctl'
use `pairs', clear
keep obs
append using `ctl'
merge m:1 obs using `full', keep(match) keepusing(treat `xs') nogenerate
regress treat `xs'
pex sec15_5_balance_after
parity_close
