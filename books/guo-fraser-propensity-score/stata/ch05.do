* Guo and Fraser, Propensity Score Analysis, Chapter 5 (Section 5.8).
* The book's matching runs (psmatch2 after an unseeded random sort, R optmatch, boost) cannot
* be redrawn: the book's matched samples svl_*, chpt5_2, post1-post4, gbm_pm, boost_pm are used.
* The greedy psmatch2 runs are rerun on random orders drawn by python psa_data.py
* (<cache>/sort/ch5_*.csv). Needs psmatch2 (SSC).
clear all
do gf_setup.do
parity_open ch05

capture program drop pgreedy
program define pgreedy
    * pgreedy <id> <data> <keys> <keyvar> <treat> <ps> <caliper> [<psexpr>]:
    * psmatch2 ..., noreplacement descending after sorting by <keyvar>; writes n and,
    * for each matched treated row t<row>, the row of its control
    args id data keys k treat ps cal psexpr
    preserve
    import delimited using "$psa/sort/`keys'.csv", clear
    gen long row = _n
    tempfile kf
    quietly save `kf'
    use "`data'", clear
    gen long row = _n
    quietly merge 1:1 row using `kf', nogenerate
    if "`psexpr'" != "" gen double `ps' = `psexpr'
    drop if `ps' == .
    sort `k'
    quietly psmatch2 `treat', pscore(`ps') caliper(`cal') noreplacement descending
    sort _id
    gen long match = row[_n1]
    quietly keep if _nn == 1
    pnum `id' n _N
    forvalues i = 1/`=_N' {
        file write pfile "`id',t`=row[`i']'," %21.0g (match[`i']) ",0" _n
    }
    restore
end

* ---- 5.8.1 propensity score models
use "$psa/ch5/chpt5_1_original", clear
local x1 married high bahigh poverty2 poverty3 poverty4 poverty5 employ open black hispanic natam ///
    chdage1 chdage2 chdage3 cgrage1 cgrage2 cgrage3 CRA47A mental arrest PSH17A sexual provide supervis other
logit aodserv `x1'
pex sec5_8_1_logit1
logit aodserv `x1' ra cidi cgneed cwwrep
pex sec5_8_1_logit2
logit aodserv `x1' ra cidi cgneed
pex sec5_8_1_logit3

* greedy matching within calipers, schemes 1, 2, 5, 6, 9, 10
foreach s in 1 2 5 6 9 10 {
    local j = cond(`s' <= 2, 1, cond(`s' <= 6, 2, 3))
    local cal = cond(`s' == 1, .31062825, cond(`s' == 5, .4897675, cond(`s' == 9, .4010275, .1)))
    pgreedy sec5_8_1_cal_s`s' "$psa/ch5/chpt5_1" ch5_1 k`s' aodserv logit`j' `cal' log((1-p`j')/p`j')
}

use "$psa/ch5/chpt5_1", clear
keep if p1 != .
pchi2 sec5_8_1_bal_pre aodserv married educ pov employ open race chdage cgage CRA47A mental ///
    arrest PSH17A maltx ra cidi cgneed cwwrep

* balance and survival on the book's matched survival samples
forvalues k = 1/12 {
    use "$psa/ch5/svl_`k'", clear
    keep if p1 != .
    pchi2 sec5_8_1_bal_svl aodserv `x1' ra cidi cgneed cwwrep, tag(_s`k')
}
foreach s in all 1 2 3 4 5 6 7 8 9 10 11 12 {
    use "$psa/ch5/svl_`s'", clear
    local p 15
    if inlist("`s'", "4", "11", "12") local p 10
    local id = cond("`s'" == "all", "sec5_8_1_km_all", "sec5_8_1_km_s`s'")
    quietly stset durm, failure(rrpt==1)
    forvalues g = 0/1 {
        quietly stci if aodserv == `g', p(`p')
        pnum `id' q`g' r(p`p')
    }
    quietly sts test aodserv
    pnum `id' logrank r(chi2)
    quietly sts test aodserv, wilcoxon
    pnum sec5_8_1_gehan `s' r(chi2)
}

* ---- 5.8.2 unadjusted comparisons
use "$psa/ch5/chpt5_2_original", clear
quietly tab kuse puse, chi2
pnum sec5_8_2_tab chi2 r(chi2)
foreach v in mratio96 pcged97 pcg_adc black age97 male {
    quietly ranksum `v', by(kuse)
    pnum sec5_8_2_ranksum z_`v' r(z)
}
foreach v in mratio96 pcged97 pcg_adc black age97 male lwss97 {
    pttest sec5_8_2_ttest `v' kuse _`v'
}
regress lwss97 male black age97 pcged97 mratio96 pcg_adc kuse, vce(cluster pcg_id)
pex sec5_8_2_ols

* ---- 5.8.4 difference scores within the optmatch pairs (pm)
use "$psa/ch5/chpt5_2", clear
drop if pm == "NA"
preserve
keep if kuse == 1
foreach v in lwss97 male black age97 pcged97 mratio96 {
    rename `v' `v'1
}
keep pm *1
tempfile k1
save `k1'
restore
keep if kuse == 0
foreach v in lwss97 male black age97 pcged97 mratio96 {
    rename `v' `v'0
}
keep pm *0 pcg_id
merge 1:1 pm using `k1', nogenerate
gen y = lwss971 - lwss970
foreach v in male black age97 pcged97 mratio96 {
    gen `v' = `v'1 - `v'0
}
regress y male black age97 pcged97 mratio96, vce(cluster pcg_id)
pex sec5_8_4_diffreg

* ---- 5.8.5 multilevel data
program define balance585
    args id tag
    foreach v in agey pcedu incpovlr AYP05Cs pmin05s {
        pttest `id' `v' intschb _`v'`tag'
    }
    pchi2 `id' intschb female black hisp pcempf fatherr if ps_sgl != ., tag(`tag')
end
program define mixed585
    args id y
    mixed `y' intschb agey female black hisp pcedu incpovlr pcempf fatherr AYP05Cs pmin05s || schbl:, ml
    pex `id'
    pnum `id' var_cons exp(2*_b[lns1_1_1:_cons]) var_e exp(2*_b[lnsig_e:_cons])
end
local xs agey female black hisp pcedu incpovlr pcempf fatherr AYP05Cs pmin05s
foreach y in cccpros57 cccragg24 {
    if "`y'" == "cccpros57" {
        local tag pros
        local pa post1
        local pb post2
    }
    else {
        local tag ragg
        local pa post3
        local pb post4
    }
    use "$psa/ch5/`y'", clear
    logit intschb `xs'
    pex sec5_8_5_logit_sgl_`tag'
    local c1 = cond("`tag'" == "pros", .08528376, .07356514)
    local c2 = cond("`tag'" == "pros", .05649421, .06009162)
    pgreedy sec5_8_5_psm_sgl_`tag' "$psa/ch5/`y'" ch5_`tag' k intschb ps_sgl `c1'
    pgreedy sec5_8_5_psm_sch_`tag' "$psa/ch5/`y'" ch5_`tag' k intschb ps_sch `c2'
    balance585 sec5_8_5_bal_pre_`tag' ""
    quietly xtreg `y', i(schbl) mle
    pnum sec5_8_5_icc_`tag' orig e(rho)
    mixed585 sec5_8_5_mixed_orig_`tag' `y'
    bysort schbl: keep if _n == 1
    logit intschb AYP05Cs pmin05s
    pex sec5_8_5_logit_sch_`tag'
    foreach s in a b {
        use "$psa/ch5/`p`s''", clear
        balance585 sec5_8_5_bal_post_`tag' _`s'
        quietly xtreg `y', i(schbl) mle
        pnum sec5_8_5_icc_`tag' `s'_schbl e(rho)
        quietly xtreg `y', i(mset) mle
        local iid = cond("`tag'`s'" == "prosb" | "`tag'`s'" == "ragga", "icc0", "icc")
        pnum sec5_8_5_`iid'_`tag' `s'_mset e(rho)
        mixed585 sec5_8_5_mixed_`s'_`tag' `y'
    }
}

* cross-classified random effects (the book: mle emonly; here the ML maximum)
foreach s in pros ragg {
    local y = cond("`s'" == "pros", "cccpros57", "cccragg24")
    local f = cond("`s'" == "pros", "post1", "post4")
    use "$psa/ch5/`f'", clear
    mixed `y' intschb `xs' || _all: R.schbl || _all: R.mset, ml
    pex sec5_8_5_ccrem_`s'
    pnum sec5_8_5_ccrem_`s' var_schbl exp(2*_b[lns1_1_1:_cons]) var_mset exp(2*_b[lns1_2_1:_cons]) ///
        var_e exp(2*_b[lnsig_e:_cons])
}

* ---- 5.8.6 difference scores within the gbm and boost pairs
foreach f in gbm_pm boost_pm {
    import delimited id `f' using "$psa/ch5/`f'.dat", clear stringcols(2)
    tempfile `f'
    save ``f''
}
use "$psa/ch5/g3aca1_", clear
merge 1:1 id using `gbm_pm', nogenerate
merge 1:1 id using `boost_pm', nogenerate
tempfile g
save `g'
local d6 icsacach ageyc fmale blck whit hisp pcedu ipovl pcemft fthr
foreach f in gbm_pm boost_pm {
    use `g', clear
    drop if `f' == "NA" | `f' == ""
    preserve
    keep if intbl == 1
    foreach v of local d6 {
        rename `v' `v'1
    }
    keep `f' *1
    tempfile y1
    save `y1'
    restore
    keep if intbl == 0
    foreach v of local d6 {
        rename `v' `v'0
    }
    keep `f' *0 schbl
    merge 1:1 `f' using `y1', nogenerate
    gen y = icsacach1 - icsacach0
    gen age = ageyc1 - ageyc0
    foreach v in fmale blck whit hisp pcedu ipovl pcemft fthr {
        gen `v' = `v'1 - `v'0
    }
    regress y age fmale blck whit hisp pcedu ipovl pcemft fthr, vce(cluster schbl)
    local key = subinstr("`f'", "_pm", "", .)
    pex sec5_8_6_diffreg_`key'
}
parity_close
