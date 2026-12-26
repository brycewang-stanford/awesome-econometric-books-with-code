* Chapter 32. Tables, Replication and Cross-Checks Against Stata
* https://brycewang-stanford.github.io/statspai-book/chapters/32-tables-replication.html
* Run from the book's folder.
cd data/ch32

* --- The Stata and R counterparts ---
local ctrl l_police unemployrt poverty l_income l_prisoner l_lagprisoner ///
    blackm_15_24 whitem_15_24 blackm_25_44 whitem_25_44 l_exp_subsidy l_exp_pubwelfare
use castle, clear
eststo clear
quietly eststo: reghdfe l_homicide post, absorb(sid year) vce(cluster sid)
quietly eststo: reghdfe l_homicide post [aweight=popwt], absorb(sid year) vce(cluster sid)
quietly eststo: reghdfe l_homicide post `ctrl' [aweight=popwt], absorb(sid year) vce(cluster sid)
esttab, keep(post) se b(3) star(* 0.10 ** 0.05 *** 0.01) ///
    coeflabels(post "Castle doctrine law") stats(N r2, fmt(0 3) labels("N" "R-squared")) nomtitles

forvalues i = 1/3 {
    estimates restore est`i'
    estimates store m`i'
}
etable, estimates(m1 m2 m3) keep(post) ///
    cstat(_r_b, nformat(%9.3f)) cstat(_r_se, nformat(%9.3f) sformat("(%s)")) ///
    mstat(N) showstars showstarsnote stars(.10 "*" .05 "**" .01 "***")

* --- Running the same model in Stata with stata-code ---
use castle.dta, clear
local ctrl l_police unemployrt poverty l_income l_prisoner l_lagprisoner ///
    blackm_15_24 whitem_15_24 blackm_25_44 whitem_25_44 l_exp_subsidy l_exp_pubwelfare
quietly reghdfe l_homicide post, absorb(sid year) vce(cluster sid)
estimates store m1
quietly reghdfe l_homicide post [aweight=popwt], absorb(sid year) vce(cluster sid)
estimates store m2
quietly reghdfe l_homicide post `ctrl' [aweight=popwt], absorb(sid year) vce(cluster sid)
estimates store m3
estimates table m1 m2 m3, keep(post) b(%12.9f) se(%12.9f)

* --- Same estimator, different coding: 0.110 or 0.019 ---
use castle.dta, clear
generate g0 = cond(missing(effyear), 0, effyear)
generate g1 = cond(missing(effyear), 0, effyear + 1)
quietly csdid l_homicide, ivar(sid) time(year) gvar(g0) method(dripw)
estat simple
quietly csdid l_homicide, ivar(sid) time(year) gvar(g1) method(dripw)
estat simple

* --- Same estimate, different standard error ---
* written from Python with card.to_stata("card.dta", write_index=False)
use card.dta, clear
ivregress 2sls lwage exper expersq black south smsa (educ = nearc4)
ivregress 2sls lwage exper expersq black south smsa (educ = nearc4), small
ivregress 2sls lwage exper expersq black south smsa (educ = nearc4), vce(robust)
