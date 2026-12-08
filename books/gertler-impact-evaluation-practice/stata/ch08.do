* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 8 (ch08.do).
* Matching: Example 13 and the matched DiD of the World Bank do-file
* (without its stray "xxxx;" line), pstest, and the MatchIt tables of
* Beiser-McGrath's 07_matching.R (greedy rule in Mata, CR2 regressions).
* Packages: psmatch2 4.0.12 (SSC), with pstest.
* Random draws (sort order, bootstrap resamples): python iep_data.py.
clear all
do iep_setup.do
parity_open ch08

local tight tolerance(1e-14) ltolerance(1e-14) nrtolerance(1e-14)

* ---------------------------------------------------------------- data
use "$data", clear
gen long obs = _n
bysort household_identifier (obs): gen long first = obs[1]
drop obs
reshape wide health_expenditures age_hh age_sp educ_hh educ_sp hospital, i(household_identifier) j(round)
drop age_hh1 age_sp1 educ_hh1 educ_sp1 hospital1
rename (age_hh0 age_sp0 educ_hh0 educ_sp0 hospital0) (age_hh age_sp educ_hh educ_sp hospital)
tempfile wide
save `wide'

* ---------------------------------------------------------------- Example 13
probit enrolled $X
pex ex8_1_ps
probit enrolled age_hh educ_hh
pex ex8_1_ps_limited

* the do-file's random order (NumPy draws instead of runiform())
import delimited using "$csv/match_u.csv", clear asdouble
merge 1:1 household_identifier using `wide', nogen
sort u
* the do-file lets psmatch2 fit the probit with default tolerances (ATT -9.969);
* the converged probit's score is used here
probit enrolled $X, `tight'
predict double ps, pr
psmatch2 enrolled, pscore(ps) out(health_expenditures1)
pse ex8_2_att att r(att) r(seatt)

* regression on the matched sample
regress health_expenditures1 enrolled [fweight=_weight]
pex ex8_2_att_reg

* balance: pstest prints the table and returns only Rubin's B and R; the
* per-variable numbers are recomputed with its formulas (bias over the
* unmatched standard deviations, matched moments with iweights)
pstest $X, both
pnum ex8_6_rubin B_u r(Bbef) R_u r(Rbef) B_m r(Baft) R_m r(Raft)
foreach v of global X {
    quietly summarize `v' if _treated==1
    local m1u = r(mean)
    local v1u = r(Var)
    quietly summarize `v' if _treated==0
    local m0u = r(mean)
    local v0u = r(Var)
    quietly summarize `v' [iw=_weight] if _treated==1 & _support==1
    local m1m = r(mean)
    local v1m = r(Var)
    quietly summarize `v' [iw=_weight] if _treated==0 & _support==1
    local m0m = r(mean)
    local v0m = r(Var)
    pnum ex8_6_bal `v'_mc `m0m' `v'_bias_u 100*(`m1u'-`m0u')/sqrt((`v1u'+`v0u')/2) `v'_bias_m 100*(`m1m'-`m0m')/sqrt((`v1u'+`v0u')/2) `v'_vr_m `v1m'/`v0m'
}

* matched difference-in-differences (do-file lines 192-208)
preserve
sort _id
gen health_exp_match0 = health_expenditures0[_n1]
gen health_exp_match1 = health_expenditures1[_n1]
gen matchedDD = (health_expenditures1-health_expenditures0)-(health_exp_match1-health_exp_match0) if enrolled==1
summarize matchedDD
psc ex8_3_mdd r(mean)
gen diff = health_expenditures1-health_expenditures0
gen matched = _weight>=1 & _weight~=. & enrolled==0
drop if matched==0 & enrolled==0
regress diff enrolled [fweight=_weight]
pex ex8_3_reg
restore

* ---------------------------------------------------------------- bootstrap
* the do-file's bootstrap r(att): psmatch2 ..., 50 replications, on resamples
* drawn in NumPy; each refits the (converged) probit and rematches
import delimited using "$csv/boot.csv", clear asdouble
tempfile boot
save `boot'
tempname att
postfile `att' double att using "`c(tmpdir)'/iep_boot.dta", replace
forvalues r = 1/50 {
    use if rep == `r' using `boot', clear
    quietly merge m:1 household_identifier using `wide', keep(match) nogen
    sort pos
    quietly probit enrolled $X, `tight'
    quietly predict double ps, pr
    quietly psmatch2 enrolled, pscore(ps) out(health_expenditures1)
    post `att' (r(att))
}
postclose `att'
use "`c(tmpdir)'/iep_boot.dta", clear
summarize att
psc ex8_2_att_boot r(sd)

* ---------------------------------------------------------------- MatchIt (R)
* greedy 1:1 matching without replacement: treated from the largest score
* down (ties: earlier row), each to the nearest unused control (ties:
* earlier row); rows in the order of first appearance (R's pivot_wider)
mata:
void greedy(string scalar psv, string scalar trv, string scalar outv)
{
    real colvector ps, tr, t, c, used, d, idx, ord, out
    real matrix w
    real scalar i, k, ti
    ps = st_data(., psv)
    tr = st_data(., trv)
    t = selectindex(tr :== 1)
    c = selectindex(tr :== 0)
    ord = order((-ps[t], t), (1, 2))
    t = t[ord]
    used = J(rows(c), 1, 0)
    out = J(rows(ps), 1, 0)
    for (i = 1; i <= rows(t); i++) {
        ti = t[i]
        d = abs(ps[c] :- ps[ti])
        d = d + used :* 1e300
        minindex(d, 1, idx, w)
        k = idx[1]
        used[k] = 1
        out[ti] = 1
        out[c[k]] = 1
    }
    st_store(., outv, out)
}
end

use `wide', clear
drop if missing(health_expenditures0)
sort first
probit enrolled age_hh educ_hh, `tight'
predict double ps_r, pr
probit enrolled age_hh educ_hh age_sp educ_sp female_hh indigenous hhsize dirtfloor bathroom land hospital_distance, `tight'
predict double ps_ur, pr
gen byte m_r = .
gen byte m_ur = .
mata: greedy("ps_r", "enrolled", "m_r")
mata: greedy("ps_ur", "enrolled", "m_ur")
count if m_r
count if m_ur
regress health_expenditures1 enrolled if m_r, vce(hc2 locality_identifier)
pex ex8_4_r
regress health_expenditures1 enrolled if m_ur, vce(hc2 locality_identifier)
pex ex8_4_ur
keep household_identifier m_r m_ur
tempfile sets
save `sets'

use "$data", clear
merge m:1 household_identifier using `sets', keep(match) nogen
gen enrolled_x_round = enrolled*round
regress health_expenditures enrolled round enrolled_x_round if m_r, vce(hc2 locality_identifier)
pex ex8_5_r
regress health_expenditures enrolled round enrolled_x_round if m_ur, vce(hc2 locality_identifier)
pex ex8_5_ur

parity_close
