* Angrist and Pischke, Mastering 'Metrics (2014), Chapter 6 -- Stata reference run.
* The book's code (twins.do, AA_regs.do, ak91.do, cm_graphs.do) plus the
* export lines; outreg2/mat2txt output and graphs are replaced by pex/psc.
* Regressions with year, birth-year and state dummies export the coefficients
* the book reports one by one. Run `python mm_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mm" == "" {
    local cache : env MM_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mastering-metrics-data"
    global mm "`cache'"
}

* ivregress puts the endogenous regressor first in e(b); StatsPAI lists it
* after the exogenous ones. -endog_last- reposts e(b) and e(V) with the first
* n columns moved to the end (before _cons when there is one), so pex lines
* the terms up.
capture program drop endog_last
program define endog_last
    args n
    tempname b V
    local N = e(N)
    matrix `b' = e(b)
    matrix `V' = e(V)
    local cons = ("`: word `=colsof(`b')' of `: colnames `b'''" == "_cons")
    mata: _endog_last("`b'", "`V'", `n', `cons')
    ereturn post `b' `V', obs(`N')
end
capture mata mata drop _endog_last()
mata:
void _endog_last(string scalar bn, string scalar vn, real scalar n, real scalar cons)
{
    real matrix b, V
    string matrix cs, rs
    real rowvector p
    real scalar k, last
    b = st_matrix(bn); V = st_matrix(vn)
    cs = st_matrixcolstripe(bn); rs = st_matrixrowstripe(bn)
    k = cols(b)
    last = k - cons
    // Mata's a..b counts down when b < a, so build the exogenous block only
    // when there is one
    p = J(1, 0, .)
    if (last > n) p = (n + 1)..last
    p = (p, 1..n)
    if (cons) p = (p, k)
    st_matrix(bn, b[p]); st_matrixcolstripe(bn, cs[p', .]); st_matrixrowstripe(bn, rs)
    st_matrix(vn, V[p, p]); st_matrixcolstripe(vn, cs[p', .]); st_matrixrowstripe(vn, cs[p', .])
}
end

parity_open ch06

* ---------------------------------------------------------------------------
* Table 6.2  Returns to schooling for Twinsburg twins (twins.do)
* ---------------------------------------------------------------------------
use "$mm/pubtwins.dta", clear
replace age2 = age2/100
reg lwage educ age age2 female white, robust
pex ex6_2_ols
reg dlwage deduc if first==1, noconstant robust
pex ex6_2_fd
ivregress 2sls lwage (educ=educt_t) age age2 female white, robust
endog_last 1
pex ex6_2_iv
ivregress 2sls dlwage (deduc=deduct) if first==1, noconstant robust
pex ex6_2_fd_iv

* ---------------------------------------------------------------------------
* Table 6.3  Returns to schooling using child labor law instruments
*            (Acemoglu and Angrist 2000; AA_regs.do)
* ---------------------------------------------------------------------------
use "$mm/AA_small.dta", clear
local fe "i.year i.yob i.sob"
local tr "i.sob#c.yob"
* State trends for -ivregress-: year of birth less its state mean, over its
* state standard deviation. With the state dummies in the model they span the
* same space as i.sob#c.yob. The year-of-birth dummies already hold the common
* trend, so one state has none.
egen sg = group(sob)
summarize sg, meanonly
local S = r(max)
forvalues s = 2/`S' {
    quietly summarize yob [aw=weight] if sg == `s'
    quietly gen double t`s' = cond(sg == `s', (yob - r(mean))/r(sd), 0)
}
local trend_vars "t2-t`S'"
* first stages and reduced forms
local k = 0
foreach spec in "`fe'" "`fe' `tr'" {
    local ++k
    regress indEduc `spec' cl7 cl8 cl9 [pw=weight], cluster(sob)
    foreach v in cl7 cl8 cl9 {
        psc ex6_3_first`k'_`v' _b[`v']
        psc ex6_3_first`k'_`v'_se _se[`v']
    }
    psc ex6_3_first`k'_n e(N)
    testparm cl*
    psc ex6_3_first`k'_f r(F)
    regress lnwkwage `spec' cl7 cl8 cl9 [pw=weight], cluster(sob)
    foreach v in cl7 cl8 cl9 {
        psc ex6_3_reduced`k'_`v' _b[`v']
        psc ex6_3_reduced`k'_`v'_se _se[`v']
    }
    testparm cl*
    psc ex6_3_reduced`k'_f r(F)
    * OLS and IV returns
    regress lnwkwage indEduc `spec' [pw=weight], cluster(sob)
    psc ex6_3_ols`k' _b[indEduc]
    psc ex6_3_ols`k'_se _se[indEduc]
    * The state trends as written make -ivregress- lose four digits (see
    * below), so this command gets the same trends centred and scaled
    if `k' == 2 local spec "`fe' `trend_vars'"
    ivregress 2sls lnwkwage (indEduc = cl7 cl8 cl9) `spec' [pw=weight], cluster(sob)
    psc ex6_3_iv`k' _b[indEduc]
    psc ex6_3_iv`k'_se _se[indEduc]
    psc ex6_3_iv`k'_n e(N)
}
* With the trends as in the book (i.sob#c.yob: yob runs 1900-1949 and is
* interacted with 48 state dummies) the design is badly conditioned, and
* -ivregress- reports 0.399472 (SE 0.360590). A first stage and second stage
* run with -regress- give 0.399353 whether or not yob is centred, as does
* -ivregress- with the centred and scaled trends above. Partialling the
* controls out first (Frisch-Waugh-Lovell) is a second well-conditioned
* reference; with large-sample clustered errors (no finite-sample factor) it
* has the same variance.
gen double yobc = yob - 1920
foreach v in lnwkwage indEduc cl7 cl8 cl9 {
    qui regress `v' `fe' i.sob#c.yobc [pw=weight]
    predict double r_`v', resid
}
ivregress 2sls r_lnwkwage (r_indEduc = r_cl7 r_cl8 r_cl9) [pw=weight], cluster(sob) noconstant
psc ex6_3_iv2_fwl _b[r_indEduc]
psc ex6_3_iv2_fwl_se _se[r_indEduc]

* ---------------------------------------------------------------------------
* Tables 6.4 and 6.5, Figures 6.1 and 6.2  Quarter of birth
*            (Angrist and Krueger 1991; ak91.do)
* ---------------------------------------------------------------------------
use "$mm/ak91.dta", clear
tab qob, gen(q)
gen age = ((79 - yob)*4 + 5 - qob)/4
gen age2 = age^2

* Table 6.4  IV recipe with a single QOB instrument
reg lnw q4, robust
pex ex6_4_reduced
reg s q4, robust
pex ex6_4_first
ivregress 2sls lnw (s = q4), robust
endog_last 1
pex ex6_4_iv

* Table 6.5  OLS and 2SLS returns to schooling with QOB instruments
reg lnw s, robust
pex ex6_5_col1
reg s q4
testparm q4
psc ex6_5_col2_f r(F)
ivregress 2sls lnw (s = q4), robust
endog_last 1
pex ex6_5_col2
reg lnw s i.yob, robust
psc ex6_5_col3 _b[s]
psc ex6_5_col3_se _se[s]
psc ex6_5_col3_n e(N)
reg s q4 i.yob
testparm q4
psc ex6_5_col4_f r(F)
ivregress 2sls lnw (s = q4) i.yob, robust
psc ex6_5_col4 _b[s]
psc ex6_5_col4_se _se[s]
reg s q2 q3 q4 i.yob
testparm q2 q3 q4
psc ex6_5_col5_f r(F)
ivregress 2sls lnw (s = i.qob) i.yob, robust
psc ex6_5_col5 _b[s]
psc ex6_5_col5_se _se[s]

* Figures 6.1 and 6.2: schooling and earnings by quarter of birth
collapse s lnw q*, by(age)
psc ex6_1_cells _N
sort age
forvalues i = 1/`=_N' {
    psc ex6_1_s_`i' s[`i']
    psc ex6_2_lnw_`i' lnw[`i']
}

* ---------------------------------------------------------------------------
* Figures 6.3 and 6.4  The last-chance exam (Clark and Martorell 2014;
*            cm_graphs.do)
* ---------------------------------------------------------------------------
use "$mm/clark_martorell_cellmeans.dta", clear
gen test_lcs_pass=(minscore>=0)
gen test_lcs_min=minscore
forvalues i=1/4 {
    gen test_lcs_left_min`i'=(minscore^(`i'))*(test_lcs_pass==0)
    gen test_lcs_right_min`i'=(minscore^(`i'))*(test_lcs_pass==1)
}
* Figure 6.3: diploma receipt. On each side test_lcs_pass is constant, so
* regress omits it; the fitted values at 0 are the two constants.
reg receivehsd test_lcs_pass test_lcs_left_min1 test_lcs_left_min2 test_lcs_left_min3 test_lcs_left_min4 if minscore<0 [w=n]
pex ex6_3_fig_hsd_left
local l = _b[_cons]
reg receivehsd test_lcs_pass test_lcs_right_min1 test_lcs_right_min2 test_lcs_right_min3 test_lcs_right_min4 if minscore>=0 [w=n]
pex ex6_3_fig_hsd_right
psc ex6_3_fig_hsd_jump _b[_cons] - `l'
* Figure 6.4: average earnings in years 7-11
reg avgearnings test_lcs_pass test_lcs_left_min1 test_lcs_left_min2 test_lcs_left_min3 test_lcs_left_min4 if minscore<0 & minscore>=-30 [w=person_years]
pex ex6_4_fig_earn_left
local l = _b[_cons]
reg avgearnings test_lcs_pass test_lcs_right_min1 test_lcs_right_min2 test_lcs_right_min3 test_lcs_right_min4 if minscore>=0 [w=person_years]
pex ex6_4_fig_earn_right
psc ex6_4_fig_earn_jump _b[_cons] - `l'

parity_close
