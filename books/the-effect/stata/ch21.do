* The Effect (2e), Chapter 21: partial identification -- Stata reference run
* of the chapter's code. Needs sensemakr, psmatch2 and rmhbounds. rbounds is
* not compared: as the book notes, its output for a binary outcome is
* meaningless.
clear all
do effect_setup.do
parity_open ch21

use "$fx/ccdrug.dta", clear
quietly {
    xi i.drgi_culpability, pre(cul_)
    xi i.drgi_class, pre(cla_)
    xi i.age, pre(age_)
    xi i.offense, pre(off_)
    xi i.prev_convictions, pre(pre_)
}
local allcovs "male age_* off_* first_offense pre_* cla_* cul_* drg_*"
* The book's AllCovariates benchmark is gbenchmark(`allcovs'), which includes
* male, the treatment itself (adjusted estimate -0.3818, R2yz.dx 0.915). The
* benchmark below leaves the treatment out.
local benchcovs "age_* off_* first_offense pre_* cla_* cul_* drg_*"
foreach s in "1 AllCovariates" "2 DrugCulpability" "3 DrugClass" {
    tokenize `s'
    local bench = cond("`2'" == "AllCovariates", "`benchcovs'", cond("`2'" == "DrugCulpability", "cul_*", "cla_*"))
    sensemakr custody `allcovs', treat(male) gbenchmark(`bench') gname(`2') kd(1)
    foreach k in treat_coef treat_se r2yd_x rv_q rv_qa {
        psc ex21_`1'_`k' e(`k')
    }
    matrix B = e(bounds)
    psc ex21_`1'_r2dz B[1, colnumb(B, "r2dz_x")]
    psc ex21_`1'_r2yz B[1, colnumb(B, "r2yz_dx")]
    psc ex21_`1'_adj B[1, 5]
    psc ex21_`1'_adjse B[1, colnumb(B, "adjusted_se")]
}

use "$fx/ccdrug.dta", clear
psmatch2 male i.drgi_culpability i.drgi_class i.age i.offense i.prev_convictions first_offense, outcome(custody)
psc ex21_4_att r(att)
psc ex21_4_seatt r(seatt)
* Mantel-Haenszel bounds on psmatch2's matched sample (matrix outmat: gamma,
* Q+, Q-, p+, p-). On these 16,973 units rmhbounds overflows for every
* gamma > 1 (missing values); gamma = 1 is exported
rmhbounds custody, gamma(1(.1)2)
matrix M = outmat
local k = 1
foreach nm in q_plus q_minus p_plus p_minus {
    local ++k
    file write pfile "ex21_5_mhbounds,`nm'," %21.0g (M[1, `k']) ",0" _n
}
parity_close
