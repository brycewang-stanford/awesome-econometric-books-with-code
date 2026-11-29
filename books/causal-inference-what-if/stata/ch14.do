* What If, Chapter 14 (programs 14.1-14.3): g-estimation of structural nested
* mean models -- Stata reference run of chapter14.do. `extremes` is replaced
* by sort (the five smallest and largest values).
clear all
do wif_setup.do
parity_open ch14

global X sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71

use "$wif/nhefs.dta", clear
gen byte cens = (wt82 == .)
* Program 14.1  Extreme observations and censoring weights
preserve
drop if wt82_71 == .
sort wt82_71
forvalues j = 1/5 {
    psc ex14_1_low`j' wt82_71[`j']
    psc ex14_1_lowid`j' seqn[`j']
    psc ex14_1_high`j' wt82_71[_N - 5 + `j']
    psc ex14_1_highid`j' seqn[_N - 5 + `j']
}
restore
glm cens qsmk $X, family(binomial)
pex ex14_1_cens
predict pr_cens
gen w_cens = 1/(1-pr_cens)
replace w_cens = . if cens == 1
psum ex14_1_wcens w_cens
drop if wt82 == .
psum ex14_1_y wt82_71

* Program 14.2  G-estimation by grid search
gen psi = 3.446
gen Hpsi = wt82_71 - psi*qsmk
logit qsmk $X Hpsi [pw = w_cens], cluster(seqn)
psc ex14_2_coef3446 _b[Hpsi]
pex ex14_2_logit3446
drop psi Hpsi
gen psi = .
gen Hpsi = .
local j = 0
forvalues i = 2(0.1)5 {
    local j = `j' + 1
    qui replace psi = `i'
    qui replace Hpsi = wt82_71 - psi*qsmk
    qui logit qsmk $X Hpsi [pw = w_cens], cluster(seqn)
    matrix t = r(table)
    local col = colnumb(t, "qsmk:Hpsi")
    psc ex14_2_b`j' _b[Hpsi]
    psc ex14_2_p`j' t[4, `col']
}

* Program 14.3  Closed-form g-estimator
logit qsmk $X [pw = w_cens], cluster(seqn)
pex ex14_3_logit
predict pr_qsmk
psum ex14_3_pr pr_qsmk
gen double diff = qsmk - pr_qsmk
mata:
    st_view(y=., ., "wt82_71")
    st_view(a=., ., "qsmk")
    st_view(w=., ., "w_cens")
    st_view(si=., ., "smokeintensity")
    st_view(d=., ., "diff")
    psi1 = sum(w :* y :* d) / sum(w :* a :* d)
    diff2 = w :* d
    lhs = J(2, 2, 0)
    lhs[1,1] = sum(a :* diff2)
    lhs[1,2] = sum(a :* si :* diff2)
    lhs[2,1] = sum(a :* si :* diff2)
    lhs[2,2] = sum(a :* si :* si :* diff2)
    rhs = J(2, 1, 0)
    rhs[1] = sum(y :* diff2)
    rhs[2] = sum(y :* si :* diff2)
    psi2 = lusolve(lhs, rhs)
    st_numscalar("psi1", psi1)
    st_numscalar("psi2a", psi2[1])
    st_numscalar("psi2b", psi2[2])
end
psc ex14_3_psi scalar(psi1)
psc ex14_3_psi2_a scalar(psi2a)
psc ex14_3_psi2_v scalar(psi2b)

parity_close
