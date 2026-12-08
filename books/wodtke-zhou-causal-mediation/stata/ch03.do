* Wodtke and Zhou, Causal Mediation Analysis, Chapter 3 (natural effects).
* Reference run for ch03_natural_effects.py. The authors' programs are
* the .do files under original/code/ch3; cmed is the pinned copy in original/cmed.
* cmed bootstraps for every call; reps(2) keeps that short: the point
* estimates in e(b) come from the full sample and do not depend on it.
clear all
do cma_setup.do
parity_open ch03

* ---- Table 3.1: nonparametric estimates (NLSY79, momcol) -------------------
use "$data/nlsy79BK_ed2.dta", clear
recode momedu (0/12=0) (13/20=1), gen(momcol)
dropmiss cesd_age40 att22 ever_unemp_age3539 momcol
egen std_cesd_age40 = std(cesd_age40)
local cells
forvalues c = 0/1 {
    forvalues d = 0/1 {
        forvalues m = 0/1 {
            quietly summarize std_cesd_age40 if momcol==`c' & att22==`d' & ever_unemp_age3539==`m'
            local cells `cells' y_c`c'd`d'm`m' r(mean)
            pnum ex3_1_cells y_c`c'd`d'm`m' r(mean) n_c`c'd`d'm`m' r(N)
        }
    }
}
quietly reg std_cesd_age40 i.att22##i.momcol
margins, dydx(att22)
pmarg ex3_1_ate
quietly reg std_cesd_age40 i.att22##i.ever_unemp_age3539##i.momcol
margins, dydx(att22) at(ever_unemp_age3539=(0 1))
pmarg ex3_1_cde
gen att22_orig = att22
gen M_orig = ever_unemp_age3539
replace att22 = 0
replace ever_unemp_age3539 = 0
predict EhatY_D0M0C
replace ever_unemp_age3539 = 1
predict EhatY_D0M1C
replace att22 = 1
replace ever_unemp_age3539 = 0
predict EhatY_D1M0C
replace ever_unemp_age3539 = 1
predict EhatY_D1M1C
replace att22 = att22_orig
replace ever_unemp_age3539 = M_orig
quietly reg ever_unemp_age3539 i.att22##i.momcol
replace att22 = 0
predict PhatM_D0C
replace att22 = 1
predict PhatM_D1C
replace att22 = att22_orig
gen NDEhat_C = (EhatY_D1M0C-EhatY_D0M0C)*(1-PhatM_D0C) + (EhatY_D1M1C-EhatY_D0M1C)*PhatM_D0C
gen NIEhat_C = EhatY_D1M0C*((1-PhatM_D1C)-(1-PhatM_D0C)) + EhatY_D1M1C*(PhatM_D1C-PhatM_D0C)
quietly summarize NDEhat_C
local nde = r(mean)
quietly summarize NIEhat_C
pnum ex3_1_nde_nie NDE `nde' NIE r(mean)

* ---- Tables 3.2-3.3: linear and simulation estimators (NLSY79) -------------
use "$data/nlsy79BK_ed2.dta", clear
dropmiss cesd_age40 att22 ever_unemp_age3539 $C
egen std_cesd_age40 = std(cesd_age40)
global Y std_cesd_age40
global D att22
global M ever_unemp_age3539
cmed linear $Y $M $D = $C, nointer reps(2)
pb ex3_2_lin_nointer
cmed linear $Y $M $D = $C, nointer m(0) reps(2)
pb ex3_2_cde_nointer
cmed linear $Y $M $D = $C, reps(2)
pb ex3_2_lin_inter
cmed linear $Y $M $D = $C, m(0) reps(2)
pb ex3_2_cde_inter
* second reference with standard errors: Stata 18's mediate
mediate ($Y $C) ($M $C) ($D)
pmed ex3_2_mediate_inter
* Table 3.3: cmed sim (Monte Carlo, printed) and the exact Stata 18 mediate
set seed 3308004
cmed sim ((regress) $Y) ((logit) $M) $D = $C, nsim(2000) nointer reps(2)
matrix list e(b)
mediate ($Y $C) ($M $C, logit) ($D), nointeraction
pmed ex3_3_sim_nointer
cmed impute ((regress) $Y) $M $D = $C, m(0) nointer reps(2)
pb ex3_3_cde_imp
cmed impute ((regress) $Y) $M $D = $C, m(0) cxd cxm reps(2)
pb ex3_3_cde_imp_cx

* ---- Table 3.7 and Figure 3.10: JOBS II ------------------------------------
use "$data/Jobs-NoMiss-Binary.dta", clear
global CJ econ_hard sex age nonwhite educ income
cmed linear work1 job_seek treat = $CJ, reps(2)
pb ex3_7_lin
local NDE = _b[NDE]
local NIE = _b[NIE]
cmed linear work1 job_seek treat = $CJ, m(4) reps(2)
pb ex3_7_lin_cde
set seed 3308004
cmed sim ((logit) work1) ((regress) job_seek) treat = $CJ, nsim(1000) reps(2)
matrix list e(b)
cmed impute ((logit) work1) job_seek treat = $CJ, m(4) reps(2)
pb ex3_7_imp_cde
* The simulation estimator without simulation error: logit outcome, normal
* mediator (variance = ML residual variance), integrated over M by
* Gauss-Hermite quadrature with 60 nodes (Golub-Welsch).
quietly regress job_seek treat $CJ
tempvar xb
predict double `xb', xb
scalar s_m = sqrt(e(rss)/e(N))
gen double mu0 = `xb' - _b[treat]*treat
gen double mu1 = mu0 + _b[treat]
gen double DxM = treat*job_seek
quietly logit work1 treat job_seek DxM $CJ
gen double eta_c = _b[_cons]
foreach v of global CJ {
    replace eta_c = eta_c + _b[`v']*`v'
}
mata:
    n = 60
    J = J(n, n, 0)
    for (i = 1; i < n; i++) {
        J[i, i+1] = sqrt(i/2)
        J[i+1, i] = sqrt(i/2)
    }
    X = .; L = .
    symeigensystem(J, X, L)
    nodes = L'
    w = (X[1, .]:^2)' * sqrt(pi())
    st_view(m0=., ., "mu0"); st_view(m1=., ., "mu1"); st_view(ec=., ., "eta_c")
    bD = st_matrix("e(b)")[1, 1]; bM = st_matrix("e(b)")[1, 2]; bDM = st_matrix("e(b)")[1, 3]
    s = st_numscalar("s_m")
    po = J(1, 4, 0)
    k = 1
    for (d = 0; d <= 1; d++) {
        for (ds = 0; ds <= 1; ds++) {
            mu = (ds == 0 ? m0 : m1)
            acc = J(rows(mu), 1, 0)
            for (q = 1; q <= n; q++) {
                mm = mu :+ sqrt(2) * s * nodes[q]
                acc = acc + w[q] / sqrt(pi()) * invlogit(ec :+ bD * d :+ (bM + bDM * d) :* mm)
            }
            po[k] = mean(acc)
            k++
        }
    }
    st_numscalar("Y00", po[1]); st_numscalar("Y01", po[2])
    st_numscalar("Y10", po[3]); st_numscalar("Y11", po[4])
end
pnum ex3_7_sim NIE Y11-Y10 NDE Y10-Y00 TE Y11-Y00
* Figure 3.10: bias-adjusted NDE/NIE over delta in [-.1, .1] (21 x 21 grid)
local snde = 0
local snie = 0
local sabs = 0
forvalues i = -10/10 {
    forvalues j = -10/10 {
        local a = (`i'/100) * (`j'/100)
        local snde = `snde' + `NDE' - `a'
        local snie = `snie' + `NIE' + `a'
        local sabs = `sabs' + abs(`NDE' - `a')
    }
}
pnum ex3_10_sens nde_mean `snde'/441 nie_mean `snie'/441 nde_absmean `sabs'/441 nde_min `NDE'-0.01 nie_max `NIE'+0.01

parity_close
