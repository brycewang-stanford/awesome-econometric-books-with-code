* What If, Chapter 17 (programs 17.1-17.5): causal survival analysis -- Stata
* reference run of chapter17.do. Graphs are left out; the bootstraps read the
* resamples drawn by whatif_data.py.
clear all
do wif_setup.do
parity_open ch17

global X sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71

* Program 17.1  Kaplan-Meier
use "$wif/nhefs.dta", clear
gen survtime = .
replace survtime = 120 if death == 0
replace survtime = (yrdth - 83)*12 + modth if death == 1
forvalues d = 0/1 {
    forvalues a = 0/1 {
        qui count if death == `d' & qsmk == `a'
        psc ex17_1_tab_d`d'_a`a' r(N)
    }
}
stset survtime, failure(death=1)
sts generate S = s, by(qsmk)
foreach t in 24 48 72 96 120 {
    forvalues a = 0/1 {
        qui summarize S if qsmk == `a' & _t <= `t'
        psc ex17_1_s`a'_t`t' r(min)
    }
}

* Program 17.2  Pooled logistic hazards
use "$wif/nhefs.dta", clear
gen survtime = .
replace survtime = 120 if death == 0
replace survtime = (yrdth - 83)*12 + modth if death == 1
gen time = 0
expand survtime if time == 0
bysort seqn: replace time = _n - 1
gen event = 0
replace event = 1 if time == survtime - 1 & death == 1
qui count if event == 1
psc ex17_2_events r(N)
psc ex17_2_persontime _N
gen timesq = time*time
compress
tempfile surv
save `surv'
logistic event qsmk qsmk#c.time qsmk#c.time#c.time c.time c.time#c.time
pex ex17_2_logit
drop if time != 0
expand 120 if time == 0
bysort seqn: replace time = _n - 1
expand 2, generate(interv)
replace qsmk = interv
predict pevent_k, pr
gen psurv_k = 1 - pevent_k
keep seqn time qsmk interv psurv_k
sort seqn interv time
gen _t = time + 1
gen double psurv = psurv_k if _t == 1
bysort seqn interv: replace psurv = psurv_k*psurv[_t-1] if _t > 1
foreach t in 23 59 119 {
    forvalues a = 0/1 {
        qui summarize psurv if time == `t' & interv == `a'
        psc ex17_2_s`a'_t`t' r(mean)
    }
}

* Program 17.3  IP weighted hazards
use `surv', clear
qui logit qsmk $X if time == 0
predict p_qsmk, pr
qui logit qsmk if time == 0
predict num, pr
gen sw = num/p_qsmk if qsmk == 1
replace sw = (1-num)/(1-p_qsmk) if qsmk == 0
psum ex17_3_sw sw
logit event qsmk qsmk#c.time qsmk#c.time#c.time c.time c.time#c.time [pweight=sw], cluster(seqn)
pex ex17_3_logit
drop if time != 0
expand 120 if time == 0
bysort seqn: replace time = _n - 1
expand 2, generate(interv)
replace qsmk = interv
predict pevent_k, pr
gen psurv_k = 1 - pevent_k
keep seqn time qsmk interv psurv_k
sort seqn interv time
gen _t = time + 1
gen double psurv = psurv_k if _t == 1
bysort seqn interv: replace psurv = psurv_k*psurv[_t-1] if _t > 1
qui summarize psurv if interv == 0 & time == 119
local s0 = r(mean)
psc ex17_3_s0 r(mean)
qui summarize psurv if interv == 1 & time == 119
psc ex17_3_s1 r(mean)
psc ex17_3_diff r(mean) - `s0'

* Bootstrap of the IP weighted survival
capture program drop survmeans
program define survmeans, rclass
    * newseqn time qsmk interv_b psurv_k in memory
    sort newseqn interv_b time
    qui by newseqn interv_b (time): gen double psurv = exp(sum(ln(psurv_k)))
    qui summarize psurv if time == 119 & interv_b == 0
    return scalar s0 = r(mean)
    qui summarize psurv if time == 119 & interv_b == 1
    return scalar s1 = r(mean)
end
import delimited using "$wif/boot_ch17_ipw.csv", clear
rename i newseqn
tempfile draws
save `draws'
tempname pf
tempfile res
postfile `pf' a0 a1 diff using `res'
forvalues r = 1/10 {
    qui use `draws', clear
    qui keep if rep == `r'
    qui joinby seqn using `surv'
    qui logit qsmk $X if time == 0
    qui predict p_qsmk, pr
    qui logit qsmk if time == 0
    qui predict num, pr
    qui gen sw = num/p_qsmk if qsmk == 1
    qui replace sw = (1-num)/(1-p_qsmk) if qsmk == 0
    qui logit event qsmk qsmk#c.time qsmk#c.time#c.time c.time c.time#c.time [pweight=sw], cluster(newseqn)
    qui drop if time != 0
    qui expand 120 if time == 0
    qui bysort newseqn: replace time = _n - 1
    qui expand 2, generate(interv_b)
    qui replace qsmk = interv_b
    qui predict pevent_k, pr
    qui gen psurv_k = 1 - pevent_k
    keep newseqn time qsmk interv_b psurv_k
    survmeans
    post `pf' (r(s0)) (r(s1)) (r(s1) - r(s0))
}
postclose `pf'
use `res', clear
foreach v in a0 a1 diff {
    qui summarize `v'
    psc ex17_3_boot_mean_`v' r(mean)
    psc ex17_3_boot_se_`v' r(sd)
}

* Program 17.4  Survival by the g-formula
use `surv', clear
logistic event qsmk qsmk#c.time qsmk#c.time#c.time time c.time#c.time $X, cluster(seqn)
pex ex17_4_logit
drop if time != 0
expand 120 if time == 0
bysort seqn: replace time = _n - 1
expand 2, generate(interv)
replace qsmk = interv
predict pevent_k, pr
gen psurv_k = 1 - pevent_k
predict double pevent_d, pr
gen double psurv_d = 1 - pevent_d
keep seqn time qsmk interv psurv_k psurv_d
sort seqn interv time
by seqn interv (time): gen double psurv = exp(sum(ln(psurv_k)))
qui summarize psurv if time == 119 & interv == 0
local s0 = r(mean)
psc ex17_4_s0 r(mean)
qui summarize psurv if time == 119 & interv == 1
psc ex17_4_s1 r(mean)
psc ex17_4_diff r(mean) - `s0'
* the same g-formula with the hazards in double precision (sp.gformula_survival)
sort seqn interv time
by seqn interv (time): gen double psurvd = exp(sum(ln(psurv_d)))
qui summarize psurvd if time == 119 & interv == 0
local s0 = r(mean)
psc ex17_4_gf_s0 r(mean)
qui summarize psurvd if time == 119 & interv == 1
psc ex17_4_gf_s1 r(mean)
psc ex17_4_gf_diff r(mean) - `s0'

import delimited using "$wif/boot_ch17_gf.csv", clear
rename i newseqn
tempfile draws2
save `draws2'
tempname pf2
tempfile res2
postfile `pf2' a0 a1 diff using `res2'
forvalues r = 1/10 {
    qui use `draws2', clear
    qui keep if rep == `r'
    qui joinby seqn using `surv'
    * the book's bootstrap program adds smkintensity82_71 to the model
    qui logistic event qsmk qsmk#c.time qsmk#c.time#c.time time c.time#c.time ///
        sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
        c.smkintensity82_71 c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71
    qui drop if time != 0
    qui expand 120 if time == 0
    qui bysort newseqn: replace time = _n - 1
    qui expand 2, generate(interv_b)
    qui replace qsmk = interv_b
    qui predict pevent_k, pr
    qui gen psurv_k = 1 - pevent_k
    keep newseqn time qsmk interv_b psurv_k
    survmeans
    post `pf2' (r(s0)) (r(s1)) (r(s1) - r(s0))
}
postclose `pf2'
use `res2', clear
foreach v in a0 a1 diff {
    qui summarize `v'
    psc ex17_4_boot_mean_`v' r(mean)
    psc ex17_4_boot_se_`v' r(sd)
}

* Program 17.5  Structural nested accelerated failure time model (g-estimation)
use "$wif/nhefs.dta", clear
gen survtime = .
replace survtime = (yrdth - 83)*12 + modth if death == 1
qui logistic qsmk sex race c.age##c.age i.education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs i.exercise i.active c.wt71##c.wt71
predict p_qsmk, pr
sort seqn
drop if survtime > 120 | survtime == .
psc ex17_5_n _N
mkmat qsmk p_qsmk survtime, matrix(unomat)
mata:
real scalar sumeef_est(real scalar psi, real matrix u)
{
    r = rows(u)
    T = u[,3]
    a = u[,1]
    th = ln(120 :/ T)
    if (psi >= 0) d = (a :== 0) :| ((a :== 1) :& (psi :<= th))
    else d = (a :== 1) :| ((a :== 0) :& (psi :> -th))
    S = d :* (a - u[,2])
    Sval = sum(S)
    S = S :- Sval/r
    sigma = cross(S, S)
    if (sigma == 0) sigma = 1e-16
    return(Sval * Sval / sigma)
}
void eef(todo, psi, u, v, g, H)
{
    v = sumeef_est(psi, u)
}
u = st_matrix("unomat")
S = optimize_init()
optimize_init_which(S, "min")
optimize_init_technique(S, "dfp 2 nr 25")
optimize_init_evaluator(S, &eef())
optimize_init_params(S, 0)
optimize_init_argument(S, 1, u)
optimize_init_evaluatortype(S, "d0")
psi1 = optimize(S)
obj = optimize_result_value(S)
st_numscalar("psi1", psi1)
st_numscalar("obj", obj)
grid = (-0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2)
for (j = 1; j <= cols(grid); j++) st_numscalar("g" + strofreal(j), sumeef_est(grid[j], u))
// confidence limits: where the objective crosses 3.84, searched on a fine grid
for (lo = psi1; sumeef_est(lo, u) < 3.84; lo = lo - 0.0001) {}
for (hi = psi1; sumeef_est(hi, u) < 3.84; hi = hi + 0.0001) {}
st_numscalar("psilo", lo)
st_numscalar("psihi", hi)
// the exact limits (sp.snaft): bisection between the last grid points
a = lo; b = lo + 0.0001
for (k = 1; k <= 100; k++) {
    m = (a + b)/2
    if (sumeef_est(m, u) >= 3.84) a = m
    else b = m
}
st_numscalar("cilo", b)
a = hi - 0.0001; b = hi
for (k = 1; k <= 100; k++) {
    m = (a + b)/2
    if (sumeef_est(m, u) >= 3.84) b = m
    else a = m
}
st_numscalar("cihi", a)
end
psc ex17_5_psi scalar(psi1)
psc ex17_5_obj scalar(obj)
forvalues j = 1/7 {
    psc ex17_5_grid`j' scalar(g`j')
}
psc ex17_5_lo scalar(psilo)
psc ex17_5_hi scalar(psihi)
psc ex17_5_ci_lo scalar(cilo)
psc ex17_5_ci_hi scalar(cihi)

parity_close
