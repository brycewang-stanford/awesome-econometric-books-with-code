* Wodtke and Zhou, Causal Mediation Analysis, Chapter 6 (multiply robust and
* debiased machine-learning estimators). Reference run for
* ch06_ml_mediation.py: the RA, IPW and DR estimators of the ATE of Table 6.1,
* as the book's programs (regimp, ipwate, drate in
* original/code/ch6/table_6-1) compute them, without the bootstrap, and
* Stata's teffects. The forest DML estimator and Tables 6.2-6.5 are not run
* (no StatsPAI counterpart; see the README).
clear all
do cma_setup.do
parity_open ch06
global D att22
global Y std_cesd_age40

use "$data/nlsy79BK_ed2.dta", clear
dropmiss cesd_age40 att22 ever_unemp_age3539 log_faminc_adj_age3539 $C
egen std_cesd_age40 = std(cesd_age40)

* ---- regimp: regression imputation (pooled outcome model) -----------------
quietly regress $Y $D $C
tempvar dorig y0 y1
gen double `dorig' = $D
replace $D = 0
predict double `y0', xb
replace $D = 1
predict double `y1', xb
replace $D = `dorig'
quietly summarize `y0'
scalar psi0 = r(mean)
quietly summarize `y1'
scalar psi1 = r(mean)
pnum ex6_1_ra psi0 psi0 psi1 psi1 ATE psi1-psi0

* ---- ipwate: IPW, weights censored at the 1st/99th centiles within arm ----
quietly logit $D $C
tempvar ph w wc
predict double `ph', pr
gen double `w' = ($D/`ph') + ((1-$D)/(1-`ph'))
gen double `wc' = `w'
forval d = 0/1 {
    quietly centile `wc' if $D == `d', c(1 99)
    quietly replace `wc' = r(c_1) if `wc' < r(c_1) & $D == `d'
    quietly replace `wc' = r(c_2) if `wc' > r(c_2) & $D == `d'
}
quietly regress $Y $D [pw=`wc']
pnum ex6_1_ipw_censored psi0 _b[_cons] psi1 _b[_cons]+_b[$D] ATE _b[$D]

* ---- drate: AIPW with the pooled outcome model and censored weights -------
quietly regress $Y $D $C
tempvar res z0 z1 dr0 dr1
predict double `res', resid
replace $D = 0
predict double `z0', xb
replace $D = 1
predict double `z1', xb
replace $D = `dorig'
gen double `dr0' = `z0' + `wc'*`res'*(1-$D)
gen double `dr1' = `z1' + `wc'*`res'*$D
quietly summarize `dr0'
scalar psi0 = r(mean)
quietly summarize `dr1'
scalar psi1 = r(mean)
pnum ex6_1_dr_censored psi0 psi0 psi1 psi1 ATE psi1-psi0

* ---- teffects: the textbook RA/IPW/AIPW estimators (uncensored) -----------
teffects ra ($Y $C) ($D)
pnum ex6_1_teffects_ra ATE _b[ATE:r1vs0.$D] POmean0 _b[POmean:0.$D]
teffects ipw ($Y) ($D $C)
pnum ex6_1_teffects_ipw ATE _b[ATE:r1vs0.$D]
teffects aipw ($Y $C) ($D $C)
pnum ex6_1_teffects_aipw ATE _b[ATE:r1vs0.$D] POmean0 _b[POmean:0.$D]
display _N

parity_close
