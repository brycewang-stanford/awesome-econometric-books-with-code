* Wooldridge, Introductory Econometrics (7e), Chapter 17 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch17.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch17

* Example 17.1: LPM, logit, probit for inlf
bcuse mroz, clear nodesc
regress inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6, vce(robust)
pex ex17_1_lpm

logit inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6
pex ex17_1_logit
psc ex17_1_ll_logit e(ll)
psc ex17_1_r2p_logit e(r2_p)
* APEs with the quadratic handled by factor-variable notation
logit inlf nwifeinc educ c.exper##c.exper age kidslt6 kidsge6
margins, dydx(*) post
psc ex17_1_ape_logit_educ _b[educ]
psc ex17_1_ape_logit_exper _b[exper]
psc ex17_1_ape_logit_kidslt6 _b[kidslt6]

probit inlf nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6
pex ex17_1_probit
psc ex17_1_ll_probit e(ll)
psc ex17_1_r2p_probit e(r2_p)
probit inlf nwifeinc educ c.exper##c.exper age kidslt6 kidsge6
margins, dydx(*) post
psc ex17_1_ape_probit_educ _b[educ]
psc ex17_1_ape_probit_exper _b[exper]
psc ex17_1_ape_probit_kidslt6 _b[kidslt6]
psc ex17_1_ape_probit_kidslt6_se _se[kidslt6]
probit inlf nwifeinc educ c.exper##c.exper age kidslt6 kidsge6
margins, dydx(*) atmeans post
psc ex17_1_pea_probit_educ _b[educ]
psc ex17_1_pea_probit_kidslt6 _b[kidslt6]

* Example 17.2: Tobit for annual hours
regress hours nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6
pex ex17_2_ols
tobit hours nwifeinc educ exper c.exper#c.exper age kidslt6 kidsge6, ll(0)
pex ex17_2_tobit
psc ex17_2_sigma sqrt(_b[/var(e.hours)])
tobit hours nwifeinc educ c.exper##c.exper age kidslt6 kidsge6, ll(0)
margins, dydx(*) predict(ystar(0,.)) post
psc ex17_2_ape_educ _b[educ]
psc ex17_2_ape_kidslt6 _b[kidslt6]

* Example 17.3: Poisson for number of arrests
bcuse crime1, clear nodesc
poisson narr86 pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60
pex ex17_3
glm narr86 pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60, ///
    family(poisson) link(log) scale(x2)
pex ex17_3_qmle
psc ex17_3_ratio sqrt(e(dispers_p))
poisson narr86 pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60, vce(robust)
pex ex17_3_robust

* Example 17.4: censored normal regression for recidivism duration
bcuse recid, clear nodesc
gen ub = ldurat if cens == 0
intreg ldurat ub workprg priors tserved felon alcohol drugs black married educ age
pex ex17_4
psc ex17_4_sigma exp(_b[/lnsigma])

* Example 17.5: Heckit wage offer equation
bcuse mroz, clear nodesc
regress lwage educ exper expersq
pex ex17_5_ols
heckman lwage educ exper expersq, ///
    select(inlf = nwifeinc educ exper expersq age kidslt6 kidsge6) twostep
pex ex17_5
psc ex17_5_lambda _b[/mills:lambda]
psc ex17_5_lambda_se _se[/mills:lambda]
heckman lwage educ exper expersq, ///
    select(inlf = nwifeinc educ exper expersq age kidslt6 kidsge6)
psc ex17_5_mle_educ _b[lwage:educ]
psc ex17_5_mle_educ_se _se[lwage:educ]
psc ex17_5_mle_rho e(rho)
psc ex17_5_mle_sigma e(sigma)

* Section 17.3: truncated regression (illustration)
truncreg hours nwifeinc educ exper expersq age kidslt6 kidsge6 if hours > 0, ll(0)
pex sec17_3_truncreg

parity_close
