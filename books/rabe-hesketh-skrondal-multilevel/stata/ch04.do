* Chapter 4 -- Random-coefficient models (inner-London schools)
* Reference run for ch04_random_coefficient.py; after the book's ch4.do.
* The book fits mixed with vce(robust): run with and without it.
do rh_setup
parity_open ch04
use "$ml/gcse", clear

* 4.4 Separate regressions per school
regress gcse lrt if school==1
pex sec4_4_school1
preserve
egen num = count(gcse), by(school)
statsby inter=_b[_cons] slope=_b[lrt], by(school) clear: regress gcse lrt if num>4
correlate inter slope, covariance
pnum sec4_4_ols_cov var_inter r(Var_1) var_slope r(Var_2) cov r(cov_12)
summarize inter
pnum sec4_4_ols_mean inter r(mean) slope_n r(N)
restore

* 4.5 Random-intercept and random-coefficient models
mixed gcse lrt || school:, mle
pex sec4_5_ri
pvc sec4_5_ri_vc
estimates store ri
mixed gcse lrt || school: lrt, covariance(unstructured) mle
pex sec4_5_rc
pvc sec4_5_rc_vc
pnum sec4_5_rc_ll ll e(ll)
estimates store rc
lrtest ri rc
pnum sec4_5_lrtest chi2 r(chi2) df r(df)
mixed gcse lrt || school:, mle vce(robust)
pex sec4_5_ri_robust
mixed gcse lrt || school: lrt, covariance(unstructured) mle vce(robust)
pex sec4_5_rc_robust
mixed gcse lrt || school: lrt, covariance(unstructured) reml
pex sec4_8_rc_reml
pvc sec4_8_rc_reml_vc

* 4.9 Cross-level interaction: school gender
generate boys = schgend==2
generate girls = schgend==3
generate boys_lrt = boys*lrt
generate girls_lrt = girls*lrt
mixed gcse boys girls lrt boys_lrt girls_lrt || school: lrt, covariance(unstructured) mle
pex sec4_9_schgend
pvc sec4_9_schgend_vc
mixed gcse i.schgend##c.lrt || school: lrt, covariance(unstructured) mle vce(robust)
pex sec4_9_schgend_robust

parity_close
