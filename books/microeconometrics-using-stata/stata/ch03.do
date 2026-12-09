* Cameron and Trivedi, Microeconometrics Using Stata (2nd ed.), Chapter 3:
* linear regression basics -- Stata reference run of mus203reg.do. Factor
* variables are listed as patsy orders them (categorical terms first,
* products last).
clear all
do mus_setup.do
parity_open ch03
use "$mus/mus203mepsmedexp", clear

* 3.2  Data summary
psum sec3_2_sum totexp ltotexp posexp suppins phylim actlim totchr age female income
correlate ltotexp suppins phylim actlim totchr age female income
psc sec3_2_corr_suppins r(C)[1,2]

* 3.4  OLS with robust standard errors; restrictions and tests
regress ltotexp suppins phylim actlim totchr age female income, vce(robust)
pex sec3_4_ols
test phylim = actlim
psc sec3_4_f1 r(F)
test phylim actlim totchr
psc sec3_4_f3 r(F)
constraint 1 phylim = actlim
cnsreg ltotexp suppins phylim actlim totchr age female income, constraints(1) vce(robust)
pex sec3_4_cnsreg
regress ltotexp suppins phylim actlim totchr age female educyr, vce(robust)
pex sec3_4_educ

* 3.5  Factor variables
regress ltotexp i.famsze suppins phylim actlim totchr age female c.income c.income#i.famsze, vce(robust)
pex sec3_5_famsze
testparm i.famsze c.income#i.famsze
psc sec3_5_f r(F)
regress ltotexp i.suppins i.phylim i.actlim c.totchr c.age i.female c.income c.age#c.age i.female#c.income, vce(robust)
pex sec3_5_inter
margins, dydx(suppins phylim actlim totchr age female income)
pmg sec3_5_ame

* 3.6  Cluster-robust standard errors; tests of a mean
regress ltotexp suppins phylim actlim totchr age female income, vce(cluster age)
pex sec3_6_cluster
ttest totexp = 7500
psc sec3_6_ttest r(t)
ttest totexp, by(suppins) unequal
psc sec3_6_ttest_unequal r(t)
regress totexp suppins, vce(robust)
pex sec3_6_diff

* 3.7  Diagnostics: DFITS, robust and quantile regression, specification tests
qui regress ltotexp suppins phylim actlim totchr age female income
predict dfits, dfits
psum sec3_7_dfits dfits
rreg ltotexp suppins phylim actlim totchr age female income
pex sec3_7_rreg
qreg ltotexp suppins phylim actlim totchr age female income, vce(robust)
pex sec3_7_qreg
rreg totexp suppins phylim actlim totchr age female income if totexp > 0
pex sec3_7_rreg_level
qui regress ltotexp suppins phylim actlim totchr age female income, vce(robust)
estat ovtest
psc sec3_7_ovtest r(F)
qui regress ltotexp suppins phylim actlim totchr age female income
estat hettest, iid
psc sec3_7_hettest_fitted r(chi2)
estat hettest suppins phylim actlim totchr age female income, iid
psc sec3_7_hettest_x r(chi2)
estat imtest
psc sec3_7_imtest_h r(chi2_h)
psc sec3_7_imtest_s r(chi2_s)
psc sec3_7_imtest_k r(chi2_k)
boxcox totexp suppins phylim actlim totchr age female income if totexp > 0, nolog
psc sec3_7_boxcox_theta _b[theta:_cons]

* 3.7  A misspecified model (simulated: y = exp(1 + 0.25x + 4x^2) + u)
import delimited using "$mus/sim_ch03_misspec.csv", clear asdouble
generate y = exp(1 + 0.25*x + 4*x^2) + u
generate xsq = x^2
regress y x xsq
pex sec3_7_sim
estat hettest
psc sec3_7_sim_hettest r(chi2)
estat ovtest
psc sec3_7_sim_ovtest r(F)

* 3.8  Weighted regression
use "$mus/mus203mepsmedexp", clear
generate swght = totchr^2 + 0.5
mean totexp [pweight=swght]
psc sec3_8_mean _b[totexp]
psc sec3_8_mean_se _se[totexp]
regress totexp suppins phylim actlim totchr age female income [pweight=swght]
pex sec3_8_wls

* 3.9  OLS with robust standard errors in Mata (positive expenditures)
keep if totexp > 0
regress ltotexp suppins phylim actlim totchr age female income, vce(robust)
pex sec3_9_mata
parity_close
