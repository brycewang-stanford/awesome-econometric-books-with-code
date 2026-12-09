* Microeconometrics Using Stata (2nd ed.), Chapter 6: linear regression with
* correlated errors -- Stata reference run of mus206glscluster.do. The
* bootstrap rows are left out (Stata and NumPy resample differently).
clear all
do mus_setup.do
parity_open ch06

* 6.3  Heteroskedastic errors: simulated data, FGLS
import delimited using "$mus/sim_ch06_het.csv", clear asdouble
replace x2 = 5*x2
replace x3 = 5*x3
replace e = 5*e
generate double u = sqrt(exp(-1+0.2*x2))*e
generate double y = 1 + 1*x2 + 1*x3 + u
regress y x2 x3
pex sec6_3_ols
regress y x2 x3, vce(robust)
pex sec6_3_robust
qui regress y x2 x3
estat hettest x2, iid
psc sec6_3_bp_x2 r(chi2)
estat hettest x3, iid
psc sec6_3_bp_x3 r(chi2)
estat hettest x2 x3, iid
psc sec6_3_bp r(chi2)
predict double uhat, resid
generate double uhatsq = uhat^2
nl (uhatsq = exp({xb: x2}+{b0})), nolog
pall sec6_3_nl
predict double varu, yhat
regress y x2 x3 [aweight=1/varu]
pex sec6_3_fgls
regress y x2 x3 [aweight=1/varu], vce(robust)
pex sec6_3_fgls_robust

* 6.4  Cluster-robust standard errors: pharmacy visits in Vietnam
use "$mus/mus206vlss", clear
drop if lnhhexp > 2.579681 & lnhhexp < 2.579683
drop if missing(lnhhexp)
egen hh = group(lnhhexp)
regress pharvis lnhhexp illness
pex sec6_4_ols
regress pharvis lnhhexp illness, vce(robust)
pex sec6_4_robust
regress pharvis lnhhexp illness, vce(cluster hh)
pex sec6_4_cluster_hh
regress pharvis lnhhexp illness, vce(cluster commune)
pex sec6_4_cluster_commune
loneway lnhhexp commune
psc sec6_4_rho_x r(rho)
qui regress pharvis lnhhexp illness
predict uhat, resid
loneway uhat commune
psc sec6_4_rho_u r(rho)
vcemway regress pharvis lnhhexp illness, cluster(commune illdays)
pex sec6_4_twoway
vcemway regress pharvis lnhhexp illness, cluster(commune illdays) vmcfactor(minimum)
pex sec6_4_twoway_min

* 6.5  Panel estimators of the cluster model: PA, RE, FE
xtset hh
xtreg pharvis lnhhexp illness, pa corr(exchangeable) vce(robust)
pex sec6_5_pa
xtreg pharvis lnhhexp illness, re
pex sec6_5_re
xtreg pharvis lnhhexp illness, re vce(cluster hh)
pex sec6_5_re_cluster
xtreg pharvis lnhhexp illness, re vce(cluster commune)
pex sec6_5_re_commune
xtreg pharvis lnhhexp illness, fe
pex sec6_5_fe
xtreg pharvis lnhhexp illness, fe vce(cluster hh)
pex sec6_5_fe_cluster
xtreg pharvis lnhhexp illness, fe vce(cluster commune)
pex sec6_5_fe_commune
sort hh
by hh: egen avelnhhexp = mean(lnhhexp)
by hh: egen aveillness = mean(illness)
xtreg pharvis avelnhhexp aveillness lnhhexp illness, re vce(cluster hh)
pex sec6_5_mundlak

* 6.6  Mixed (multilevel) models, maximum likelihood
mixed pharvis lnhhexp illness || hh: , mle
pex sec6_6_mixed
psc sec6_6_mixed_ll e(ll)
mixed pharvis lnhhexp illness || hh: , reml
pex sec6_6_reml
mixed pharvis lnhhexp illness || hh: illness, mle covar(unstructured) difficult
pex sec6_6_slope
psc sec6_6_slope_ll e(ll)
mixed pharvis lnhhexp illness || commune: || hh:, mle difficult
pex sec6_6_3level
psc sec6_6_3level_ll e(ll)
mixed pharvis lnhhexp illness || hh: , mle vce(robust)
pex sec6_6_mixed_rob
mixed pharvis lnhhexp illness || hh: , mle vce(cluster hh)
pex sec6_6_mixed_hh
mixed pharvis lnhhexp illness || hh: , mle vce(cluster commune)
pex sec6_6_mixed_comm
mixed pharvis lnhhexp illness || _all: R.illness || commune: , mle difficult
pex sec6_6_crossed
psc sec6_6_crossed_ll e(ll)

* 6.7  Systems: seemingly unrelated regressions
use "$mus/mus206mepssur", clear
sureg (ldrugexp age age2 actlim totchr medicaid private) ///
      (ltotothr age age2 educyr actlim totchr private), corr
pex sec6_7_sur_drug, eq(ldrugexp)
pex sec6_7_sur_other, eq(ltotothr)
test age age2
psc sec6_7_sur_test_both r(chi2)
test [ldrugexp]age [ldrugexp]age2
psc sec6_7_sur_test_drug r(chi2)
test [ldrugexp]private = [ltotothr]private
psc sec6_7_sur_test_private r(chi2)
constraint 1 [ldrugexp]private = [ltotothr]private
sureg (ldrugexp age age2 actlim totchr medicaid private) ///
      (ltotothr age age2 educyr actlim totchr private), constraints(1)
pex sec6_7_sur_cns_drug, eq(ldrugexp)
pex sec6_7_sur_cns_other, eq(ltotothr)
qui regress ldrugexp age age2 actlim totchr medicaid private
estimates store DRUG
qui regress ltotothr age age2 educyr actlim totchr private
estimates store OTHER
suest DRUG OTHER
test _b[DRUG_mean:private] = _b[OTHER_mean:private]
psc sec6_7_suest r(chi2)
suest DRUG OTHER, vce(cluster age)
test _b[DRUG_mean:private] = _b[OTHER_mean:private]
psc sec6_7_suest_cluster r(chi2)

* 6.8  Survey data: NHANES II
use "$mus/mus206nhanes", clear
qui keep if age >= 21 & age <= 65
svyset psu [pweight=finalwgt], strata(strata)
svy: mean hgb
psc sec6_8_svymean _b[hgb]
psc sec6_8_svymean_se _se[hgb]
svy: regress hgb age female
pex sec6_8_svyreg
generate uniqpsu = 2*strata + psu
regress hgb age female [pweight=finalwgt], vce(cluster uniqpsu)
pex sec6_8_cluster
regress hgb age female
pex sec6_8_ols
parity_close
