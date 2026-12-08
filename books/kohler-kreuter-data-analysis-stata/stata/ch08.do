* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 8 -- Statistical inference: standard errors and confidence
* intervals, survey design, t tests, tests of proportions, chi-squared tests,
* and the Titanic data for causal inference.
clear all
do kk_setup.do
parity_open ch08

use "$dd/data1", clear
mvdecode income, mv(0=.c)
generate men = sex == 1
generate owner = renttype == 1 if !missing(renttype)

* mean ybirth; ci means income
mean ybirth
pex sec8_1_mean
ci means income
pnum sec8_1_ci mean r(mean) se r(se) lb r(lb) ub r(ub)

* survey design. One stratum has a single PSU: Stata's default
* (singleunit(missing)) reports no standard error, so the variants are shown.
svyset psu [pweight = xweights], strata(strata) singleunit(certainty)
svy: mean ybirth
pex sec8_2_svy_ybirth
svy: mean income
pex sec8_2_svy_income
svy: mean income, over(sex)
pex sec8_2_svy_over
svy: regress income men yedu
pex sec8_2_svy_reg
svyset psu [pweight = xweights], strata(strata) singleunit(centered)
svy: mean ybirth
pex sec8_2_svy_centered
svyset psu [pweight = xweights], strata(strata) singleunit(scaled)
svy: mean ybirth
pex sec8_2_svy_scaled

* t tests
ttest income, by(sex)
pnum sec8_3_ttest diff r(mu_1)-r(mu_2) se r(se) t r(t) df r(df_t) p r(p)
ttest income, by(sex) unequal
pnum sec8_3_ttest_uneq diff r(mu_1)-r(mu_2) se r(se) t r(t) df r(df_t) p r(p)
ttest ybirth == 1965
pnum sec8_3_ttest1 mean r(mu_1) se r(se) t r(t) p r(p)

* tests of proportions
prtest men == .5
pnum sec8_3_prtest1 p r(P_1) z r(z) pval 2*normal(-abs(r(z)))
prtest owner, by(sex)
pnum sec8_3_prtest2 p1 r(P_1) p2 r(P_2) z r(z) pval 2*normal(-abs(r(z)))

* chi-squared test: tabulate owner sex, chi2
quietly tabulate owner sex, chi2 lrchi2
pnum sec8_3_chi2 chi2 r(chi2) p r(p) lr r(chi2_lr)

* Titanic: survival by class and sex
use "$dd/titanic", clear
quietly tabulate class survived, chi2
pnum sec8_4_class_chi2 chi2 r(chi2) p r(p) N r(N)
forvalues c = 0/3 {
    quietly summarize survived if class == `c'
    pnum sec8_4_class_rate c`c' r(mean)
}
forvalues m = 0/1 {
    forvalues c = 0/3 {
        quietly summarize survived if men == `m' & class == `c' & adult == 1
        pnum sec8_4_men_class m`m'_c`c' r(mean)
    }
}
quietly summarize survived if adult == 0
pnum sec8_4_children rate r(mean) N r(N)

parity_close
