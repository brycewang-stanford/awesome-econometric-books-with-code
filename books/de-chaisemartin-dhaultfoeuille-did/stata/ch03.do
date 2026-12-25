* de Chaisemartin and D'Haultfoeuille, Chapter 3 with Moser and Voena (2012):
* compulsory licensing under the Trading with the Enemy Act (TWEA) and US
* patents, a classical (non-staggered) design.
* The authors' Solutions/Moser and Voena 2012/solution.do, "Chapter 3", with
* every number exported.
clear all
do dd_setup.do
parity_open ch03

use "$dd/moser_voena_didtextbook.dta", clear

*** 1) Static TWFE regression
xtreg patents twea i.year, fe i(subclass) cluster(subclass)
pvars ex3_1_xtreg twea
reghdfe patents twea, absorb(subclass year) cluster(subclass)
pvars ex3_1_reghdfe twea

*** 2) Equivalence between static TWFE regression and DID
reg patents treatmentgroup post twea, cluster(subclass)
pex ex3_2_did

*** 3) Testing randomized treatment
reg patents treatmentgroup if year<=1918, cluster(subclass)
pex ex3_3_random

*** 4) Event-study TWFE regression
reg patents i.year treatmentgroup reltimeminus* reltimeplus*, cluster(subclass)
pvars ex3_4_es reltimeminus1 reltimeminus2 reltimeminus3 reltimeminus4 reltimeminus5 reltimeminus6 ///
    reltimeminus7 reltimeminus8 reltimeminus9 reltimeminus10 reltimeminus11 reltimeminus12 ///
    reltimeminus13 reltimeminus14 reltimeminus15 reltimeminus16 reltimeminus17 reltimeminus18 ///
    reltimeplus1 reltimeplus2 reltimeplus3 reltimeplus4 reltimeplus5 reltimeplus6 reltimeplus7 ///
    reltimeplus8 reltimeplus9 reltimeplus10 reltimeplus11 reltimeplus12 reltimeplus13 reltimeplus14 ///
    reltimeplus15 reltimeplus16 reltimeplus17 reltimeplus18 reltimeplus19 reltimeplus20 reltimeplus21
test reltimeminus1 reltimeminus2 reltimeminus3 reltimeminus4 reltimeminus5 reltimeminus6 reltimeminus7 reltimeminus8 reltimeminus9 reltimeminus10 reltimeminus11 reltimeminus12 reltimeminus13 reltimeminus14 reltimeminus15 reltimeminus16 reltimeminus17 reltimeminus18
pnum ex3_4_pretest F r(F) p r(p)
* Condition number of the variance of the 18 pre-trend estimators
matrix V_pre=e(V)[42..59,42..59]
matrix symeigen X v=V_pre
pnum ex3_4_condition cond v[1,1]/v[1,18]
* sup-t test (simulated critical value; sotable18: see ch06.do)
set seed 1
sotable18, pnames(reltimeminus1 reltimeminus1 reltimeminus2 reltimeminus3 reltimeminus4 reltimeminus5 reltimeminus6 reltimeminus7 reltimeminus8 reltimeminus9 reltimeminus10 reltimeminus11 reltimeminus12 reltimeminus13 reltimeminus14 reltimeminus15 reltimeminus16 reltimeminus17 reltimeminus18)
psc ex3_4_supt_p r(p)
psc ex3_4_supt_crit r(c)
* Verifying "by hand" that event-study coefficients are simple DIDs
sum patents if year==1919&treatmentgroup==1
scalar m1=r(mean)
sum patents if year==1918&treatmentgroup==1
scalar m2=r(mean)
sum patents if year==1919&treatmentgroup==0
scalar m3=r(mean)
sum patents if year==1918&treatmentgroup==0
scalar m4=r(mean)
psc ex3_4_byhand m1-m2-(m3-m4)

*** 5) Event-study TWFE regression, without pre-trends estimates
reg patents i.yearpost treatmentgroup reltimeplus*, cluster(subclass)
pvars ex3_5_es_post reltimeplus1 reltimeplus2 reltimeplus3 reltimeplus4 reltimeplus5 reltimeplus6 reltimeplus7 ///
    reltimeplus8 reltimeplus9 reltimeplus10 reltimeplus11 reltimeplus12 reltimeplus13 reltimeplus14 ///
    reltimeplus15 reltimeplus16 reltimeplus17 reltimeplus18 reltimeplus19 reltimeplus20 reltimeplus21
* Numerically equivalent to Borusyak et al, Gardner, Liu et al
gen cohort=1919 if treatmentgroup==1
did_imputation patents subclass year cohort, horizons(0/20) autosample minn(0)
pbv ex3_5_bjs e(b) e(V), n(e(N))
* Numerically equivalent to having all year FEs in the regression
reg patents i.year treatmentgroup reltimeplus*, cluster(subclass)
pvars ex3_5_es_allyears reltimeplus1 reltimeplus2 reltimeplus3 reltimeplus4 reltimeplus5 reltimeplus6 reltimeplus7 ///
    reltimeplus8 reltimeplus9 reltimeplus10 reltimeplus11 reltimeplus12 reltimeplus13 reltimeplus14 ///
    reltimeplus15 reltimeplus16 reltimeplus17 reltimeplus18 reltimeplus19 reltimeplus20 reltimeplus21

*** 6) Linear pre-trends we could fail to detect
reghdfe patents reltimeminus* reltimeplus*, absorb(treatmentgroup year) cluster(subclass)
pvars ex3_6_es reltimeminus1 reltimeminus2 reltimeminus3 reltimeminus4 reltimeminus5 reltimeminus6
pretrends power 0.5, numpre(6)
* pretrends stops its root search at a tolerance of 1.2e-4: r(slope) is .0098335,
* where the power is .50043. The search goes on here from r(slope), with the same
* pre-test (|t| > 1.96) and the normal probability by quadrature.
scalar slope0 = r(slope)
mata:
V  = st_matrix("e(V)")[1..6, 1..6]
se = sqrt(diagonal(V))'
real scalar pretest_power(real scalar slope, real rowvector se, real matrix V)
{
    return(1 - mvnormalcvqp(-1.96 * se, 1.96 * se, slope * (-6, -5, -4, -3, -2, -1), vech(V)', 800))
}
a = st_numscalar("slope0")
b = .99 * a
fa = pretest_power(a, se, V) - .5
fb = pretest_power(b, se, V) - .5
while (abs(b - a) > 1e-12) {
    c = b - fb * (b - a) / (fb - fa)
    a = b
    fa = fb
    b = c
    fb = pretest_power(b, se, V) - .5
}
st_numscalar("slope", b)
end
psc ex3_6_slope slope

*** 7) The variance of the effect of having been exposed to treatment for 14 years
sdtest diffpatentswrt1918 if year==1932, by(treatmentgroup)
pnum ex3_7_sdtest sd_1 r(sd_1) sd_2 r(sd_2) F r(F) p r(p)
scalar sd_effects=r(sd_2)-r(sd_1)
psc ex3_7_sd_effects sd_effects
reg diffpatentswrt1918 treatmentgroup if year==1932
pex ex3_7_reg
pnum ex3_7_range lo _b[treatmentgroup]-1.96*sd_effects hi _b[treatmentgroup]+1.96*sd_effects

*** 8) Placebo test of the assumptions underlying the estimation of the variance of treatment effects
sdtest diffpatentswrt1918 if year==1904, by(treatmentgroup)
pnum ex3_8_sdtest_1904 sd_1 r(sd_1) sd_2 r(sd_2) F r(F) p r(p)
forvalue i=1900/1939{
    if `i'==1918 continue   // the outcome is the change since 1918: zero in 1918
    sdtest diffpatentswrt1918 if year==`i', by(treatmentgroup)
    pnum ex3_8_sdtest_all F`i' r(F) p`i' r(p)
}

parity_close
