* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 3 -- a review of statistics (ch03.do). The simulated draws are the
* ones ch03_review_of_statistics.py writes to $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch03

import delimited "$hk/sim/ch03_estimators.csv", asdouble clear
psum sec3_1_estimators est1 est2 fo
import delimited "$hk/sim/ch03_y.csv", asdouble clear
psum sec3_1_ls y
import delimited "$hk/sim/ch03_est3.csv", asdouble clear
psum sec3_2_noniid est3
import delimited "$hk/sim/ch03_prop.csv", asdouble clear
psum sec3_3_se mean_est se_est

import delimited "$hk/sim/ch03_act.csv", asdouble clear
quietly summarize s
scalar ybar = r(mean)
scalar se = sqrt(ybar*(1 - ybar)/100)
scalar t = (ybar - 0.1)/se
pnum sec3_3_ttest mean ybar se se t t p 2*normal(-abs(t)) crit invnormal(0.975)

import delimited "$hk/sim/ch03_tstats.csv", asdouble clear
psum sec3_3_tdist t

* 3.4 t.test(sampledata)
import delimited "$hk/sim/ch03_sampledata.csv", asdouble clear
ttest x == 0
pnum sec3_4_ttest mean r(mu_1) se r(se) t r(t) df r(df_t) p r(p) lo r(mu_1)-invttail(r(df_t),0.025)*r(se) hi r(mu_1)+invttail(r(df_t),0.025)*r(se)

* 3.5 t.test(sample_pop1, sample_pop2): Welch
import delimited "$hk/sim/ch03_two.csv", asdouble clear
ttest x1 == x2, unpaired unequal
scalar d = r(mu_1) - r(mu_2)
pnum sec3_5_welch diff d se r(se) t r(t) df r(df_t) p r(p) lo d-invttail(r(df_t),0.025)*r(se) hi d+invttail(r(df_t),0.025)*r(se)

* 3.6 the gender gap
import excel "$hk/cps_ch3.xlsx", firstrow clear
foreach y in 1992 1996 2000 2004 2008 {
    quietly ttest ahe08 if year == `y', by(a_sex) unequal
    scalar gap = r(mu_1) - r(mu_2)
    pnum sec3_6_gap_`y' Y_bar_m r(mu_1) s_m r(sd_1) n_m r(N_1) Y_bar_f r(mu_2) s_f r(sd_2) n_f r(N_2) gap gap gap_se r(se) ci_l gap-1.96*r(se) ci_u gap+1.96*r(se)
}

* 3.7 covariance and correlation
import delimited "$hk/sim/ch03_xy.csv", asdouble clear
quietly correlate x y, covariance
scalar C = r(cov_12)
quietly summarize x
scalar sx = r(sd)
quietly summarize y
scalar sy = r(sd)
quietly correlate x y
pnum sec3_7_cov cov C cor r(rho) cor2 C/(sx*sy)

import delimited "$hk/sim/ch03_four.csv", asdouble clear
forvalues k = 1/4 {
    quietly correlate x y if set == `k'
    scalar r`k' = r(rho)
}
pnum sec3_7_four cor1 r1 cor2 r2 cor3 r3 cor4 r4

parity_close
