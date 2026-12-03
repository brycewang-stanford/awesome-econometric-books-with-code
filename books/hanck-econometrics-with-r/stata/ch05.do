* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 5 -- tests and confidence intervals in the simple regression model
* (ch05.do). The simulated data are the ones ch05_hypothesis_tests_slr.py
* writes to $hk/sim (run it first); the Monte Carlo study of Section 5.4
* draws its own random numbers.
clear all
do hk_setup.do
parity_open ch05

import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2

* 5.1
regress score STR
pex sec5_1_lm
pnum sec5_1_p df e(df_r) p_t 2*t(418,-4.751327) p_norm 2*normal(-4.751327) t_STR _b[STR]/_se[STR] p_STR 2*ttail(e(df_r),abs(_b[STR]/_se[STR]))

* 5.2 confidence intervals
matrix T = r(table)
pnum sec5_2_confint lo_cons T[5,2] hi_cons T[6,2] lo_STR T[5,1] hi_STR T[6,1] lo_hand _b[STR]-invttail(e(df_r),0.025)*_se[STR] hi_hand _b[STR]+invttail(e(df_r),0.025)*_se[STR]

* 5.3 a binary regressor
gen byte D = STR < 20
regress score D
pex sec5_3_dummy
matrix T = r(table)
pnum sec5_3_confint lo_cons T[5,2] hi_cons T[6,2] lo_D T[5,1] hi_D T[6,1]

* 5.4 robust standard errors
regress score STR, vce(robust)
pex sec5_4_hc1

preserve
import delimited "$hk/sim/ch05_ci_sample.csv", asdouble clear
quietly summarize y
pnum sec5_2_ci_known lower r(mean)-1.96*5/10 upper r(mean)+1.96*5/10
import delimited "$hk/sim/ch05_ci_draws.csv", asdouble clear
mata: m = rowsum(st_data(., .))/100
mata: st_numscalar("cov", mean(((m :- 1.96*5/10) :<= 5) :& (5 :<= (m :+ 1.96*5/10))))
psc sec5_2_coverage cov

import delimited "$hk/sim/ch05_het.csv", asdouble clear
regress y x
pex sec5_4_het

import delimited "$hk/CPSSWEducation.csv", asdouble clear
regress earnings education
pex sec5_4_labor
matrix T = r(table)
quietly summarize education
pnum sec5_4_labor_ci lo_cons T[5,2] hi_cons T[6,2] lo_educ T[5,1] hi_educ T[6,1] SER e(rmse) se_hand sqrt(e(rmse)^2/((r(N)-1)*r(Var)))

import delimited "$hk/sim/ch05_lh.csv", asdouble case(preserve) clear
regress Y X
test X = 1
scalar F1 = r(F)
scalar p1 = r(p)
regress Y X, vce(robust)
test X = 1
pnum sec5_4_lh F F1 p p1 F_hc1 r(F) p_hc1 r(p)
restore

* 5.4 Monte Carlo: 10,000 samples of 1,000, Stata's own draws
set seed 905
mata:
X = (1::1000); n = 1000
xc = X :- mean(X)
crit = invF(1, n - 2, 0.95)
rej = J(10000, 2, 0)
for (i = 1; i <= 10000; i++) {
    y = rnormal(1, 1, X, 0.6*X)
    b1 = sum(xc :* (y :- mean(y)))/sum(xc:^2)
    u = y :- mean(y) :- b1*xc
    se = sqrt(sum(u:^2)/(n - 2)/sum(xc:^2))
    serob = sqrt(n/(n - 2)*sum(xc:^2 :* u:^2))/sum(xc:^2)
    rej[i, .] = (((b1 - 1)/se)^2 > crit, ((b1 - 1)/serob)^2 > crit)
}
st_numscalar("r1", mean(rej[., 1]))
st_numscalar("r2", mean(rej[., 2]))
end
psc sec5_4_mc_t r1
psc sec5_4_mc_trob r2

parity_close
