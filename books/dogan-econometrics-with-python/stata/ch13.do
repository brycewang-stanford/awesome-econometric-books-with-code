* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 13 --
* review of statistics (ch13.do). The simulated samples are the ones the
* Python script writes to $dg/sim (run ch13_statistics.py first), except the
* coverage experiment of Table 13.1, which Stata draws itself.
clear all
do dg_setup.do
parity_open ch13

* Example 13.3: four estimators of m from three chi2(3) draws
import delimited "$dg/sim/ch13_estimators.csv", asdouble clear
gen m1 = y1
gen m2 = (y1 + y2)/2
gen m3 = (y1 + 2*y2)/3
gen m4 = (y1 + y2 + y3)/3
psum sec13_1_estimators m1 m2 m3 m4

* Example 13.4: sample variances of chi2(4) samples
import delimited "$dg/sim/ch13_variance.csv", asdouble clear
collapse (sd) s = y, by(n rep)
gen v = s^2
keep n rep v
reshape wide v, i(rep) j(n)
psum sec13_2_variance v30 v100 v200 v500

* Examples 13.6 and 13.7
pnum sec13_3_tests left_critical invnormal(0.025) right_critical invnormal(0.975) p_value 2*normal(-2)

* Table 13.1: coverage of Ybar +/- 1.96 SE (Stata's own draws)
set seed 42
mata:
real scalar coverage(string scalar dist, real scalar n, real scalar mu)
{
    real scalar j, cp, xbar, s
    real colvector x
    cp = 0
    for (j = 1; j <= 5000; j++) {
        if (dist == "normal") x = rnormal(n, 1, 0, 1)
        else if (dist == "chi2") x = rchi2(n, 1, 3)
        else x = runiform(n, 1)
        xbar = mean(x)
        s = sqrt(variance(x))
        cp = cp + ((xbar - 1.96*s/sqrt(n) < mu) & (mu < xbar + 1.96*s/sqrt(n)))
    }
    return(cp/5000)
}
end
foreach d in normal chi2 uniform {
    if "`d'" == "normal" local mu 0
    if "`d'" == "chi2" local mu 3
    if "`d'" == "uniform" local mu 0.5
    foreach n in 30 100 500 {
        mata: st_numscalar("cov", coverage("`d'", `n', `mu'))
        psc sec13_4_cover_`d'_`n' cov
    }
}

* Table 13.2: the gender gap in earnings of college graduates
import excel "$dg/CPS96_15.xlsx", firstrow clear
keep if bachelor == 1
foreach y in 1996 2015 {
    ttest ahe if year == `y', by(female) unequal
    scalar GAP = r(mu_1) - r(mu_2)
    scalar SE = r(se)
    pnum sec13_5_gap_`y' Y_bar_m r(mu_1) s_m r(sd_1) n_m r(N_1) Y_bar_w r(mu_2) s_w r(sd_2) n_w r(N_2) gap GAP se SE ci_l GAP-1.96*SE ci_u GAP+1.96*SE t r(t) df r(df_t) p r(p)
}

* Example 13.8: X = 1.5 + 0.5 Z
import delimited "$dg/sim/ch13_xz.csv", asdouble clear
gen x = 1.5 + 0.5*z
quietly correlate x z, covariance
scalar C = r(cov_12)
quietly correlate x z
pnum sec13_6_xz cov C corr r(rho)

* Figure 13.6: four hypothetical data sets
import delimited "$dg/sim/ch13_four.csv", asdouble clear
forvalues k = 1/4 {
    quietly correlate x y if set == `k'
    scalar R`k' = r(rho)
}
pnum sec13_7_corr corr1 R1 corr2 R2 corr3 R3 corr4 R4

parity_close
