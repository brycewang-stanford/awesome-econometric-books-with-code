* Cameron, Analysis of Economics Data (2022)
* Chapter 16 -- checking the model and data (aed_ch16.do).
* Before this do-file: python ch16_checking_model.py (writes the random draws
* e, u0, x to $dd/csv/ch16_draws.csv; the book draws them in Stata).
clear all
do aed_setup.do
parity_open ch16

* --- 16.1-16.2 multicollinearity
use "$dd/AED_EARNINGS_COMPLETE.DTA", clear
regress earnings age education, vce(robust)
pex sec16_1_base
regress earnings age education agebyeduc, vce(robust)
pex sec16_1_inter
test age agebyeduc
ptest sec16_1_test_age F
test education agebyeduc
ptest sec16_1_test_educ F
correlate agebyeduc age education
matrix C = r(C)
pnum sec16_1_corr r21 C[2,1] r31 C[3,1] r32 C[3,2]
regress agebyeduc age education
pex sec16_1_aux
pfit sec16_1_aux_fit

* --- 16.5 simulated data (draws from Python, recursions as in the book)
import delimited using "$dd/csv/ch16_draws.csv", clear asdouble
generate double u = u0
replace u = 0.8*u[_n-1] + e in 2/1000
generate double y1 = 1 + 2*x + u
generate double y2 = 0
replace y2 = 1 + 0.6*y2[_n-1] + 2*x + e in 2/1000
generate double y3 = 0
replace y3 = 1 + 0.6*y3[_n-1] + 2*x + u in 2/1000
psumm sec16_5_summ t e u x y1 y2 y3
tsset t
foreach v in e u y1 y3 {
    pcorrgram sec16_5_corrgram_`v' `v' 10
}
regress y1 x, vce(robust)
pex sec16_5_y1_rob
predict double u1hat, resid
pcorrgram sec16_5_corrgram_u1hat u1hat 10
newey y1 x, lag(10)
pex sec16_5_y1_hac
regress y2 l.y2 x, vce(robust)
pex sec16_5_y2_rob
predict double u2hat, resid
pcorrgram sec16_5_corrgram_u2hat u2hat 10
newey y2 l.y2 x, lag(10)
pex sec16_5_y2_hac
regress y3 l.y3 x, vce(robust)
pex sec16_5_y3_rob
predict double u3hat, resid
pcorrgram sec16_5_corrgram_u3hat u3hat 10
newey y3 l.y3 x, lag(10)
pex sec16_5_y3_hac

* --- 16.7 democracy and growth
use "$dd/AED_DEMOCRACY.DTA", clear
local V democracy growth constraint indcent catholic muslim protestant other
psumm sec16_7_summ `V'
correlate `V'
matrix C = r(C)
forvalues i = 2/8 {
    forvalues j = 1/`=`i'-1' {
        pnum sec16_7_corr r`i'_`j' C[`i',`j']
    }
}
local X growth constraint indcent catholic muslim protestant
regress democracy growth
pex sec16_7_biv
regress democracy growth, vce(robust)
pex sec16_7_biv_rob
regress democracy `X'
pex sec16_7_mult
regress democracy `X', vce(robust)
pex sec16_7_mult_rob

* --- 16.8 diagnostics
quietly regress democracy `X'
predict double yhat
predict double uhat, resid
generate double prgrowth = _b[growth]*growth + uhat
psumm sec16_8_pred yhat prgrowth
quietly summarize uhat
pnum sec16_8_uhat sd r(sd) min r(min) max r(max)
quietly regress democracy constraint indcent catholic muslim protestant
predict double uhat1democ, resid
quietly regress growth constraint indcent catholic muslim protestant
predict double uhat1growth, resid
regress uhat1democ uhat1growth
pex sec16_8_av

quietly regress democracy `X'
predict double dfits, dfits
summarize dfits, detail
pnum sec16_8_dfits N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
pnum sec16_8_dfits p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90)
pnum sec16_8_dfits p95 r(p95) p99 r(p99) sum r(sum) min r(min) max r(max)
scalar threshold = 2*sqrt((e(df_m)+1)/e(N))
quietly summarize dfits if abs(dfits) > threshold
pnum sec16_8_dfits_large threshold threshold count r(N) mean r(mean)
list country dfits democracy growth if abs(dfits) > threshold, clean
regress democracy `X', vce(robust)
pex sec16_8_all
pfit sec16_8_all_fit
regress democracy `X' if abs(dfits) < threshold, vce(robust)
pex sec16_8_some
pfit sec16_8_some_fit

quietly regress democracy `X'
predict double dfbgrowth, dfbeta(growth)
summarize dfbgrowth, detail
pnum sec16_8_dfbeta N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
pnum sec16_8_dfbeta p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90)
pnum sec16_8_dfbeta p95 r(p95) p99 r(p99) sum r(sum) min r(min) max r(max)
scalar threshold = 2*sqrt(1/e(N))
quietly count if abs(dfbgrowth) > threshold
pnum sec16_8_dfbeta_large threshold threshold count r(N)
regress democracy `X' if abs(dfbgrowth) < threshold, vce(robust)
pex sec16_8_some_dfbeta
pfit sec16_8_some_dfbeta_fit

parity_close
