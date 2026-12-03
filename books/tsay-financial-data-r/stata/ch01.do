* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 1 (ch01.do).
clear all
do ts_setup.do
parity_open ch01

* 1.4 daily simple returns of 3M
import delimited using "$csv/d-mmm-0111.csv", clear asdouble
psumd sec1_4_summ rtn
ttest rtn == 0
pnum sec1_4_ttest mean r(mu_1) se r(se) t r(t) p r(p)
quietly summarize rtn, detail
local T = r(N)
local t3 = r(skewness)/sqrt(6/`T')
local t4 = (r(kurtosis)-3)/sqrt(24/`T')
local jb = `t3'^2 + `t4'^2
pnum sec1_4_tests t3 `t3' p3 2*normal(-abs(`t3')) t4 `t4' p4 2*normal(-abs(`t4')) jb `jb' pjb chi2tail(2,`jb')
sktest rtn
pnum sec1_4_sktest p_skew r(P_skew) p_kurt r(P_kurt) chi2 r(chi2)

* 1.5 monthly IBM and S&P log returns
import delimited using "$csv/m-ibmsp-2611.csv", clear asdouble
replace ibm = ln(ibm+1)
replace sp = ln(sp+1)
correlate ibm sp
psc sec1_5_cor r(rho)
regress ibm sp
pex sec1_5_market
correlate ibm sp, covariance
matrix C = r(C)
quietly summarize ibm
local mi = r(mean)
quietly summarize sp
pnum sec1_5_moments mean_ibm `mi' mean_sp r(mean) var_ibm C[1,1] cov C[2,1] var_sp C[2,2]

parity_close
