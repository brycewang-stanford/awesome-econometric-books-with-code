* Colonescu, Principles of Econometrics with R, Chapter 14 (ch14.do).
clear all
do rp_setup.do
parity_open ch14

use "$rp/byd.dta", clear
gen t = _n
tsset t
regress r
pex sec14_1_mean
predict ehat, resid
gen ehatsq = ehat^2
regress ehatsq L.ehatsq
pex sec14_1_arch
pnum sec14_1_lm LM e(N)*e(r2) Chicr invchi2tail(1,0.05)
regress r
estat archlm, lags(1)
psc sec14_1_archtest el(r(arch),1,1)

* Stata's default tolerances stop arch short of the maximum; tighter ones reach it.
arch r, arch(1) noconstant ltolerance(1e-12) nrtolerance(1e-12)
file write pfile "sec14_1_garch01,alpha1," %21.0g (_b[ARCH:L.arch]) "," %21.0g (_se[ARCH:L.arch]) _n
file write pfile "sec14_1_garch01,omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
psc sec14_1_garch01_ll e(ll)

arch r, arch(1) garch(1) ltolerance(1e-12) nrtolerance(1e-12)
file write pfile "sec14_2_garch,mu," %21.0g (_b[r:_cons]) "," %21.0g (_se[r:_cons]) _n
file write pfile "sec14_2_garch,alpha1," %21.0g (_b[ARCH:L.arch]) "," %21.0g (_se[ARCH:L.arch]) _n
file write pfile "sec14_2_garch,beta1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
file write pfile "sec14_2_garch,omega," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
psc sec14_2_garch_ll e(ll)

parity_close
