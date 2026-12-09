* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 4 (ch04.do).
clear all
do ts_setup.do
do tsml.do
parity_open ch04

capture program drop plb
program define plb
    * plb <id> <var> <lags...>: Ljung-Box Q and p at each lag
    gettoken id 0 : 0
    gettoken v 0 : 0
    foreach k of local 0 {
        quietly wntestq `v', lags(`k')
        pnum `id' Q`k' r(stat) p`k' r(p)
    }
end

capture program drop parchtest
program define parchtest
    * parchtest <id> <var> <m>: the book's archTest, F of the squared demeaned series on its m lags
    args id v m
    quietly summarize `v'
    tempvar a
    quietly gen double `a' = (`v' - r(mean))^2
    quietly regress `a' L(1/`m').`a'
    pnum `id' F e(F) p Ftail(e(df_m),e(df_r),e(F)) N e(N)
end

capture program drop pzlb
program define pzlb
    * pzlb <id>: Ljung-Box at 10 and 20 lags of the standardised residuals and their squares
    args id
    tempvar r h z z2
    quietly predict double `r', residuals
    quietly predict double `h', variance
    quietly gen double `z' = `r'/sqrt(`h')
    quietly gen double `z2' = `z'^2
    quietly wntestq `z', lags(10)
    local q10 = r(stat)
    quietly wntestq `z', lags(20)
    local q20 = r(stat)
    quietly wntestq `z2', lags(10)
    local s10 = r(stat)
    quietly wntestq `z2', lags(20)
    pnum `id' Q10 `q10' Q20 `q20' Qsq10 `s10' Qsq20 r(stat)
end

* 4.2 Intel monthly log returns
import delimited using "$csv/m-intcsp7309.csv", clear asdouble
replace intc = ln(intc+1)
gen t = _n
tsset t
ttest intc == 0
pnum sec4_2_ttest mean r(mu_1) se r(se) t r(t) p r(p)
plb sec4_2_lb intc 12
gen double absi = abs(intc)
plb sec4_2_lb_abs absi 12
quietly summarize intc
gen double ysq = (intc - r(mean))^2
plb sec4_2_lb_sq ysq 12
parchtest sec4_2_archtest intc 12
regress intc
estat archlm, lags(12)
matrix A = r(arch)
matrix P = r(p)
pnum sec4_2_archlm chi2 A[1,1] p P[1,1]

* 4.5 ARCH models
arch intc, arch(1/3) $tight
parch sec4_5_arch3
arch intc, arch(1) $tight
parch sec4_5_arch1
predict double r1, residuals
predict double h1, variance
gen double z1 = r1/sqrt(h1)
plb sec4_5_arch1_lb z1 10 20
arch intc, arch(1) distribution(t) $tight
parch sec4_5_arch1_t

* 4.6 GARCH(1,1), normal and t
arch intc, arch(1) garch(1) $tight
parch sec4_6_garch
local pers = _b[ARCH:L.arch] + _b[ARCH:L.garch]
predict double hg, variance
gen double v1 = sqrt(hg)
arch intc, arch(1) garch(1) distribution(t) $tight
parch sec4_6_garch_t
predict double hgt, variance
gen double v2 = sqrt(hgt)
quietly correlate v1 v2
pnum sec4_6_vols cor r(rho) v1_first v1[1] v1_last v1[_N] v2_last v2[_N] persistence `pers'

* skewed Student t (fGarch sstd): no Stata command, the likelihood in Mata;
* start values as fGarch's (mean, 0.1 var, 0.1, 0.8, nu 4, skew 1)
quietly summarize intc
tsml_fit sstd intc "`r(mean)' `=0.1*r(Var)' 0.1 0.8 4 1" "mu omega alpha1 beta1 nu skew"
pex sec4_6_garch_sstd
local tt = (_b[skew] - 1)/_se[skew]
pnum sec4_6_sstd_test t `tt' p 2*normal(-abs(`tt'))

* two-pass: ARMA(1,1) of the squared demeaned returns
arima ysq, ar(1) ma(1) $tight
parima sec4_6_twopass

* IGARCH(1,1) without mean or variance constant (the book's Igarch defaults)
constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1
constraint 2 [ARCH]_cons = 0
arch intc, noconstant arch(1) garch(1) constraints(1 2) $tight
pex sec4_6_igarch, eq(ARCH)
psc sec4_6_igarch_ll e(ll)

* 4.7 GARCH-M, returns in percent
gen double y100 = intc*100
arch y100, archm arch(1) garch(1) $tight
parch sec4_7_garchm

* daily dollar-euro exchange rate
import delimited using "$csv/d-useu9910.csv", clear asdouble
gen double eu = ln(rate) - ln(rate[_n-1])
drop in 1
gen t = _n
tsset t
plb sec4_2_eu_lb eu 20
ttest eu == 0
pnum sec4_2_eu_ttest mean r(mu_1) se r(se) t r(t) p r(p)
gen double eusq = eu^2
plb sec4_2_eu_lb_sq eusq 20
parchtest sec4_2_eu_archtest eu 20
arch eu, arch(1/11) $tight
parch sec4_5_eu_arch11

* 4.9 GJR (threshold) GARCH of the returns in percent
gen double eu100 = eu*100
arch eu100, arch(1) tarch(1) garch(1) $tight
pgjr sec4_9_gjr
pzlb sec4_9_gjr_lb

* 4.10 APARCH(1,1) and NGARCH(1,1), rugarch's start of the recursion: Stata's
* arch, aparch() reports a likelihood that is not the sum over its own
* predicted variances, and Stata has no NGARCH, so the likelihoods are
* maximised in Mata. Start values as fGarch's (mean, 0.1 var, 0.1, 0.1, 0.8,
* delta 2; theta 0.1). From Ngarch.R's own start (omega .01, theta .7) BFGS
* stalls in a flat region far from the maximum
quietly summarize eu100
local m = r(mean)
local v = r(Var)
tsml_fit aparch eu100 "`m' `=0.1*`v'' 0.1 0.1 0.8 2" "mu omega alpha1 gamma1 beta1 delta"
pex sec4_10_aparch
tsml_fit aparch2 eu100 "`m' `=0.1*`v'' 0.1 0.1 0.8" "mu omega alpha1 gamma1 beta1"
pex sec4_10_aparch_d2
tsml_fit ngarch eu100 "`m' `=0.1*`v'' 0.1 0.8 0.1" "mu omega alpha1 beta1 theta1"
pex sec4_10_ngarch

* 4.8 EGARCH(1,1) of monthly IBM log returns
import delimited using "$csv/m-ibmsp6709.csv", clear asdouble
replace ibm = ln(ibm+1)
gen t = _n
tsset t
plb sec4_8_lb ibm 12
* Newton-Raphson from the default starting values does not reach the maximum: BHHH steps first
arch ibm, earch(1) egarch(1) technique(bhhh 20 nr 200) difficult nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parch sec4_8_egarch
pzlb sec4_8_egarch_lb

* 4.11 GARCH(1,1) of monthly S&P 500 log returns
import delimited using "$csv/m-sp56710.csv", clear asdouble
gen double lsp = ln(adjclose)
gen double spm = lsp - lsp[_n-1]
drop in 1
gen t = _n
tsset t
arch spm, arch(1) garch(1) $tight
parch sec4_11_sp_garch

parity_close
