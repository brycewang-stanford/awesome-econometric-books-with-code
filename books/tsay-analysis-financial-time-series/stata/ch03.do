* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 3 (ch03.do).
clear all
do af_setup.do
parity_open ch03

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
    quietly predict double `r' if e(sample), residuals
    quietly predict double `h' if e(sample), variance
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

* 3.3 ARCH effects, Intel monthly log returns
import delimited using "$csv/m-intc7308.csv", clear asdouble
gen double intc = ln(1 + rtn)
gen t = _n
tsset t
plb sec3_3_lb intc 12
gen double absi = abs(intc)
plb sec3_3_lb_abs absi 12
quietly summarize intc
gen double ysq = (intc - r(mean))^2
plb sec3_3_lb_sq ysq 12
parchtest sec3_3_archtest intc 12
regress intc
estat archlm, lags(12)
matrix A = r(arch)
matrix P = r(p)
pnum sec3_3_archlm chi2 A[1,1] p P[1,1]

* 3.4 ARCH models
arch intc, arch(1/3) $tight
parch sec3_4_arch3
arch intc, arch(1) $tight
parch sec3_4_arch1
pzlb sec3_4_arch1_lb
arch intc, arch(1) distribution(t) $tight
parch sec3_4_arch1_t

* 3.5 GARCH(1,1), normal and t
arch intc, arch(1) garch(1) $tight
parch sec3_5_intc_garch
pzlb sec3_5_intc_garch_lb
arch intc, arch(1) garch(1) distribution(t) $tight
parch sec3_5_intc_garch_t

* 3.7 IGARCH(1,1): alpha + beta = 1
constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1
arch intc, arch(1) garch(1) constraints(1) $tight
parch sec3_7_intc_igarch
pnum sec3_7_intc_igarch_ll ll e(ll)

* 3.5 S&P 500 monthly excess returns
import delimited using "$csv/sp500.csv", clear asdouble
gen t = _n
tsset t
arch sp, ar(1/3) arch(1) garch(1) $tight
parch sec3_5_sp_ar3_garch
arch sp, arch(1) garch(1) $tight
parch sec3_5_sp_garch
pzlb sec3_5_sp_garch_lb

* 3.6 GARCH-M
arch sp, archm arch(1) garch(1) $tight
parch sec3_6_garchm

* 3.8 AR(1)-EGARCH(1,1), monthly IBM log returns 1926-1997
import delimited using "$csv/m-ibmvwewsp2603.csv", clear asdouble
gen t = _n
tsset t
gen double lnibm = ln(1 + ibm)
gen double ibm100 = 100 * lnibm
* From Stata's default starting values the fit stops at a lower local maximum
* (log likelihood 1131.55, egarch -0.964). A neutral start (no asymmetry,
* persistence 0.9, the constant from the log variance of the returns) reaches
* the maximum, 1166.03.
matrix b0 = (0.01, 0.05, 0, 0.2, 0.9, -0.54)
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch lnibm if t <= 864, ar(1) earch(1) egarch(1) from(b0, copy) technique(bhhh 20 nr 200) difficult nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parch sec3_8_egarch
pzlb sec3_8_egarch_lb

* 3.9 GJR / threshold GARCH of the returns in percent, 1926-2003
arch ibm100, arch(1) tarch(1) garch(1) $tight
pgjr sec3_9_gjr
pzlb sec3_9_gjr_lb

parity_close
