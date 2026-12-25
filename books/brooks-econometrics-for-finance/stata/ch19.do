* Brooks, Chapter 19 -- ARCH and GARCH (ch19.do)
clear all
do bf_setup.do
parity_open ch19
* Newton-Raphson with tighter tolerances than the defaults, so that Stata stops at the maximum
global tight technique(nr) nrtolerance(1e-9) tolerance(1e-10) ltolerance(1e-12) iterate(300)

capture program drop pgarch
program define pgarch
    args id
    file write pfile "`id',m," %21.0g (_b[rjpy:_cons]) "," %21.0g (_se[rjpy:_cons]) _n
    file write pfile "`id',a1," %21.0g (_b[ARCH:L.arch]) "," %21.0g (_se[ARCH:L.arch]) _n
    file write pfile "`id',b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
    file write pfile "`id',w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

use "$bf/currencies.dta", clear
gen double reur = 100*ln(eur/eur[_n-1])
gen double rgbp = 100*ln(gbp/gbp[_n-1])
gen double rjpy = 100*ln(jpy/jpy[_n-1])
drop in 1
gen t = _n
tsset t

regress rgbp
estat archlm, lags(5)
matrix A = r(arch)
matrix P = r(p)
pnum sec19_1_archlm chi2 A[1,1] p P[1,1]

arch rjpy, arch(1) garch(1) $tight vce(robust)
pgarch sec19_2_garch
psc sec19_2_garch_ll e(ll)

* EGARCH: earch = theta (sign), earch_a = gamma (size), egarch = beta
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
* one return is only 7e-6 (.0014 standard errors) from the estimated mean, and |z| has its
* kink there: depsilon() keeps the steps for the mean shorter than that
tsfine arch rjpy, earch(1) egarch(1) $tight vce(robust) depsilon(1e-12 5e-11 2e-10 1e-12 5e-11 2e-10)
file write pfile "sec19_2_egarch,m," %21.0g (_b[rjpy:_cons]) "," %21.0g (_se[rjpy:_cons]) _n
file write pfile "sec19_2_egarch,t1," %21.0g (_b[ARCH:L.earch]) "," %21.0g (_se[ARCH:L.earch]) _n
file write pfile "sec19_2_egarch,g1," %21.0g (_b[ARCH:L.earch_a]) "," %21.0g (_se[ARCH:L.earch_a]) _n
file write pfile "sec19_2_egarch,b1," %21.0g (_b[ARCH:L.egarch]) "," %21.0g (_se[ARCH:L.egarch]) _n
file write pfile "sec19_2_egarch,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "sec19_2_egarch,_N," %21.0g (e(N)) "," _n
psc sec19_2_egarch_ll e(ll)

* GJR: Stata's tarch term is on positive shocks, so alpha = arch + tarch, gamma = -tarch
tsfine arch rjpy, arch(1) tarch(1) garch(1) $tight vce(robust)
local ll = e(ll)
file write pfile "sec19_2_gjr,m," %21.0g (_b[rjpy:_cons]) "," %21.0g (_se[rjpy:_cons]) _n
lincom [ARCH]L.arch + [ARCH]L.tarch
file write pfile "sec19_2_gjr,a1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
lincom -[ARCH]L.tarch
file write pfile "sec19_2_gjr,g1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
file write pfile "sec19_2_gjr,b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
file write pfile "sec19_2_gjr,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "sec19_2_gjr,_N," %21.0g (e(N)) "," _n
psc sec19_2_gjr_ll `ll'

* forecasts: estimation sample to 2 August 2016
arch rjpy if date <= td(02aug2016), arch(1) garch(1) $tight vce(robust)
pgarch sec19_3_insample
quietly summarize t if date <= td(02aug2016)
local T = r(max)
predict double vs, variance
predict double vd, variance dynamic(`T'+1)
foreach h in 1 2 5 10 20 50 100 200 400 700 {
    pnum sec19_3_static h`h' vs[`T'+`h']
}
foreach h in 1 2 5 10 20 50 100 200 400 700 {
    pnum sec19_3_dynamic h`h' vd[`T'+`h']
}
parity_close
