* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 27
* (Stock and Watson Ch. 17) -- VAR, cointegration and GARCH.
clear all
do dg_setup.do
set type double
parity_open ch27

* ---- VAR: GDP growth and the term spread, 1981q1-2017q3 -----------------
import excel using "$dg/GrowthRate.xlsx", firstrow clear
keep YGROWTH RECESSION
gen q = tq(1960q1) + _n - 1
tempfile g
save `g'
import delimited using "$dg/TermSpread.csv", clear asdouble
keep rspread
rename rspread RSPREAD
gen q = tq(1960q1) + _n - 1
merge 1:1 q using `g', nogenerate
format q %tq
tsset q
keep if tin(1981q1, 2017q3)

varsoc YGROWTH RSPREAD, maxlag(4)
matrix S = r(stats)
local cols LL FPE AIC HQIC SBIC
local pos 2 6 7 8 9
local out
forvalues k = 0/4 {
    forvalues j = 1/5 {
        local c : word `j' of `cols'
        local p : word `j' of `pos'
        local lc = lower("`c'")
        local out `out' `lc'`k' S[`=`k'+1',`p']
    }
}
pnum sec27_1_varsoc `out'

var YGROWTH RSPREAD, lags(1/2) dfk small
pex sec27_2_var_ygrowth, eq(YGROWTH)
pex sec27_2_var_rspread, eq(RSPREAD)

predict e1, resid equation(YGROWTH)
predict e2, resid equation(RSPREAD)
wntestq e1, lags(4)
pnum sec27_3_lb_ygrowth Q r(stat) p r(p)
wntestq e2, lags(4)
pnum sec27_3_lb_rspread Q r(stat) p r(p)
* multivariate portmanteau (statsmodels test_whiteness), by hand
gen byte touse = e(sample)
mata:
    u = st_data(., ("e1", "e2"), "touse")
    T = rows(u)
    C0i = invsym(u'u / T)
    Q = 0
    for (h = 1; h <= 4; h++) {
        Ch = u[(h+1)..T, .]' * u[1..(T-h), .] / T
        Q = Q + trace(Ch' * C0i * Ch * C0i)
    }
    Q = T * Q
    st_numscalar("Qmv", Q)
end
pnum sec27_3_portmanteau Q Qmv p chi2tail(8,Qmv)
varlmar, mlag(4)
matrix L = r(lm)
pnum sec27_3_varlmar chi2_1 L[1,2] chi2_2 L[2,2] chi2_3 L[3,2] chi2_4 L[4,2]

vargranger
matrix G = r(gstats)
pnum sec27_4_granger F G[1,1] p G[1,4]

fcast compute f_, step(10)
forvalues h = 1/10 {
    local i = _N - 10 + `h'
    ch27pb sec27_5_fcast_ygrowth h`h' f_YGROWTH[`i'] f_YGROWTH_se[`i']
}
forvalues h = 1/10 {
    local i = _N - 10 + `h'
    ch27pb sec27_5_fcast_rspread h`h' f_RSPREAD[`i'] f_RSPREAD_se[`i']
}
drop if missing(YGROWTH)

irf set "`c(tmpdir)'/ch27_irf.irf", replace
irf create v2, step(10) replace
preserve
use "`c(tmpdir)'/ch27_irf.irf", clear
keep if impulse == "RSPREAD"
sort response step
foreach r in YGROWTH RSPREAD {
    local out
    forvalues s = 0/10 {
        quietly summarize oirf if response == "`r'" & step == `s', meanonly
        scalar o`s' = r(mean)
        local out `out' s`s' o`s'
    }
    local lr = lower("`r'")
    pnum sec27_6_oirf_`lr' `out'
}
restore

* ---- Cointegration: tb3ms and gs10 (FRED-QD) ----------------------------
use "$dg/FRED-QD.dta", clear
gen q = tq(1959q1) + _n - 1
format q %tq
tsset q
regress tb3ms gs10
pex sec27_7_coint
predict e, resid
* lag of the ADF regression by AIC, as statsmodels adfuller(autolag='AIC'):
* lags 0..15 on the common sample, then the chosen lag on all observations
local maxlag = ceil(12*(_N/100)^(1/4))
local best = .
local bestaic = .
forvalues p = 0/`maxlag' {
    local dl
    if `p' > 0 local dl L(1/`p')D.e
    quietly regress D.e L.e `dl' if _n > `maxlag' + 1
    quietly estat ic
    matrix I = r(S)
    if I[1,5] < `bestaic' {
        local bestaic = I[1,5]
        local best = `p'
    }
}
dfuller e, lags(`best')
pnum sec27_7_adf stat r(Zt) lags `best'

vec tb3ms gs10, lags(4) rank(1) trend(rconstant)
pex sec27_8_vec_dtb3ms, eq(D_tb3ms)
pex sec27_8_vec_dgs10, eq(D_gs10)
matrix B = e(beta)
matrix VB = e(V_beta)
ch27pb sec27_8_vec_beta gs10 B[1,2] sqrt(VB[2,2])
ch27pb sec27_8_vec_beta _cons B[1,3] sqrt(VB[3,3])

vecrank tb3ms gs10, lags(4) trend(constant) max
pnum sec27_9_johansen trace0 el(e(trace),1,1) trace1 el(e(trace),1,2) max0 el(e(max),1,1) max1 el(e(max),1,2) lambda1 el(e(lambda),1,1) lambda2 el(e(lambda),1,2)

* ---- Volatility: the Wilshire 5000 --------------------------------------
import delimited using "$dg/WILL500IND.csv", clear asdouble
gen t = _n
tsset t
gen ret = 100*(value - L.value)/L.value
gen ret2 = ret^2

corrgram ret, lags(40)
matrix A = r(AC)
local out
forvalues k = 1/40 {
    local out `out' ac`k' A[1,`k']
}
pnum sec27_10_acf_return `out'
corrgram ret2, lags(40)
matrix A = r(AC)
local out
forvalues k = 1/40 {
    local out `out' ac`k' A[1,`k']
}
pnum sec27_10_acf_squared `out'

* realized volatility as the book's loop computes it: the 19 returns before t
gen RV = 0
local terms L1.ret2
forvalues j = 2/19 {
    local terms `terms' + L`j'.ret2
}
replace RV = sqrt((`terms')/19) if _n > 20
psum sec27_11_rv RV

* arch's default convergence stops about 1e-7 short of the maximum of the log
* likelihood (estimates off in the 5th digit): tighter tolerances.
local tight tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12) iterate(500)
arch ret, arch(1) garch(1) vce(robust) `tight'
ch27pb sec27_12_garch mu _b[ret:_cons] _se[ret:_cons]
ch27pb sec27_12_garch alpha1 _b[ARCH:L.arch] _se[ARCH:L.arch]
ch27pb sec27_12_garch beta1 _b[ARCH:L.garch] _se[ARCH:L.garch]
ch27pb sec27_12_garch omega _b[ARCH:_cons] _se[ARCH:_cons]
file write pfile "sec27_12_garch,_N," %21.0g (e(N)) "," _n

predict eh, resid
predict hv, variance
gen z = eh/sqrt(hv)
quietly summarize z, detail
local jb = r(N)/6*(r(skewness)^2 + (r(kurtosis)-3)^2/4)
pnum sec27_13_jb JB `jb' skewness r(skewness) kurtosis r(kurtosis)

local T = _N
tsappend, add(5)
predict hf, variance dynamic(`=`T'+1')
local out
forvalues h = 1/5 {
    local out `out' h`h' hf[`=`T'+`h'']
}
pnum sec27_13_forecast `out'
drop if _n > `T'

arch ret, arch(1) garch(1) distribution(t) vce(robust) `tight'
ch27pb sec27_14_garch_t mu _b[ret:_cons] _se[ret:_cons]
ch27pb sec27_14_garch_t alpha1 _b[ARCH:L.arch] _se[ARCH:L.arch]
ch27pb sec27_14_garch_t beta1 _b[ARCH:L.garch] _se[ARCH:L.garch]
ch27pb sec27_14_garch_t omega _b[ARCH:_cons] _se[ARCH:_cons]
ch27pb sec27_14_garch_t nu exp(_b[lndfm2:_cons])+2 exp(_b[lndfm2:_cons])*_se[lndfm2:_cons]
file write pfile "sec27_14_garch_t,_N," %21.0g (e(N)) "," _n

parity_close
