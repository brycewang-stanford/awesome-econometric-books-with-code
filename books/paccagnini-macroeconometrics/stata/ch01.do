* Paccagnini, Macroeconometrics, Chapter 1 -- example1_arima.py,
* example2_cointegration.py, example3_garch.py. ADF lag orders are chosen by
* AIC as statsmodels' adfuller(autolag='AIC') does (padfaic below).
clear all
do pa_setup.do
parity_open ch01

* ADF test with the lag chosen by AIC on the common sample of maxlag+1 dropped
* observations (statsmodels' rule), then refitted on the full sample.
capture program drop padfaic
program define padfaic
    args id x
    tempvar dx
    quietly generate double `dx' = D.`x'
    quietly count if !missing(`x')
    local n = r(N)
    local maxlag = min(ceil(12*(`n'/100)^0.25), floor(`n'/2) - 2)
    quietly summarize t if !missing(`x')
    local t0 = r(min)
    local best = 0
    local bestaic = .
    forvalues k = 0/`maxlag' {
        if `k' == 0 quietly regress `dx' L.`x' if t > `t0' + `maxlag'
        else quietly regress `dx' L.`x' L(1/`k').`dx' if t > `t0' + `maxlag'
        local aic = -2*e(ll) + 2*(e(df_m) + 1)
        if `aic' < `bestaic' {
            local bestaic = `aic'
            local best = `k'
        }
    }
    quietly dfuller `x', lags(`best')
    pnum `id' stat r(Zt) lags `best' n r(N)
end

capture program drop parima
program define parima
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "sigma" local nm sig
        else if "`e'" == "ARMA" local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* the book's het_arch: x^2 on a constant and k lags, LM = n R^2
capture program drop parchlm
program define parchlm
    args id x k
    tempvar x2
    quietly generate double `x2' = `x'^2
    quietly regress `x2' L(1/`k').`x2'
    pnum `id' lm e(N)*e(r2) n e(N)
end

* Ljung-Box Q with the degrees of freedom reduced by df
capture program drop plb
program define plb
    args id x df lags
    foreach k of local lags {
        quietly wntestq `x', lags(`k')
        pnum `id' q`k' r(stat) p`k' chi2tail(`k'-`df',r(stat))
    }
end

* moments with n in the denominators (Stata's skewness and kurtosis are)
capture program drop pmom
program define pmom
    args id x jb
    quietly summarize `x', detail
    if "`jb'" == "" pnum `id' mean r(mean) sd r(sd) skew r(skewness) kurt r(kurtosis)
    else pnum `id' mean r(mean) sd r(sd) skew r(skewness) kurt r(kurtosis) jb r(N)/6*(r(skewness)^2+(r(kurtosis)-3)^2/4)
end

* ---------------------------------------------------------------- Example 1
import delimited using "$pa/ex1.csv", clear asdouble
generate t = _n
tsset t
padfaic ex1_1_adf y
kpss y, maxlag(4) notrend
pnum ex1_1_kpss stat r(kpss4)

foreach o in "1 0" "2 0" "1 1" "2 1" "2 2" {
    local p : word 1 of `o'
    local q : word 2 of `o'
    arima y, arima(`p',0,`q') $tight vce(opg)
    parima ex1_2_arma`p'`q'
    estat ic
    matrix S = r(S)
    pnum ex1_2_ic`p'`q' ll e(ll) aic S[1,5] bic S[1,6]
    if `p' == 2 & `q' == 0 {
        predict double e, residuals
    }
}
plb ex1_3_lb e 2 "5 10 15 20"
pmom ex1_3_resid e jb

* ---------------------------------------------------------------- Example 2
import delimited using "$sim/ch01_spurious.csv", clear asdouble
generate t = _n
tsset t
regress y x
pex ex1_4_spurious
estat dwatson
pnum ex1_4_spurious_fit r2 e(r2) dw r(dw)
predict double u, residuals
padfaic ex1_4_spurious_adf u

import delimited using "$pa/ex2.csv", clear asdouble
generate t = _n
tsset t
generate double dincome = D.income
generate double dcons = D.consumption
padfaic ex1_5_adf_income income
padfaic ex1_5_adf_cons consumption
padfaic ex1_5_adf_dincome dincome
padfaic ex1_5_adf_dcons dcons
regress consumption income
pex ex1_5_coint
estat dwatson
pnum ex1_5_dw _scalar r(dw)
generate double z = consumption - (_b[_cons] + _b[income]*income)
padfaic ex1_5_adf_resid z
regress D.consumption L.z D.income
pex ex1_5_ecm
pnum ex1_5_half_life _scalar ln(0.5)/ln(1+_b[L.z])

* ---------------------------------------------------------------- Example 3
import delimited using "$pa/ex3.csv", clear asdouble
generate t = _n
tsset t
pmom ex1_6_summ returns
foreach k in 1 5 10 {
    parchlm ex1_6_archlm`k' returns `k'
}

* GARCH(1,1): mu, alpha, beta, omega
arch returns, arch(1) garch(1) $tight vce(opg)
file write pfile "ex1_7_garch,mu," %21.0g (_b[returns:_cons]) "," %21.0g (_se[returns:_cons]) _n
file write pfile "ex1_7_garch,a1," %21.0g (_b[ARCH:L.arch]) "," %21.0g (_se[ARCH:L.arch]) _n
file write pfile "ex1_7_garch,b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
file write pfile "ex1_7_garch,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "ex1_7_garch,_N," %21.0g (e(N)) "," _n
estat ic
matrix S = r(S)
pnum ex1_7_garch_ic ll e(ll) aic S[1,5] bic S[1,6]
predict double v, variance
predict double eps, residuals
generate double zs = eps/sqrt(v)

* GJR: Stata's tarch term is on positive shocks; the book's gamma is on
* negative ones, so alpha = arch + tarch and gamma = -tarch
arch returns, arch(1) tarch(1) garch(1) $tight vce(opg)
file write pfile "ex1_7_gjr,mu," %21.0g (_b[returns:_cons]) "," %21.0g (_se[returns:_cons]) _n
lincom [ARCH]L.arch + [ARCH]L.tarch
file write pfile "ex1_7_gjr,a1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
lincom -[ARCH]L.tarch
file write pfile "ex1_7_gjr,g1," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
file write pfile "ex1_7_gjr,b1," %21.0g (_b[ARCH:L.garch]) "," %21.0g (_se[ARCH:L.garch]) _n
file write pfile "ex1_7_gjr,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "ex1_7_gjr,_N," %21.0g (e(N)) "," _n
estat ic
matrix S = r(S)
pnum ex1_7_gjr_ic ll e(ll) aic S[1,5] bic S[1,6]

* EGARCH: earch = theta (sign), earch_a = gamma (size), egarch = beta
arch returns, earch(1) egarch(1) $tight vce(opg)
file write pfile "ex1_7_egarch,mu," %21.0g (_b[returns:_cons]) "," %21.0g (_se[returns:_cons]) _n
file write pfile "ex1_7_egarch,t1," %21.0g (_b[ARCH:L.earch]) "," %21.0g (_se[ARCH:L.earch]) _n
file write pfile "ex1_7_egarch,g1," %21.0g (_b[ARCH:L.earch_a]) "," %21.0g (_se[ARCH:L.earch_a]) _n
file write pfile "ex1_7_egarch,b1," %21.0g (_b[ARCH:L.egarch]) "," %21.0g (_se[ARCH:L.egarch]) _n
file write pfile "ex1_7_egarch,w," %21.0g (_b[ARCH:_cons]) "," %21.0g (_se[ARCH:_cons]) _n
file write pfile "ex1_7_egarch,_N," %21.0g (e(N)) "," _n
estat ic
matrix S = r(S)
pnum ex1_7_egarch_ic ll e(ll) aic S[1,5] bic S[1,6]

* diagnostics of the GARCH(1,1) standardised residuals
pmom ex1_8_std zs
parchlm ex1_8_archlm5 zs 5
parchlm ex1_8_archlm10 zs 10
generate double zs2 = zs^2
plb ex1_8_lb2 zs2 0 "10 20"

parity_close
