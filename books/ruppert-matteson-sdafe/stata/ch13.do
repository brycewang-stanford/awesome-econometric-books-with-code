* Ruppert & Matteson, SDAFE 2e, Chapter 13 (ch13.do).
clear all
do sd_setup.do
parity_open ch13

* Housing starts
import delimited using "$csv/Hstarts.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arima hs, arima(1,1,1) sarima(1,1,1,4) noconstant $tight
parima ex13_1_s111
* Started inside the invertible region: from Stata's default start the fit
* ends at the equivalent non-invertible MA (theta -> 1/theta) that R and
* StatsPAI exclude.
quietly arima hs, arima(1,1,1) sarima(0,1,1,4) noconstant $tight from(.5 -.5 -.5 .2, copy)
parima ex13_1_s011
tsappend, add(16)
predict double f, y dynamic(169)
* predict's mse after a differenced model is that of the differenced series;
* the level's forecast error variance comes from the psi weights of
* (1 + t B)(1 + T B^4) / ((1 - p B)(1 - B)(1 - B^4))
mata:
    b = st_matrix("e(b)")
    ar = polymult(polymult((1, -b[1]), (1, -1)), (1, 0, 0, 0, -1))
    ma = polymult((1, b[2]), (1, 0, 0, 0, b[3]))
    ma = ma, J(1, 20, 0)
    ar = ar, J(1, 20, 0)
    psi = J(1, 16, 0)
    for (j = 1; j <= 16; j++) {
        s = ma[j]
        for (k = 1; k < j; k++) s = s - ar[k+1]*psi[j-k]
        psi[j] = s
    }
    st_matrix("V", b[4]^2 :* runningsum(psi :^ 2))
end
forvalues j = 1/16 {
    file write pfile "ex13_1_forecast,f`j'," %21.0g (f[168+`j']) "," %21.0g (sqrt(V[1,`j'])) _n
}

* Weekly interest rates
import delimited using "$csv/WeekInt.csv", clear asdouble case(preserve)
gen t = _n
tsset t
foreach v in cm10 aaa cm30 ff {
    gen double `v'_dif = D.`v'
}
quietly regress aaa_dif cm10_dif cm30_dif
quietly estat dwatson
psc ex13_2_dw r(dw)
quietly newey aaa_dif cm10_dif cm30_dif, lag(0)
pex ex13_4_nw0
quietly newey aaa_dif cm10_dif cm30_dif, lag(3)
pex ex13_4_nw3
* auto.arima(resid, ic="aic") on the residuals of the differenced regression selects MA(3), zero mean
quietly regress aaa_dif cm10_dif cm30_dif
predict double rdif, residuals
quietly arima rdif, ma(1/3) noconstant $tight
parima ex13_3_auto_aic
quietly estat ic
matrix S = r(S)
pnum ex13_3_auto_ic aic S[1,5] bic S[1,6] ll e(ll)
quietly regress aaa cm10 cm30
pex ex13_3_levels
predict double res, residuals
quietly dfuller res, trend lags(9)
psc ex13_3_adf r(Zt)
quietly kpss res, notrend maxlag(6)
psc ex13_3_kpss r(kpss6)

* Ice cream
import delimited using "$csv/Icecream.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly regress cons income price temp
pex ex13_5_ice
quietly estat dwatson
psc ex13_5_dw r(dw)
quietly arima cons income price temp, ar(1) $tight
parima ex13_5_ice_ar1
quietly arima cons income price temp, ma(1) $tight
parima ex13_5_ice_ma1

* CPI and IP
import delimited using "$csv/CPI_dat.csv", clear asdouble case(preserve)
keep in 769/900
gen t = _n
save "`c(tmpdir)'/sd_cpi.dta", replace
import delimited using "$csv/IP_dat.csv", clear asdouble case(preserve)
keep in 697/828
gen t = _n
merge 1:1 t using "`c(tmpdir)'/sd_cpi.dta", nogenerate
tsset t
gen double lcpi = ln(CPI)
gen double lip = ln(IP)
gen double cpi = D.lcpi
gen double ip = D.lip
quietly var cpi ip, lags(1)
pex ex13_6_var_cpi, eq(cpi)
pex ex13_6_var_ip, eq(ip)
* Multivariate Ljung-Box (SDAFE2.R mq), see pmq.ado
pmq ex13_6_mq 10 cpi ip

* Mishkin
import delimited using "$csv/Mishkin.csv", clear asdouble case(preserve)
gen t = _n
tsset t
gen double tb1_dif = D.tb1
gen double tb3_dif = D.tb3
quietly newey tb1_dif tb3_dif, lag(0)
pex ex13_7_tb_nw0

* ARFIMA(0,d,0) by exact maximum likelihood: inflation, and the changes of sqrt(cpi)
capture program drop parf
program define parf
    args id y
    file write pfile "`id',_cons," %21.0g (_b[`y':_cons]) "," %21.0g (_se[`y':_cons]) _n
    file write pfile "`id',d," %21.0g (_b[ARFIMA:d]) "," %21.0g (_se[ARFIMA:d]) _n
    file write pfile "`id',sigma2," %21.0g (_b[/sigma2]) "," %21.0g (_se[/sigma2]) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
quietly arfima pai1, technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
parf ex13_19_arfima pai1
gen double dsc = sqrt(cpi) - sqrt(L.cpi)
quietly arfima dsc, technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
parf ex13_19_arfima_cpi dsc

* USMacroG
import delimited using "$csv/USMacroG.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arima unemp invest government, ar(1) $tight
parima ex13_8_unemp

* TbGdpPi
import delimited using "$csv/TbGdpPi.csv", clear asdouble case(preserve)
gen t = _n
tsset t
foreach v in r y pi {
    gen double d`v' = D.`v'
    drop `v'
    rename d`v' `v'
}
quietly var r y pi, lags(1)
pex ex13_9_var_r, eq(r)
pex ex13_9_var_y, eq(y)
pex ex13_9_var_pi, eq(pi)

parity_close
