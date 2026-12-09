* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 2 (ch02.do).
clear all
do af_setup.do
parity_open ch02

capture program drop plb
program define plb
    * plb <id> <var> <model df> <lags...>: Ljung-Box Q and p with lags - df degrees of freedom
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken df 0 : 0
    foreach k of local 0 {
        quietly wntestq `v', lags(`k')
        pnum `id' Q`k' r(stat) p`k' chi2tail(`k'-`df',r(stat))
    }
end

capture program drop pacx
program define pacx
    * pacx <id> <var> <lags> [pac]: sample ACF (and PACF) from corrgram
    args id v k pac
    quietly corrgram `v', lags(`k')
    matrix A = r(AC)
    matrix P = r(PAC)
    forvalues j = 1/`k' {
        pnum `id' ac`j' A[1,`j']
    }
    if "`pac'" != "" {
        forvalues j = 1/`k' {
            pnum `id' pac`j' P[1,`j']
        }
    }
end

* 2.2 Ljung-Box, monthly IBM and VW
import delimited using "$csv/m-ibm3dx2608.csv", clear asdouble
gen t = _n
tsset t
gen double lnibm = ln(1 + ibmrtn)
gen double lnvw = ln(1 + vwrtn)
plb sec2_2_lb_ibm ibmrtn 0 5 10
plb sec2_2_lb_lnibm lnibm 0 5 10
plb sec2_2_lb_vw vwrtn 0 5 10
plb sec2_2_lb_lnvw lnvw 0 5 10

* 2.4 AR(3) of the value-weighted index
arima vwrtn, ar(1/3) $tight
parima sec2_4_vw_ar3
psc sec2_4_vw_ar3_phi0 (1-_b[ARMA:L1.ar]-_b[ARMA:L2.ar]-_b[ARMA:L3.ar])*_b[vwrtn:_cons]
predict double res3, residuals
plb sec2_4_vw_ar3_lb res3 3 12

* 2.4 subset AR(3): lag 2 fixed at zero
arima vwrtn, ar(1 3) $tight
parima sec2_4_vw_ar13
predict double res13, residuals
plb sec2_4_vw_ar13_lb res13 2 12

* 2.5 MA(9) of the equal-weighted index
arima ewrtn, ma(1/9) $tight
parima sec2_5_ew_ma9
predict double res9, residuals
plb sec2_5_ew_ma9_lb res9 9 12

* 2.5 subset MA model, lags 1, 3 and 9
arima ewrtn, ma(1 3 9) $tight
parima sec2_5_ew_ma139
predict double res139, residuals
plb sec2_5_ew_ma139_lb res139 3 12

* 2.4 AR(3) of GNP growth (Example 2.1)
import delimited using "$csv/dgnp82.csv", clear asdouble
gen t = _n
tsset t
pacx sec2_4_gnp_acf gnp 12 pac
arima gnp, ar(1/3) $tight
parima sec2_4_gnp_ar3
mata: c = (1, -st_matrix("e(b)")[2], -st_matrix("e(b)")[3], -st_matrix("e(b)")[4])
mata: r = polyroots(c)
mata: re = select(r, abs(Im(r)) :<= 1e-12); cx = select(r, abs(Im(r)) :> 1e-12)
mata: st_numscalar("real", Re(re[1])); st_numscalar("recx", Re(cx[1])); st_numscalar("modcx", abs(cx[1]))
pnum sec2_4_gnp_roots real real re_cpx recx mod_cpx modcx period 2*_pi/acos(recx/modcx)
forvalues p = 1/12 {
    quietly arima gnp, ar(1/`p') $tight
    quietly estat ic
    matrix S = r(S)
    pnum sec2_4_gnp_aic p`p' S[1,5]
}

* 2.7 unit-root tests
import delimited using "$csv/q-gdp4708.csv", clear asdouble
gen double lgdp = ln(gdp)
gen t = _n
tsset t
dfuller lgdp, lags(10)
psc sec2_7_adf_gdp r(Zt)
import delimited using "$csv/d-sp55008.csv", clear asdouble
gen double sp5 = ln(adjclose)
gen t = _n
tsset t
dfuller sp5, trend lags(2)
psc sec2_7_adf_sp5_l2 r(Zt)
dfuller sp5, trend lags(15)
psc sec2_7_adf_sp5_l15 r(Zt)

* 2.8 airline model of the JNJ earnings
import delimited using "$csv/q-jnj.csv", clear asdouble
gen double jnj = ln(earn)
gen t = _n
tsset t
arima jnj, arima(0,1,1) sarima(0,1,1,4) noconstant $tight
parima sec2_8_jnj
predict double res, residuals
plb sec2_8_jnj_lb res 2 12

* 2.8 January effect, decile 1
import delimited using "$csv/m-deciles08.csv", clear asdouble
gen t = _n
tsset t
gen jan = mod(t-1, 12) == 0
regress cap1ret jan
pex sec2_8_jan
arima cap1ret, ar(1) sarima(1,0,1,12) $tight
parima sec2_8_dec_sar
arima cap1ret, ar(1) sarima(1,0,1,12) noconstant $tight
parima sec2_8_dec_sar_nomean

* 2.9 regression with time-series errors
import delimited using "$csv/w-gs1yr.csv", clear asdouble
rename rate r1
gen t = _n
tempfile a
save `a'
import delimited using "$csv/w-gs3yr.csv", clear asdouble
rename rate r3
gen t = _n
merge 1:1 t using `a', nogenerate
tsset t
regress r3 r1
pex sec2_9_levels
gen double c1 = D.r1
gen double c3 = D.r3
regress c3 c1, noconstant
pex sec2_9_changes
arima c3 c1, ma(1) noconstant $tight
parima sec2_9_c3_ma1

* 2.11 ARFIMA(0,d,0) of the absolute daily index returns in percent (about 10 minutes)
import delimited using "$csv/d-ibm3dx7008.csv", clear asdouble
gen t = _n
tsset t
foreach v in vw ew {
    gen double a`v' = abs(100 * `v'retd)
    arfima a`v'
    file write pfile "sec2_11_arfima_`v',_cons," %21.0g (_b[a`v':_cons]) "," %21.0g (_se[a`v':_cons]) _n
    file write pfile "sec2_11_arfima_`v',d," %21.0g (_b[ARFIMA:d]) "," %21.0g (_se[ARFIMA:d]) _n
    file write pfile "sec2_11_arfima_`v',sigma2," %21.0g (_b[/sigma2]) "," %21.0g (_se[/sigma2]) _n
    file write pfile "sec2_11_arfima_`v',_N," %21.0g (e(N)) "," _n
    pnum sec2_11_arfima_`v'_ll ll e(ll)
}

parity_close
