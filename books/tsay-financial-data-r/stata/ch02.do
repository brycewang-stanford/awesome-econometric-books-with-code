* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 2 (ch02.do).
clear all
do ts_setup.do
parity_open ch02

capture program drop plb
program define plb
    * plb <id> <var> <lags> <model df>: Ljung-Box Q and p with lags - df degrees of freedom
    args id v k df
    quietly wntestq `v', lags(`k')
    pnum `id' Q`k' r(stat) p`k' chi2tail(`k'-`df',r(stat))
end

capture program drop pacx
program define pacx
    * pac <id> <var> <lags> [pac]: sample ACF (and PACF) from corrgram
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

* 2.2 correlations
import delimited using "$csv/m-ibmsp6709.csv", clear asdouble
quietly correlate ibm sp
local r1 = r(rho)
quietly spearman ibm sp
local r2 = r(rho)
quietly ktau ibm sp
pnum sec2_2_corr pearson `r1' spearman `r2' kendall r(tau_b)

* 2.3 ACF and Ljung-Box
gen t = _n
tsset t
gen double lnibm = ln(ibm+1)
plb sec2_3_lb_ibm ibm 12 0
plb sec2_3_lb_lnibm lnibm 12 0
import delimited using "$csv/m-dec12910.csv", clear asdouble
gen t = _n
tsset t
pacx sec2_3_acf dec10 24
quietly corrgram dec10, lags(24)
matrix A = r(AC)
psc sec2_3_tt A[1,12]*sqrt(_N)

* 2.4 AR(3) for GNP growth, roots, AIC
import delimited using "$csv/q-gnp4710.csv", clear asdouble
gen double lg = ln(value)
gen double gnp = lg - lg[_n-1]
drop in 1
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
forvalues p = 0/12 {
    if `p' == 0 quietly arima gnp, $tight
    else quietly arima gnp, ar(1/`p') $tight
    quietly estat ic
    matrix S = r(S)
    pnum sec2_4_gnp_aic p`p' S[1,5]
}

* AR(3) and subset AR(1,3) of the value-weighted index
import delimited using "$csv/m-ibm3dx2608.csv", clear asdouble
gen t = _n
tsset t
arima vwrtn, ar(1/3) $tight
parima sec2_4_vw_ar3
psc sec2_4_vw_ar3_phi0 (1-_b[ARMA:L1.ar]-_b[ARMA:L2.ar]-_b[ARMA:L3.ar])*_b[vwrtn:_cons]
predict double res3, residuals
plb sec2_4_vw_ar3_lb res3 12 3
arima vwrtn, ar(1 3) $tight
parima sec2_4_vw_ar13
predict double res13, residuals
plb sec2_4_vw_ar13_lb res13 12 2

* 2.5 MA(9) and subset MA(1,3,9) of the equal-weighted index, forecasts
arima ewrtn, ma(1/9) $tight
parima sec2_5_ew_ma9
arima ewrtn, ma(1 3 9) $tight
parima sec2_5_ew_ma139
predict double resm, residuals
plb sec2_5_ew_ma139_lb resm 12 3
arima ewrtn if t <= 986, ma(1 3 9) $tight
parima sec2_5_ew_986
predict double f, y dynamic(987)
predict double mse, mse dynamic(987)
forvalues j = 1/10 {
    file write pfile "sec2_5_ew_forecast,f`j'," %21.0g (f[986+`j']) "," %21.0g (sqrt(mse[986+`j'])) _n
}

* 2.6 unit-root tests
import delimited using "$csv/q-gdp4708.csv", clear asdouble
gen double lgdp = ln(gdp)
gen t = _n
tsset t
dfuller lgdp, lags(10)
psc sec2_6_adf_gdp r(Zt)
import delimited using "$csv/d-sp55008.csv", clear asdouble
gen double sp5 = ln(close)
gen t = _n
tsset t
dfuller sp5, trend lags(2)
psc sec2_6_adf_sp5_l2 r(Zt)
dfuller sp5, trend lags(15)
psc sec2_6_adf_sp5_l15 r(Zt)
gen double dsp5 = D.sp5
gen double tdx = t - 1
arima dsp5 tdx, ar(1/2) $tight
parima sec2_6_dsp5_ar2

* VIX: ARIMA(0,1,1)
import delimited using "$csv/d-vix0810.csv", clear asdouble
gen double vix = ln(close)
gen t = _n
tsset t
arima vix, arima(0,1,1) noconstant $tight
parima sec2_6_vix
predict double res, residuals
plb sec2_6_vix_lb res 10 1

* 2.8 seasonal models: Coca-Cola earnings
import delimited using "$csv/q-ko-earns8309.csv", clear asdouble
gen double koeps = ln(value)
gen t = _n
tsset t
arima koeps, arima(0,1,1) sarima(0,1,1,4) noconstant $tight
parima sec2_8_ko
predict double res, residuals
plb sec2_8_ko_lb res 12 2
arima koeps if t <= 100, arima(0,1,1) sarima(0,1,1,4) noconstant $tight
parima sec2_8_ko100
predict double f, y dynamic(101)
* predict's mse after a differenced model is that of the differenced series;
* the forecast error variance of the level comes from the psi weights of
* (1 + t B)(1 + T B^4) / ((1 - B)(1 - B^4)): psi_j = c_j + psi_{j-1} + psi_{j-4} - psi_{j-5}
mata:
    th = st_matrix("e(b)")[1]; TH = st_matrix("e(b)")[2]; s2 = st_matrix("e(b)")[3]^2
    c = (1, th, 0, 0, TH, th*TH, 0, 0)
    psi = J(1, 8, 0)
    for (j = 1; j <= 8; j++) {
        psi[j] = c[j] + (j > 1 ? psi[j-1] : 0) + (j > 4 ? psi[j-4] : 0) - (j > 5 ? psi[j-5] : 0)
    }
    st_matrix("V", s2 :* runningsum(psi :^ 2))
end
gen double mse = .
forvalues j = 1/7 {
    replace mse = V[1,`j'] in `=100+`j''
}
forvalues j = 1/7 {
    file write pfile "sec2_8_ko_forecast,f`j'," %21.0g (f[100+`j']) "," %21.0g (sqrt(mse[100+`j'])) _n
}
forvalues j = 1/7 {
    local p = f[100+`j']
    local s = sqrt(mse[100+`j'])
    pnum sec2_8_ko_earnings fore`j' exp(`p'+`s'^2/2)
}
forvalues j = 1/7 {
    local p = f[100+`j']
    local s = sqrt(mse[100+`j'])
    pnum sec2_8_ko_earnings sd`j' sqrt(exp(2*`p'+`s'^2)*(exp(`s'^2)-1))
}

* January effect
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

* 2.9 regression with time-series errors: Treasury rates
import delimited using "$csv/w-gs1yr.csv", clear asdouble
rename rate r1
gen t = _n
tempfile g1
save `g1'
import delimited using "$csv/w-gs3yr.csv", clear asdouble
rename rate r3
gen t = _n
merge 1:1 t using `g1', nogenerate
tsset t
regress r3 r1
pex sec2_9_levels
gen double c1 = D.r1
gen double c3 = D.r3
regress c3 c1, noconstant
pex sec2_9_changes
arima c3 c1, ma(1) noconstant $tight
parima sec2_9_c3_ma1
predict double res, residuals
gen double c3sq = c3^2
gen double ressq = res^2
quietly summarize c3sq
local s1 = r(sum)
quietly summarize ressq
psc sec2_9_rsq (`s1'-r(sum))/`s1'

* 2.10 long memory of the absolute daily value-weighted returns: the GPH
* regression (fracdiff's fdGPH) on the periodogram at the first n^0.5
* Fourier frequencies, computed in Mata
import delimited using "$csv/d-ibm3dx7008.csv", clear asdouble
gen double ew = abs(vwretd)
gen t = _n
tsset t
local n = _N
local m = floor(sqrt(`n'))
mata:
    x = st_data(., "ew"); n = rows(x); m = strtoreal(st_local("m"))
    tt = (1::n); I = J(m, 1, .); w = J(m, 1, .)
    for (j = 1; j <= m; j++) {
        w[j] = 2*pi()*j/n
        I[j] = (sum(x:*cos(w[j]*tt))^2 + sum(x:*sin(w[j]*tt))^2)/(2*pi()*n)
    }
    st_matrix("GPH", (ln(I), ln(4*sin(w/2):^2)))
end
preserve
clear
svmat double GPH, names(g)
regress g1 g2
quietly summarize g2
local sa = _pi/sqrt(6*r(Var)*(r(N)-1))
pnum sec2_10_gph d -_b[g2] se_reg _se[g2] se_asy `sa' m e(N)
restore

* 2.11 back-testing AR(3) and seasonal AR(3) models of real GDP growth
import delimited using "$csv/q-gdpc96.csv", clear asdouble
gen double lg = ln(gdp)
gen double dgdp = lg - lg[_n-1]
drop in 1
gen t = _n
tsset t
arima dgdp, ar(1/3) $tight
parima sec2_11_ar3
arima dgdp, ar(1/3) sarima(1,0,1,4) $tight
parima sec2_11_sar
local T = _N
foreach m in ar3 sar {
    local s2 = 0
    local sa = 0
    forvalues n = 215/`=`T'-1' {
        if "`m'" == "ar3" quietly arima dgdp if t <= `n', ar(1/3) $tight
        else quietly arima dgdp if t <= `n', ar(1/3) sarima(1,0,1,4) $tight
        capture drop fh
        quietly predict double fh, xb
        local e = dgdp[`n'+1] - fh[`n'+1]
        local s2 = `s2' + (`e')^2
        local sa = `sa' + abs(`e')
    }
    local nf = `T' - 215
    pnum sec2_11_backtest_`m' rmse sqrt(`s2'/`nf') mae `sa'/`nf'
}

parity_close
