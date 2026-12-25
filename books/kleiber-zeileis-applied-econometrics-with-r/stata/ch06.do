* Kleiber and Zeileis, Chapter 6 -- time series (ch06.do).
clear all
do kz_setup.do

* estat sbcusum stops a do-file that has a file open: run it first
kzload UKDriverDeaths
gen t = ym(year, period)
tsset t, monthly
gen dd = log(value)
quietly regress dd L.dd L12.dd
estat sbcusum, ols
scalar cusum_ols = r(cusum)

parity_open ch06

* 6.1 classical decomposition of log UK driver deaths ----------------------
kzload UKDriverDeaths
gen t = ym(year, period)
tsset t, monthly
gen dd = log(value)
gen trend = (0.5*L6.dd + L5.dd + L4.dd + L3.dd + L2.dd + L.dd + dd + F.dd + F2.dd + F3.dd + F4.dd + F5.dd + 0.5*F6.dd)/12
gen detr = dd - trend
bysort period: egen sfig = mean(detr)
sort t
quietly summarize sfig if _n <= 12
gen seas = sfig - r(mean)
forvalues j = 1/12 {
    file write pfile "sec6_1_seasonal,m`j'," %21.0g (seas[`j']) ",0" _n
}
forvalues j = 1/`=_N' {
    if !missing(trend[`j']) file write pfile "sec6_1_trend,t`j'," %21.0g (trend[`j']) ",0" _n
}

* 6.4 regression and structural change (same data) ------------------------
regress dd L.dd L12.dd
pex sec6_4_dd
psc sec6_4_cusum scalar(cusum_ols)
gen one = 1
gen dd1 = L.dd
gen dd12 = L12.dd
mata:
st_view(Z = ., ., ("dd", "one", "dd1", "dd12"), 0)
y = Z[., 1]; X = Z[., 2..4]; n = rows(X); k = cols(X); h = floor(0.1*n)
/* S[a, b]: residual sum of squares of the regression on observations a..b */
S = J(n, n, .)
for (a = 1; a <= n; a++) {
    for (b = a + k; b <= n; b++) {
        Xs = X[a..b, .]; ys = y[a..b]; e = ys - Xs*qrsolve(Xs, ys); S[a, b] = e'e
    }
}
R = S[1, n]
best = -1; bi = .
for (i = h; i <= n - h; i++) {
    F = (R - S[1, i] - S[i + 1, n])/((S[1, i] + S[i + 1, n])/(n - 2*k))
    if (F > best) {
        best = F; bi = i
    }
}
st_numscalar("supF", best); st_numscalar("supFb", bi)
/* one and two breaks, global minimum, segments of at least h observations */
best1 = .; best2 = .; b1 = .; b2 = .
for (i = h; i <= n - h; i++) {
    v = S[1, i] + S[i + 1, n]
    if (v < best1) best1 = v
}
for (i = h; i <= n - 2*h; i++) {
    for (j = i + h; j <= n - h; j++) {
        v = S[1, i] + S[i + 1, j] + S[j + 1, n]
        if (v < best2) {
            best2 = v; b1 = i; b2 = j
        }
    }
}
st_numscalar("bp1", b1); st_numscalar("bp2", b2)
st_numscalar("rss0", R); st_numscalar("rss1", best1); st_numscalar("rss2", best2)
end
psc sec6_4_supF scalar(supF)
psc sec6_4_supF_break scalar(supFb)
pnum sec6_4_breaks b1 scalar(bp1) b2 scalar(bp2) rss0 scalar(rss0) rss1 scalar(rss1) rss2 scalar(rss2)
gen obs = sum(!missing(dd12) & !missing(dd1))
regress dd dd1 dd12 if obs >= 1 & obs <= scalar(bp1) & !missing(dd12)
pex sec6_4_seg1
regress dd dd1 dd12 if obs > scalar(bp1) & obs <= scalar(bp2) & !missing(dd12)
pex sec6_4_seg2
regress dd dd1 dd12 if obs > scalar(bp2) & !missing(dd12)
pex sec6_4_seg3

* 6.1 Holt-Winters, additive seasonal, to 1982m12, 24 forecasts (same data) ----
tssmooth shwinters double hw = value if year < 1983, additive period(12) forecast(24)
pnum sec6_1_hw w_level r(alpha) rss r(rss)
quietly count if year < 1983
local n0 = r(N)
forvalues j = 1/24 {
    file write pfile "sec6_1_hw,f`j'," %21.0g (hw[`n0' + `j']) ",0" _n
}

* 6.4 basic structural model, StructTS(log(UKDriverDeaths)) (same data) ------
* the slope and seasonal variances are zero at the maximum (ucm allows no
* constraint to zero); tighter tolerances than the default, which stops at
* 171.7018190 with a level variance 1.3e-4 off
ucm dd, model(lltrend) seasonal(12) nrtolerance(1e-9) tolerance(1e-12) ltolerance(1e-14)
pnum sec6_4_structts ll e(ll) var_level el(e(b),1,1) var_irregular el(e(b),1,4)

* 6.2 seasonal ARIMA ----------------------------------------------------------
kzload UKNonDurables
gen t = yq(year, period)
tsset t, quarterly
gen lnd = log(value)
gen est = t < tq(1971q1)
arima lnd if est, arima(0,1,1) sarima(0,1,1,4) noconstant vce(oim)
pterm sec6_2_arima ma1 [ARMA]_b[L.ma] [ARMA]_se[L.ma]
pterm sec6_2_arima sma1 [ARMA4]_b[L.ma] [ARMA4]_se[L.ma]
psc sec6_2_arima_ll e(ll)
psc sec6_2_arima_sigma2 e(sigma)^2
predict f, y dynamic(tq(1971q1))
local j = 0
forvalues r = 1/`=_N' {
    if t[`r'] >= tq(1971q1) & t[`r'] <= tq(1988q4) {
        local ++j
        file write pfile "sec6_2_forecast,h`j'," %21.0g (f[`r']) ",0" _n
    }
}
quietly count if est
local n64 = r(N)
foreach Q in 0 1 {
    foreach P in 0 1 {
        foreach q in 0 1 2 {
            foreach p in 0 1 2 {
                local spec
                if `p' > 0 local spec `spec' ar(1/`p')
                if `q' > 0 local spec `spec' ma(1/`q')
                if `P' > 0 local spec `spec' mar(1, 4)
                if `Q' > 0 local spec `spec' mma(1, 4)
                if "`spec'" == "" {
                    * no ARMA terms: the Gaussian likelihood of the differenced series
                    quietly regress DS4.lnd if est, noconstant
                    local ll = -e(N)/2*(ln(2*_pi) + ln(e(rss)/e(N)) + 1)
                }
                else {
                    capture quietly arima DS4.lnd if est, `spec' noconstant
                    if _rc | !e(converged) {
                        * the default optimiser stops: BFGS, more iterations
                        quietly arima DS4.lnd if est, `spec' noconstant technique(bfgs) iterate(2000)
                        display "p`p'q`q'P`P'Q`Q': BFGS, converged = " e(converged)
                    }
                    if `p' == 2 & `q' == 2 {
                        * several local maxima: also from 30 random points (arimams.ado)
                        arimams DS4.lnd if est, spec(`spec' noconstant) starts(30) ///
                            fit(ltolerance(1e-12) iterate(300))
                    }
                    local ll = e(ll)
                }
                local k = `p' + `q' + `P' + `Q' + 1
                file write pfile "sec6_2_bic,p`p'q`q'P`P'Q`Q'," %21.0g (-2*`ll' + ln(`n64')*`k') ",0" _n
            }
        }
    }
}

* 6.3 unit roots and cointegration --------------------------------------------
kzload PepperPrice
gen t = ym(year, period)
tsset t, monthly
gen lblack = log(black)
gen lwhite = log(white)
dfuller lwhite, trend lags(6)
psc sec6_3_adf r(Zt)
dfuller D.lwhite, trend lags(6)
psc sec6_3_adf_diff r(Zt)
pperron lwhite, trend lags(5)
psc sec6_3_pp r(Zt)
kpss lwhite, notrend maxlag(5)
return list
psc sec6_3_kpss r(kpss5)
vecrank lblack lwhite, lags(2) trend(rconstant)
ereturn list
matrix tr = e(trace)
matrix lam = e(lambda)
pnum sec6_3_johansen trace_r0 tr[1,1] trace_r1 tr[1,2] ev1 lam[1,1] ev2 lam[1,2]

* 6.5 GARCH -----------------------------------------------------------------
kzload MarkPound
tsset time
arch value, noconstant arch(1) garch(1)
pterm sec6_5_garch arch [ARCH]_b[L.arch] [ARCH]_se[L.arch]
pterm sec6_5_garch garch [ARCH]_b[L.garch] [ARCH]_se[L.garch]
pterm sec6_5_garch omega [ARCH]_b[_cons] [ARCH]_se[_cons]
parity_close
