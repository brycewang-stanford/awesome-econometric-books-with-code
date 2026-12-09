* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 8 -- additional topics (ch08.do). The simulated draws of Section 8.6
* are written by ch08_additional.py (run it first).
clear all
do tsda_setup.do
parity_open ch08
global archopt vce(oim) tolerance(1e-12) ltolerance(1e-14) iterate(1000)

capture program drop pyw1
program define pyw1
    * pyw1 <id> <var>: ar.yw(x, order=1): phi (with its asymptotic se), mean, var.pred
    args id v
    quietly corrgram `v', lags(1)
    local r = r(AC)[1,1]
    quietly summarize `v'
    local n = r(N)
    local c0 = r(Var) * (`n' - 1) / `n'
    local vp = `c0' * (1 - `r'^2) * `n' / (`n' - 2)
    file write pfile "`id',ar1," %21.0g (`r') "," %21.0g (sqrt(`vp' / (`n' * `c0'))) _n
    pnum `id'_var mean r(mean) var_pred `vp'
end

* Example 8.1 -- AR(1) residuals and ARCH(1) for GNP growth
tsload gnp
generate double lg = ln(gnp)
generate double g = D.lg
keep if !missing(g)
replace t = _n
tsset t
arima g, ar(1) $tight
predict double res, residuals
generate double res2 = res^2
pacf ex8_1_acf res2 20 yw
arch g, ar(1) arch(1) $archopt
pgarch ex8_1
generate double g100 = 100 * g
arch g100, ar(1) arch(1) $archopt
pgarch ex8_1_pct

* Example 8.2 -- AR(1)-GARCH(1,1) with t errors for DJIA returns
tsload djia
generate double lc = ln(close)
generate double r = D.lc
keep if !missing(r)
replace t = _n
tsset t
pacf ex8_2_acf r 61 yw
arima r, ar(1) $tight
predict double u, residuals
generate double u2 = u^2
pacf ex8_2_acf_u2 u2 61 yw
arch r, ar(1) arch(1) garch(1) distribution(t) $archopt
pgarch ex8_2
generate double r100 = 100 * r
arch r100, ar(1) arch(1) garch(1) distribution(t) $archopt
pgarch ex8_2_pct

* Example 8.5 -- Dickey-Fuller, augmented Dickey-Fuller and Phillips-Perron
tsload varve
generate double lv = ln(varve)
dfuller lv, trend lags(0)
pnum ex8_5_df stat r(Zt)
dfuller lv, trend lags(8)
pnum ex8_5_adf stat r(Zt)
pperron lv, trend lags(6)
pnum ex8_5_pp stat r(Zt) z_rho r(Zrho)

* Examples 8.6 and 8.7 -- ARFIMA(0,d,0) and ARFIMA(0,d,1) for the log varve series (exact ML)
arfima lv
pall ex8_6
pnum ex8_6_ll ll e(ll)
arfima lv, ma(1)
pall ex8_7
pnum ex8_7_ll ll e(ll)

* Example 8.10 -- random walk with drift plus noise (astsa's ssm): the
* Kalman filter likelihood in Mata, maximised by Newton-Raphson; the initial
* state x0 ~ N(mean(y[1..5]), var(y[1..5]))
tsload gtemp_land
mata:
void ssm_ll(real scalar todo, real rowvector th, real colvector y, real scalar x00,
            real scalar P00, real scalar ll, real rowvector g, real matrix H)
{
    real scalar a, Q, R, x, P, F, v, t
    a = th[1]; Q = th[2]^2; R = th[3]^2
    x = x00; P = P00; ll = 0
    for (t = 1; t <= rows(y); t++) {
        x = a + x
        P = P + Q
        F = P + R
        v = y[t] - x
        ll = ll - 0.5 * (ln(2 * pi()) + ln(F) + v^2 / F)
        x = x + P / F * v
        P = P - P^2 / F
    }
}
y = st_data(., "gtemp_land")
S = optimize_init()
optimize_init_evaluator(S, &ssm_ll())
optimize_init_evaluatortype(S, "d0")
optimize_init_argument(S, 1, y)
optimize_init_argument(S, 2, mean(y[1..5]))
optimize_init_argument(S, 3, variance(y[1..5]))
optimize_init_params(S, (.01, .01, .1))
optimize_init_technique(S, "nr")
optimize_init_conv_ptol(S, 1e-12)
optimize_init_conv_vtol(S, 1e-14)
optimize_init_conv_nrtol(S, 1e-10)
b = optimize(S)
V = optimize_result_V_oim(S)
st_matrix("b810", b)
st_matrix("V810", V)
st_numscalar("ll810", optimize_result_value(S))
end
local j = 0
foreach nm in drift sigw sigv {
    local ++j
    file write pfile "ex8_10,`nm'," %21.0g (abs(b810[1,`j'])) "," %21.0g (sqrt(V810[`j',`j'])) _n
}
pnum ex8_10_ll ll ll810

* Example 8.11 -- mortality and particulates, prewhitened
tsload mort
pccf ex8_11_ccf cmort part 156
generate double dm = D.cmort
generate double dp = D.part
keep if !missing(dm)
replace t = _n
tsset t
* corrgram stops beyond 100 lags (it regresses for the PACF): ac, ACF only
tempvar a
quietly ac dm, lags(208) generate(`a') nograph
forvalues k = 1/208 {
    file write pfile "ex8_11_acf,ac`k'," %21.0g (`a'[`k']) ",0" _n
}
* ar.yw's AIC: n log(c0 prod(1 - pacf^2)) + 2p, p = 0..30
tempvar pp
quietly pac dm, yw lags(30) generate(`pp') nograph
quietly summarize dm
scalar n = r(N)
scalar c0 = r(Var) * (n - 1) / n
mata:
    pk = st_data(1::30, st_local("pp"))
    aic = st_numscalar("n") :* (ln(st_numscalar("c0")) :+ (0 \ runningsum(ln(1 :- pk:^2)))) :+ 2 * (0::30)
    i = w = .
    minindex(aic, 1, i, w)
    st_numscalar("arord", i[1] - 1)
end
pnum ex8_11_order p scalar(arord)
local p = scalar(arord)
quietly corrgram dm, lags(`p')
matrix AC = r(AC)
quietly summarize dm
scalar mdm = r(mean)
mata:
    r = st_matrix("AC")
    p = cols(r)
    R = J(p, p, .)
    for (i = 1; i <= p; i++) for (j = 1; j <= p; j++) R[i, j] = (i == j ? 1 : r[abs(i - j)])
    phi = lusolve(R, r')
    x = st_data(., "dm") :- st_numscalar("mdm")
    z = st_data(., "dp")
    n = rows(x)
    x1 = J(n, 1, .); x2 = J(n, 1, .)
    for (t = p + 1; t <= n; t++) {
        x1[t] = x[t] - x[|t - p \ t - 1|]' * phi[p::1]
        x2[t] = z[t] - z[|t - p \ t - 1|]' * phi[p::1]
    }
    st_store(., st_addvar("double", "x1"), x1)
    st_store(., st_addvar("double", "x2"), x2)
end
keep if !missing(x1)
replace t = _n
tsset t
pccf ex8_11 x1 x2 110

* Section 8.6 -- Yule-Walker AR(1) on the double-exponential AR(1)
simload sec8_6
pyw1 sec8_6_yw x
mata:
real scalar q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1) * p + 1
    lo = floor(h)
    return(lo >= rows(s) ? s[rows(s)] : s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
real scalar yw1(real colvector x)
{
    real colvector c
    c = x :- mean(x)
    return((c[|2 \ rows(c)|]' * c[|1 \ rows(c) - 1|]) / (c' * c))
}
void pq(string scalar id, real colvector f)
{
    st_numscalar("m_", mean(f)); st_numscalar("s_", sqrt(variance(f)))
    st_numscalar("q1_", q7(f, .025)); st_numscalar("q2_", q7(f, .975))
}
end
* the 1,000 Monte Carlo series (100 rows each)
preserve
import delimited using "$sim/sec8_6_mc.csv", clear asdouble
mata:
    X = colshape(st_data(., "x"), 100)'
    f = J(cols(X), 1, .)
    for (j = 1; j <= cols(X); j++) f[j] = yw1(X[., j])
    pq("mc", f)
end
pnum sec8_6_mc mean m_ sd s_ q025 q1_ q975 q2_
restore
* the 500 bootstrap resamples of the Yule-Walker residuals (ar.boot)
mata:
    x = st_data(., "x")
    m = mean(x); xc = x :- m
    ph = yw1(x)
    e = xc[|2 \ rows(xc)|] - ph * xc[|1 \ rows(xc) - 1|]
end
import delimited using "$sim/sec8_6_boot.csv", clear
mata:
    I = colshape(st_data(., "i"), rows(x) - 1)'
    f = J(cols(I), 1, .)
    for (b = 1; b <= cols(I); b++) {
        xs = xc
        for (t = 2; t <= rows(x); t++) xs[t] = ph * xs[t - 1] + e[I[t - 1, b]]
        f[b] = yw1(xs :+ m)
    }
    pq("boot", f)
end
pnum sec8_6_boot mean m_ sd s_ q025 q1_ q975 q2_

* Example 8.12 -- threshold autoregression for the change in flu mortality
tsload flu
generate double d = D.flu
forvalues k = 1/4 {
    generate double L`k' = L`k'.d
}
keep if !missing(L4)
threshold d, threshvar(L1) regionvars(L1 L2 L3 L4)
matrix T = e(thresholds)
scalar thr = T[1,2]
pnum ex8_12_thr threshold thr ssr e(ssr)
regress d L1 L2 L3 L4 if L1 <= thr
pex ex8_12_low
regress d L1 L2 L3 L4 if L1 > thr
pex ex8_12_high

parity_close
