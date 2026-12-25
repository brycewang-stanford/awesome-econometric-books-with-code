* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 4 -- ARMA models (ch04.do). The simulated series are written by
* ch04_arma.py (run it first). arima: Newton-Raphson with tight tolerances
* ($tight), OPG standard errors.
clear all
do tsda_setup.do
parity_open ch04

* Example 4.10 -- parameter redundancy
simload ex4_10
arima x, arima(1,0,1) $tight
parima ex4_10

* Example 4.11 -- roots of 1 - .3z - .4z^2 and 1 + .5z
mata:
    r = sort(Re(polyroots((1, -.3, -.4)))', 1)
    st_numscalar("r1", r[1]); st_numscalar("r2", r[2])
    st_numscalar("m1", Re(polyroots((1, .5))))
end
pnum ex4_11 ar_root1 r1 ar_root2 r2 ma_root m1

* Examples 4.3, 4.12 and 4.19 -- psi- and pi-weights, ACF and PACF of given
* ARMA models: arima with the coefficients fixed by constraints, then irf
* (parmaw.ado)
parmaw ex4_3_psi, ar(1.5 -.75) lags(50) what(psi)
parmaw ex4_12_psi, ar(.8) ma(-.5) lags(10) what(psi)
parmaw ex4_12_pi, ar(.8) ma(-.5) lags(10) what(pi)
parmaw ex4_12_rw, ar(1) lags(20) what(psi)
parmaw ex4_19_acf, ar(1.5 -.75) lags(24) what(acf) steps(1000)
* beyond lag 2 the PACF of an AR(2) is zero (rounding noise on both sides)
parmaw ex4_19_pacf, ar(1.5 -.75) lags(2) what(pacf) steps(1000)

* Example 4.22 -- Recruitment ACF/PACF and AR(2) by OLS
tsload soirec
pacf ex4_22_acf rec 48 yw
regress rec L.rec L2.rec
pex ex4_22

* Example 4.25 -- Yule-Walker AR(2): ar.yw's var.pred = c0 prod(1 - pacf^2) n/(n-p-1)
quietly corrgram rec, lags(2)
matrix AC = r(AC)
quietly summarize rec
scalar n = r(N)
scalar xbar = r(mean)
scalar c0 = r(Var) * (n - 1) / n
mata:
    r = st_matrix("AC")
    R = (1, r[1] \ r[1], 1)
    phi = lusolve(R, r')
    c0 = st_numscalar("c0"); n = st_numscalar("n")
    vp = c0 * (1 - phi[2]^2) * (1 - r[1]^2) * n / (n - 3)
    V = luinv(R * c0) * vp / n
    st_numscalar("vp", vp)
    st_matrix("phi", phi')
    st_matrix("Vyw", V)
end
forvalues j = 1/2 {
    file write pfile "ex4_25,ar`j'," %21.0g (phi[1,`j']) "," %21.0g (sqrt(Vyw[`j',`j'])) _n
}
pnum ex4_25_var mean xbar var_pred vp

* Example 4.34 -- AR(2) by maximum likelihood and 24 forecasts
arima rec, ar(1/2) $tight
parima ex4_34
local n = _N
tsappend, add(24)
predict double f, y dynamic(`=`n'+1')
predict double m, mse dynamic(`=`n'+1')
forvalues h = 1/24 {
    file write pfile "ex4_34_fcast,h`h'," %21.0g (f[`n'+`h']) "," %21.0g (sqrt(m[`n'+`h'])) _n
}

* Example 4.26 -- lag-one sample ACF of 10,000 MA(1) series (100 rows each)
import delimited using "$sim/ex4_26.csv", clear asdouble
mata:
    X = colshape(st_data(., "x"), 100)'
    R = J(cols(X), 1, .)
    for (j = 1; j <= cols(X); j++) {
        x = X[., j] :- mean(X[., j])
        R[j] = (x[|2 \ rows(x)|]' * x[|1 \ rows(x) - 1|]) / (x' * x)
    }
    st_numscalar("first", R[1]); st_numscalar("mr", mean(R))
    st_numscalar("pex", mean(abs(R) :>= .5))
end
pnum ex4_26 first first mean_r1 mr p_exceed pex

* Examples 4.28 and 4.29 -- MA(1) for the differenced log varve
tsload varve
generate double lv = ln(varve)
generate double dlv = D.lv
keep if !missing(dlv)
replace t = _n
tsset t
pacf ex4_28_acf dlv 36 yw
* conditional sum of squares (the book's Gauss-Newton; sp.arima method="condition"), then exact ML
arima dlv, ma(1) noconstant condition technique(nr) nrtolerance(1e-10) tolerance(1e-12) iterate(300)
pnum ex4_28_css theta _b[ARMA:L.ma]
arima dlv, ma(1) noconstant $tight
parima ex4_29

* Example 4.30 -- ARMA(3,3) fitted to white noise
* From arima's default start Newton-Raphson stops, "not concave", at a
* lower local maximum (log likelihood -1411.30, AR and MA terms nearly
* cancelling), so arimams.ado also starts it from 20 random points and keeps
* the highest likelihood; this is not Stata's default run.
simload ex4_30
arimams x, spec(arima(3,0,3)) starts(20) fit($tight)
* the maximum has a moving-average root on the unit circle. There the OPG matrix is
* nearly singular, the observed information is not (and R's arima reports the latter):
* vce(oim), from accurate derivatives at Stata's own maximum (tsfine.ado)
matrix b430 = e(b)
tsfine arima x, arima(3,0,3) from(b430, copy) vce(oim)
parima ex4_30
pnum ex4_30_ll ll e(ll)
* the estimates alone: the standard errors are degenerate at this point
pnum ex4_30_b mean _b[x:_cons] ar1 _b[ARMA:L.ar] ar2 _b[ARMA:L2.ar] ar3 _b[ARMA:L3.ar]
pnum ex4_30_b ma1 _b[ARMA:L.ma] ma2 _b[ARMA:L2.ma] ma3 _b[ARMA:L3.ma] sd _b[sigma:_cons]

* Example 4.33 -- AR(1) and AR(2) for a simulated AR(1)
simload ex4_33
arima x, ar(1) noconstant $tight
parima ex4_33_ar1
arima x, ar(1/2) noconstant $tight
parima ex4_33_ar2

* Example 4.42 -- argument and period of the root of 1 - 1.5z + .75z^2
mata:
    z = polyroots((1, -1.5, .75))
    z1 = select(z, Im(z) :> 0)
    a = arg(z1) / (2 * pi())
    st_numscalar("re", Re(z1)); st_numscalar("im", Im(z1)); st_numscalar("a", a)
end
pnum ex4_42 re re im im arg a period 1/a

parity_close
