* Cryer and Chan (2nd ed.), Chapter 12 -- Heteroscedasticity models (ch12.do).
* The simulated GARCH series is drawn by ch12_garch.py (run it first).
clear all
do tsa_setup.do
parity_open ch12

* Exhibits 12.2-12.5 -- CREF returns
tsaload cref
generate double lc = ln(cref)
generate double r = 100 * D.lc
drop in 1
replace t = _n
tsset t
generate double ra = abs(r)
generate double r2 = r^2
pacf ex12_3_r r 26 yw
pacf ex12_5_abs ra 26 yw
pacf ex12_7_sq r2 26 yw
plb ex12_9_mcleodli r2 0 1/26
pmom ex12_10_moments r

* Exhibits 12.15-12.30 -- GARCH(1,1), GARCH(1,2)
arch r, noconstant arch(1) garch(1) $tight
parch ex12_25_m1
psc ex12_25_m1_ll e(ll)
predict double v, variance
generate double z = r / sqrt(v)
generate double z2 = z^2
generate double za = abs(z)
plb ex12_28_gbox_sq z2 0 5 10 15 20
plb ex12_31_gbox_abs za 0 5 10 15 20
quietly swilk z
pnum ex12_31_normality W r(W)
pmom ex12_31_normality z
* GARCH(1,2): Stata's arch does not restrict the signs (alpha1 < 0 here)
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch r, noconstant arch(1/2) garch(1) $tight
parch ex12_30_m2
psc ex12_30_m2_ll e(ll)

* Exhibits 12.6-12.14 -- simulated GARCH(1,1)
simload garch11
generate double xa = abs(x)
generate double x2 = x^2
pacf ex12_13_sim x 26 yw
pacf ex12_15_sim_abs xa 26 yw
pacf ex12_17_sim_sq x2 26 yw
arima xa, ar(1) ma(1) $tight
parima ex12_22_abs_arma11
arch x, noconstant arch(1) garch(1) $tight
parch ex12_24_g11
* GARCH(2,2): Newton-Raphson from the default start does not converge (the
* likelihood is not concave there); BFGS first reaches the maximum
arch x, noconstant arch(1/2) garch(1/2) technique(bfgs 50 nr 200) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parch ex12_23_g22
psc ex12_23_g22_ll e(ll)

* Exhibit 12.34 -- Hong Kong dollar
tsaload usd_hkd
arima hkrate outlier1, ar(1) $tight
parima ex12_34_hk
predict double e, residuals
generate double e2 = e^2
plb ex12_34_mcleodli e2 0 1/26

* Exhibit 12.35 -- SAS proc autoreg: hkrate = outlier1 (no intercept), AR(1)
* errors, GARCH(3,1) (SAS's p = 3 GARCH and q = 1 ARCH terms). Newton-Raphson
* alone stops short; BFGS first converges
arch hkrate outlier1, noconstant ar(1) arch(1) garch(1/3) technique(bfgs 50 nr 200) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parch ex12_35_hk_garch
psc ex12_35_hk_garch_ll e(ll)

parity_close
