* Microeconometrics Using Stata (2nd ed.), Chapter 27: semiparametric
* regression -- Stata reference run of mus227semipar.do. The 5% sample is
* drawn by mus_data.py. semipar, sls, the bootstraps and graphs are left
* out.
clear all
do mus_setup.do
parity_open ch27

import delimited using "$mus/ch27_sample.csv", clear
tempfile keep
save `keep'
use "$mus/mus202psid92m", clear
drop if earnings == 0 | earnings == . | earnings > 145000
generate long row = _n
merge 1:1 row using `keep', keep(match) nogenerate
psum sec27_2_summ earnings hours age
regress earnings hours, vce(robust)
pex sec27_2_ols
npregress kernel earnings hours, kernel(epan2) noderivatives
matrix h = e(bwidth)
scalar hm = h[1,1]
psc sec27_3_bwidth hm
predict double m_llcv
psum sec27_3_llcv m_llcv
npregress kernel earnings hours, kernel(epan2) meanbwidth(243, copy) noderivatives
predict double m_ll243
psum sec27_3_ll243 m_ll243
npregress kernel earnings hours, kernel(epan2) estimator(constant) noderivatives meanbwidth(243, copy)
predict double m_lc243
psum sec27_3_lc243 m_lc243

* 27.4  Series regression: cubic spline, knots by cross-validation
npregress series earnings hours, spline criterion(cv)
psc sec27_4_series_knots e(order)
predict double yhatnpseries
psum sec27_4_series_fit yhatnpseries
margins, at(hours=(1000(1000)3000))
pmg sec27_4_series_at

* 27.5  The partially linear design: OLS with the correct quadratic
import delimited using "$mus/sim_ch14_semi.csv", clear asdouble
generate double x1 = n1
generate double x2 = n2 + 0.5*x1
generate double z = n3 + 0.5*x1
generate double zsq = z^2
generate double y = 1 + x1 + x2 + z + zsq + 2*e
regress y x1 x2 z zsq, vce(robust)
pex sec27_5_true

parity_close
