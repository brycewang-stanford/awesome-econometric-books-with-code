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
matrix list h
* npregress stops where its search starts, at 243.29, although the leave-one-out
* criterion is lower elsewhere. The reference is therefore the minimum over
* bandwidths from 100 to 4,000, by a search on ever finer grids
mata:
real scalar llcv(real colvector y, real colvector x, real scalar h)
{
    real colvector z, w; real scalar i, n, s0, s1, s2, t0, t1, det, cv, m
    n = rows(y); cv = 0; m = 0
    for (i = 1; i <= n; i++) {
        z = (x :- x[i])/h
        w = (abs(z) :< 1) :* (0.75*(1 :- z:^2)); w[i] = 0
        s0 = sum(w); s1 = sum(w:*z); s2 = sum(w:*z:^2)
        t0 = sum(w:*y); t1 = sum(w:*z:*y); det = s0*s2 - s1^2
        if (det > 1e-10*s0*s2 & s0 > 0) {
            cv = cv + (y[i] - (s2*t0 - s1*t1)/det)^2; m++
        }
    }
    return(cv/m)
}
real scalar cvmin(real colvector y, real colvector x)
{
    real colvector g, c; real scalar lo, hi, step, j, b; real matrix k
    lo = 100; hi = 4000; step = 10
    while (step > 1e-4) {
        g = range(lo, hi, step); c = J(rows(g), 1, .)
        for (j = 1; j <= rows(g); j++) c[j] = llcv(y, x, g[j])
        minindex(c, 1, j = ., k = .); b = g[j[1]]
        lo = b - step; hi = b + step; step = step/10
    }
    return(b)
}
y = st_data(., "earnings"); x = st_data(., "hours")
st_numscalar("hm", cvmin(y, x))
printf("criterion at 243.29: %12.0f, at %9.3f: %12.0f\n", llcv(y, x, st_matrix("h")[1,1]), st_numscalar("hm"), llcv(y, x, st_numscalar("hm")))
end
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
predict double yhatnpseries
psum sec27_4_series_fit yhatnpseries
margins, at(hours=(1000(1000)3000))
pmg sec27_4_series_at
* criterion(cv) starts at one knot and stops at 3, a local minimum. The
* reference is the number of knots with the lowest leave-one-out criterion
* among 0 to 8 (0 is a plain cubic), knots at npregress's percentiles
preserve
scalar cvbest = .
generate double z = hours/1000
forvalues k = 0/8 {
    capture drop kn_*
    if `k' > 0 {
        local pc
        forvalues j = 1/`k' {
            local pc `pc' `=100*`j'/(`k' + 1)'
        }
        _pctile z, percentiles(`pc')
        forvalues j = 1/`k' {
            generate double kn_`j' = max(z - r(r`j'), 0)^3
        }
    }
    capture unab kv : kn_*
    if `k' == 0 local kv
    quietly regress earnings c.z##c.z##c.z `kv'
    quietly predict double r_k, residuals
    quietly predict double h_k, leverage
    quietly generate double cv_k = (r_k/(1 - h_k))^2
    quietly summarize cv_k
    display "knots `k': criterion " %12.0f r(mean)
    if r(mean) < cvbest {
        scalar cvbest = r(mean)
        scalar kbest = `k'
    }
    drop r_k h_k cv_k
}
restore
psc sec27_4_series_knots kbest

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
