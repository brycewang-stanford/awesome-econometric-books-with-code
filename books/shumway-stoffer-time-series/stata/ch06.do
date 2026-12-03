* Shumway and Stoffer (5e), Chapter 6 -- state space models (ch06.do).
* Examples 6.5 and 6.6 read the NumPy draws of ch06_state_space.py (run it first).
clear all
do ss_setup.do
parity_open ch06

* Example 6.5 -- Kalman filter and smoother for a random walk plus noise:
* x_t = x_(t-1) + w_t, y_t = x_t + v_t, Q = R = 1, x_0 ~ N(0, 1)
import delimited using "$sim/ex6_5.csv", clear asdouble
mata:
    y = st_data(., "y"); n = rows(y)
    xp = Pp = xf = Pf = xs = Ps = J(n, 1, .)
    x = 0; P = 1
    for (t = 1; t <= n; t++) {
        xp[t] = x; Pp[t] = P + 1
        K = Pp[t] / (Pp[t] + 1)
        xf[t] = xp[t] + K * (y[t] - xp[t]); Pf[t] = (1 - K) * Pp[t]
        x = xf[t]; P = Pf[t]
    }
    xs[n] = xf[n]; Ps[n] = Pf[n]
    for (t = n; t >= 2; t--) {
        J1 = Pf[t - 1] / Pp[t]
        xs[t - 1] = xf[t - 1] + J1 * (xs[t] - xp[t])
        Ps[t - 1] = Pf[t - 1] + J1^2 * (Ps[t] - Pp[t])
    }
    st_matrix("KS", (xp, sqrt(Pp), xf, sqrt(Pf), xs, sqrt(Ps)))
end
local j = 1
foreach k in pred filt smooth {
    local p = substr("`k'", 1, 1)
    forvalues t = 1/`=rowsof(KS)' {
        file write pfile "ex6_5_`k',`p'`t'," %21.0g (KS[`t',`j']) "," %21.0g (KS[`t',`j'+1]) _n
    }
    local j = `j' + 2
}

* Example 6.6 -- AR(1) observed with noise, by maximum likelihood
import delimited using "$sim/ex6_6.csv", clear asdouble
generate t = _n
tsset t
constraint 1 [y]x = 1
sspace (x L.x, state noconstant) (y x, noconstant), constraints(1) ///
    technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000)
* e(b): x:L.x, y:x (constrained to 1), var(x), var(y)
local j = 0
foreach k in phi . sigw2 sigv2 {
    local ++j
    if "`k'" == "." continue
    file write pfile "ex6_6,`k'," %21.0g (el(e(b),1,`j')) "," %21.0g (sqrt(el(e(V),`j',`j'))) _n
}
file write pfile "ex6_6,_N," %21.0g (e(N)) "," _n

* Example 6.13 -- mortality regressions
ssload mort
arima cmort time, ar(1/2) $tight
parima ex6_13_prelim
regress cmort time
predict double dM, residuals
generate double dM1 = L.dM
generate double dM2 = L2.dM
generate double M1 = L.cmort
generate double M2 = L2.cmort
generate double T1 = L.tempr
generate double P = part
generate double P4 = L4.part
* regressions with white-noise errors: the start (least squares) is the
* maximum, which the tight tolerances of $tight never certify
arima dM dM1 dM2 T1 P P4, vce(opg)
parima ex6_13_detr
arima cmort M1 M2 T1 P P4 time, vce(opg)
parima ex6_13

* Example 6.19 -- two-regime switching AR(2) for the change in flu mortality
ssload flu
generate double d = D.flu
* From its default start mswitch stops at a local maximum (log likelihood
* 160.9); started near the higher one that StatsPAI's multistart finds
* (225.2), it climbs to it. Starting values, rounded: state 1 calm, state 2
* epidemic; lnsigma; the p11 and p21 equations are logit(p12) and logit(p22).
quietly mswitch dr d, switch(L.d L2.d) varswitch states(2)
matrix b0 = e(b)
local j = 0
foreach v in .3 .1 .006 -.3 -1.6 .2 ln(.024) ln(.11) ln(.07/.93) ln(.7/.3) {
    local ++j
    matrix b0[1,`j'] = `v'
}
mswitch dr d, switch(L.d L2.d) varswitch states(2) from(b0) ///
    tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12) iterate(1000)
* export by state as StatsPAI orders them (by increasing constant):
* cons, ar1, ar2 per state; sigma1, sigma2; p11, p21 (delta-method SEs)
tempname b V
matrix `b' = e(b)
matrix `V' = e(V)
local lo = cond(`b'[1,3] < `b'[1,6], 1, 2)
local hi = 3 - `lo'
foreach s in `lo' `hi' {
    local k = cond(`s' == `lo', 1, 2)
    foreach j in 3 1 2 {
        local c = (`s' - 1) * 3 + `j'
        local nm = cond(`j' == 3, "cons", "ar`j'") + "_s`k'"
        file write pfile "ex6_19,`nm'," %21.0g (`b'[1,`c']) "," %21.0g (sqrt(`V'[`c',`c'])) _n
    }
}
foreach s in `lo' `hi' {
    local c = 6 + `s'
    local k = cond(`s' == `lo', 1, 2)
    file write pfile "ex6_19,sigma_s`k'," %21.0g (exp(`b'[1,`c'])) "," %21.0g (exp(`b'[1,`c']) * sqrt(`V'[`c',`c'])) _n
}
* p11 = 1/(1+exp(b9)); p21 = 1/(1+exp(b10)); in StatsPAI's labels p_lo,lo and p_hi,lo
foreach s in `lo' `hi' {
    local c = 8 + `s'
    local p = 1 / (1 + exp(`b'[1,`c']))
    local pp = cond(`lo' == 1, `p', 1 - `p')
    file write pfile "ex6_19,p`s'1," %21.0g (`pp') "," %21.0g (`p' * (1 - `p') * sqrt(`V'[`c',`c'])) _n
}
file write pfile "ex6_19,ll," %21.0g (e(ll)) ",0" _n
file write pfile "ex6_19,_N," %21.0g (e(N)) "," _n

parity_close
