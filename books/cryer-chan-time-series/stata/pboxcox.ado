*! pboxcox.ado -- TSA's BoxCox.ar(y) with method "mle" (book-local parity helper)
* pboxcox <id> <var>: the series is divided by max|y| + 1 (as TSA). For each
* lambda = -2, -1.9, ..., 2 the transformed series is fitted by exact ML AR(p)
* (arima by BFGS, see _pbc_ar) for p = 0..P and the order with the smallest
* AIC = -2 ll + 2 (p + 2) is kept; the profile log likelihood is
* -n/2 ln(sigma^2) + (lambda - 1) sum ln(y_s). P is the AIC order of the log
* series among 0..min(n - 1, 12, floor(10 log10 n)). Terms ll1..ll41, mle,
* ci_lo, ci_hi (95% likelihood-ratio interval on the grid), order_max.
program define pboxcox
    args id v
    capture matrix drop _pbc_ar*
    quietly summarize `v'
    local n = r(N)
    local sc = max(abs(r(max)), abs(r(min))) + 1
    tempvar ys z
    quietly generate double `ys' = `v' / `sc'
    quietly generate double `z' = ln(`ys')
    quietly summarize `z'
    local sumlog = r(sum)
    _pbc_ar `z' `=min(`n' - 1, 12, floor(10 * log10(`n')))'
    local top = r(p)
    local best = .
    forvalues i = 0/40 {
        local lam = -2 + `i' / 10
        if `i' == 20 quietly replace `z' = ln(`ys')
        else quietly replace `z' = (`ys'^`lam' - 1) / `lam'
        _pbc_ar `z' `top'
        local ll`i' = -0.5 * `n' * ln(r(s2)) + (`lam' - 1) * `sumlog'
        file write pfile "`id',ll`=`i'+1'," %21.0g (`ll`i'') ",0" _n
        display as text "lambda " %4.1f `lam' ": AR(" r(p) "), profile log likelihood " %12.6f `ll`i''
        if `best' == . | `ll`i'' > `best' {
            local best = `ll`i''
            local imax = `i'
        }
    }
    local cut = `best' - 0.5 * invchi2(1, 0.95)
    local lo .
    forvalues i = 0/40 {
        if `ll`i'' >= `cut' {
            if `lo' == . local lo = -2 + `i' / 10
            local hi = -2 + `i' / 10
        }
    }
    file write pfile "`id',mle," %21.0g (-2 + `imax' / 10) ",0" _n
    file write pfile "`id',ci_lo," %21.0g (`lo') ",0" _n
    file write pfile "`id',ci_hi," %21.0g (`hi') ",0" _n
    file write pfile "`id',order_max," %21.0g (`top') ",0" _n
end

program define _pbc_ar, rclass
    * _pbc_ar <var> <P>: AIC order among exact ML AR(0..P) fits with a mean.
    * Each AR(k) starts from the AR coefficients of the previous call
    * (matrices _pbc_ar<k>; the previous lambda), with the current mean and
    * standard deviation; the starting point does not change the maximum,
    * only the number of Newton-Raphson steps. If that start fails, Stata's
    * default start, then white noise. BFGS without the nrtolerance
    * criterion: for the AR(12) of the electricity series Newton-Raphson sits
    * at the maximum but finds the numerical Hessian not concave and runs to
    * its iteration limit (150 s a fit); only e(ll) and sigma are used here.
    local opt technique(bfgs) nonrtolerance tolerance(1e-12) ltolerance(1e-14) iterate(1000) vce(opg)
    args z P
    quietly summarize `z'
    local n = r(N)
    local m = r(mean)
    local v0 = r(Var) * (r(N) - 1) / r(N)
    local s2 = `v0'
    local best = `n' * ln(`v0') + 4 + `n' + `n' * ln(2 * _pi)
    local p 0
    tempname b0
    forvalues k = 1/`P' {
        local rc 1
        capture confirm matrix _pbc_ar`k'
        if !_rc {
            matrix `b0' = (`m', _pbc_ar`k', sqrt(`v0'))
            capture arima `z', ar(1/`k') `opt' from(`b0', copy)
            local rc = _rc
            if !`rc' & !e(converged) local rc 1
        }
        if `rc' {
            capture arima `z', ar(1/`k') `opt'
            local rc = _rc
            if !`rc' & !e(converged) local rc 1
        }
        if `rc' {
            matrix `b0' = (`m', J(1, `k', 0), sqrt(`v0'))
            quietly arima `z', ar(1/`k') `opt' from(`b0', copy)
        }
        matrix _pbc_ar`k' = e(b)
        matrix _pbc_ar`k' = _pbc_ar`k'[1, 2..`k'+1]
        local aic = -2 * e(ll) + 2 * (`k' + 2)
        if `aic' < `best' {
            local best = `aic'
            local p = `k'
            local s2 = (_b[sigma:_cons])^2
        }
    }
    return scalar p = `p'
    return scalar s2 = `s2'
end
