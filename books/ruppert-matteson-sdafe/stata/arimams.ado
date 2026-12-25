*! arimams.ado -- arima from many starting values (book-local)
* arimams <arima command line>, spec(<ARMA options>) [starts(30) fit(<maximize
* and vce options>) seed(1)]
* Runs arima from its own start, then from random starts for the ARMA
* coefficients, and leaves the fit with the highest log likelihood in e().
* The starts are neutral: the partial autocorrelations of every lag
* polynomial are drawn uniformly on (-.95, .95), so each start is stationary
* and invertible; the other coefficients and sigma start at arima's own
* estimates. Not used are fits that do not converge, whose moving average is
* not invertible (a root on the unit circle is allowed), or whose
* autoregression is not stationary: arima can end there, but the likelihood it
* reports is then not that of a stationary process.
* r(ll0): log likelihood from arima's own start (missing if it failed);
* r(ll): the highest one; r(hits): how many runs reached it.
program define arimams, rclass
    syntax anything(everything) [, SPEC(string) STARTs(integer 30) FIT(string) SEED(integer 1)]
    set seed `seed'
    local search technique(bhhh 15 bfgs 150) iterate(165)
    local polish technique(bfgs) iterate(300) tolerance(1e-9) ltolerance(1e-12)
    tempname b0 best b ll0 llbest ll
    scalar `ll0' = .
    scalar `llbest' = .
    capture quietly arima `anything', `spec' `fit'
    local ok = _rc == 0
    if `ok' {
        matrix `b0' = e(b)
        mata: st_local("inv", strofreal(arimams_ok("`b0'")))
        if e(converged) == 1 {
            scalar `ll0' = e(ll)
            if `inv' {
                scalar `llbest' = e(ll)
                matrix `best' = `b0'
            }
        }
    }
    else {
        quietly arima `anything', `spec' iterate(0)
        matrix `b0' = e(b)
    }
    local hits = `llbest' < .
    forvalues s = 1/`starts' {
        matrix `b' = `b0'
        mata: arimams_draw("`b'")
        capture quietly arima `anything', `spec' `search' from(`b', copy)
        if _rc continue
        if e(converged) != 1 | e(ll) < `llbest' - .05 & `llbest' < . continue
        * close to the best so far: climb to the top before comparing
        matrix `b' = e(b)
        capture quietly arima `anything', `spec' `polish' from(`b', copy)
        if _rc continue
        scalar `ll' = e(ll)
        matrix `b' = e(b)
        mata: st_local("inv", strofreal(arimams_ok("`b'")))
        if !`inv' continue
        if `llbest' >= . | `ll' > `llbest' + 1e-4 {
            scalar `llbest' = `ll'
            matrix `best' = `b'
            local hits 1
        }
        else if abs(`ll' - `llbest') <= 1e-4 local ++hits
    }
    if `llbest' >= . error 430
    * the reported fit: the book's command, started at the best point
    capture quietly arima `anything', `spec' `fit' from(`best', copy)
    if _rc | abs(e(ll) - `llbest') > 1e-3 {
        capture quietly arima `anything', `spec' `polish' from(`best', copy)
        if _rc | abs(e(ll) - `llbest') > 1e-3 quietly arima `anything', `spec' iterate(0) from(`best', copy)
    }
    display as text "arimams `anything', `spec': log likelihood " %12.6f `ll0' " from arima's own start, " ///
        %12.6f e(ll) " the highest (`hits' of `=`starts'+1' runs)"
    return scalar ll0 = `ll0'
    return scalar ll = e(ll)
    return scalar hits = `hits'
end

mata:
mata set matastrict off
// positions of the coefficients of each lag polynomial in e(b): one row
// (first, last, 1 if moving average) per polynomial
real matrix arimams_poly(string scalar name)
{
    st = st_matrixcolstripe(name)
    out = J(0, 3, .)
    prev = ""
    for (j = 1; j <= rows(st); j++) {
        if (substr(st[j, 1], 1, 4) != "ARMA") {
            prev = ""
            continue
        }
        ma = substr(st[j, 2], -3, 3) == ".ma"
        key = st[j, 1] + strofreal(ma)
        if (key == prev) out[rows(out), 2] = j
        else out = out \ (j, j, ma)
        prev = key
    }
    return(out)
}
void arimams_draw(string scalar name)
{
    b = st_matrix(name)
    pol = arimams_poly(name)
    for (i = 1; i <= rows(pol); i++) {
        k = pol[i, 2] - pol[i, 1] + 1
        r = 1.9 * runiform(1, k) :- .95
        a = J(1, 0, .)
        for (m = 1; m <= k; m++) {
            if (m == 1) a = r[1]
            else a = (a - r[m] * a[(m - 1)..1], r[m])
        }
        b[1, pol[i, 1]..pol[i, 2]] = (pol[i, 3] ? -a : a)
    }
    st = st_matrixcolstripe(name)
    st_matrix(name, b)
    st_matrixcolstripe(name, st)
}
// 1 if the autoregressive roots are outside the unit circle and the
// moving-average roots outside or on it
real scalar arimams_ok(string scalar name)
{
    b = st_matrix(name)
    pol = arimams_poly(name)
    for (i = 1; i <= rows(pol); i++) {
        c = b[1, pol[i, 1]..pol[i, 2]]
        if (!pol[i, 3]) c = -c
        while (cols(c) > 1 & c[cols(c)] == 0) c = c[1..(cols(c) - 1)]
        if (cols(c) == 1 & c[1] == 0) continue
        if (min(abs(polyroots((1, c)))) < (pol[i, 3] ? 1 - 1e-4 : 1 + 1e-6)) return(0)
    }
    return(1)
}
end
