*! arimacf.ado -- arima started from Stata's own smaller models (book-local)
* arimacf <depvar>, p(#) q(#) [fit(<maximize and vce options>)]
* The likelihood of an ARMA(p,q) often has its highest maximum where a pair of
* complex autoregressive roots nearly cancels a pair of moving-average roots.
* Random starts seldom fall there. An ARMA(p-2,q-2) model multiplied on both
* sides by the same factor 1 - 2 r cos(w) L + r^2 L^2 has the same likelihood,
* and the climb starts from that point. The starts are built from estimates
* this program saved for the smaller models (matrices ACF_p_q), all of them
* Stata's:
*   ARMA(p-2,q-2) times the factor with r = .97 and w = pi*k/6, k = 1, ..., 5
*   ARMA(p-1,q-1) times 1 - .97 L and 1 + .97 L
*   ARMA(p-1,q) and ARMA(p,q-1) with a zero added
* Call it after arimams (or arima) for the same model: e() then holds the
* higher of the two fits. Only converged fits with a stationary
* autoregression and moving-average roots on or outside the unit circle count.
* r(ll0): log likelihood before; r(ll): after.
program define arimacf, rclass
    syntax varname, P(integer) Q(integer) [FIT(string)]
    if `p' > 0 local spec `spec' ar(1/`p')
    if `q' > 0 local spec `spec' ma(1/`q')
    local search technique(bhhh 15 bfgs 150) iterate(165)
    local polish technique(bfgs) iterate(300) tolerance(1e-9) ltolerance(1e-12)
    tempname best b ll0 llbest ll
    tempname held
    scalar `ll0' = e(ll)
    scalar `llbest' = e(ll)
    matrix `best' = e(b)
    _estimates hold `held'
    local moved 0
    local n 0
    foreach k of numlist 1/9 {
        if `k' <= 5 {
            local from ACF_`=`p'-2'_`=`q'-2'
            local c1 = 2*.97*cos(_pi*`k'/6)
            local c2 = -.97^2
        }
        else if `k' <= 7 {
            local from ACF_`=`p'-1'_`=`q'-1'
            local c1 = cond(`k' == 6, .97, -.97)
            local c2 0
        }
        else {
            local from = cond(`k' == 8, "ACF_`=`p'-1'_`q'", "ACF_`p'_`=`q'-1'")
            local c1 0
            local c2 0
        }
        capture confirm matrix `from'
        if _rc continue
        local ++n
        local pp = cond(`k' <= 5, `p' - 2, cond(`k' == 9, `p', `p' - 1))
        mata: arimacf_start("`from'", `pp', `p', `q', `c1', `c2', "`b'")
        capture quietly arima `varlist', `spec' `search' from(`b', copy)
        if _rc continue
        if e(ll) < `llbest' - .05 continue
        matrix `b' = e(b)
        capture quietly arima `varlist', `spec' `polish' from(`b', copy)
        if _rc continue
        scalar `ll' = e(ll)
        matrix `b' = e(b)
        mata: arimacf_ok("`b'", `p', `q', "inside")
        if !`inside' | `ll' <= `llbest' + 1e-6 continue
        scalar `llbest' = `ll'
        matrix `best' = `b'
        local moved 1
    }
    if !`moved' _estimates unhold `held'
    else {
        * the reported fit: the book's command, started at the best point
        capture quietly arima `varlist', `spec' `fit' from(`best', copy)
        if _rc | e(ll) < `llbest' - 1e-6 quietly arima `varlist', `spec' `polish' from(`best', copy)
        _estimates drop `held'
    }
    matrix ACF_`p'_`q' = e(b)
    display as text "arimacf ARMA(`p',`q'): log likelihood " %12.6f `ll0' " before, " %12.6f e(ll) " after (`n' starts)"
    return scalar ll0 = `ll0'
    return scalar ll = e(ll)
end

mata:
mata set matastrict off
// coefficients (constant, ar, ma, sigma) of the model in `from', whose
// autoregressive order is pp, times 1 - c1 L - c2 L^2 on both sides, padded
// with zeros to ARMA(p,q)
void arimacf_start(string scalar from, real scalar pp, real scalar p, real scalar q,
                   real scalar c1, real scalar c2, string scalar to)
{
    b = st_matrix(from)
    k = cols(b)
    a = (pp > 0 ? -b[2..(1 + pp)] : J(1, 0, .))
    m = (k - 2 > pp ? b[(2 + pp)..(k - 1)] : J(1, 0, .))
    f = (c2 != 0 ? (1, -c1, -c2) : (1, -c1))
    A = polymult((1, a), f)
    M = polymult((1, m), f)
    A = (A, J(1, 10, 0))
    M = (M, J(1, 10, 0))
    out = b[1]
    if (p > 0) out = out, -A[2..(p + 1)]
    if (q > 0) out = out, M[2..(q + 1)]
    st_matrix(to, (out, b[k]))
}
void arimacf_ok(string scalar name, real scalar p, real scalar q, string scalar res)
{
    b = st_matrix(name)
    ok = 1
    if (p > 0) if (min(abs(polyroots((1, -b[2..(1 + p)])))) < 1 + 1e-6) ok = 0
    if (q > 0) if (min(abs(polyroots((1, b[(2 + p)..(1 + p + q)])))) < 1 - 1e-4) ok = 0
    st_local(res, strofreal(ok))
}
end
