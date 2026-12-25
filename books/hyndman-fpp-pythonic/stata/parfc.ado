*! parfc -- after arima on a tsset sample: h-step dynamic forecasts of the
*! level of y and their standard errors sigma*(sum_{j<h} psi_j^2)^(1/2),
*! with psi the weights of phi(B)Phi(B^s)(1-B)^d(1-B^s)^D y = theta(B)Theta(B^s)e.
*! Written as f1..fh with the standard error in the se column; the
*! appended observations are dropped afterwards. With last(#) the future
*! observations (with their regressors) are already in the data after
*! observation #, and they are kept.
*! exact: the standard errors for the finite sample, what the Kalman filter
*! (R's predict.Arima, statsforecast) gives: the variance of the h future
*! values of the differenced series given the observed ones, from the
*! autocovariances of the ARMA model at arima's estimates, then summed up to
*! the level. The formula above is its limit for a long series; the two differ
*! when a moving-average root is close to the unit circle.
program define parfc
    version 18
    syntax anything(name=id) , H(integer) [D(integer 0) SD(integer 0) S(integer 1) Last(integer 0) EXACT]
    local n = cond(`last' > 0, `last', _N)
    tempvar f
    if `last' == 0 quietly tsappend, add(`h')
    quietly predict double `f', y dynamic(`=`n'+1')
    mata: _parfc(`h', `d', `sd', `s')
    if "`exact'" != "" mata: _parfc_exact(`h', `d', `sd', `s', `=e(N)')
    forvalues j = 1/`h' {
        file write pfile "`id',f`j'," %21.0g (`f'[`n'+`j']) "," %21.0g (_parfc_se[`j',1]) _n
    }
    if `last' == 0 quietly drop in `=`n'+1'/l
end

mata:
real rowvector _parfc_poly(string scalar eq, string scalar kind, real scalar step,
                           real matrix b, string matrix cs)
{
    real rowvector p
    real scalar i, lag
    string scalar nm
    p = (1)
    for (i = 1; i <= cols(b); i++) {
        if (cs[i, 1] != eq) continue
        nm = cs[i, 2]
        if (!strmatch(nm, "*." + kind)) continue
        lag = (substr(nm, 1, 2) == "L." ? 1 : strtoreal(substr(nm, 2, strpos(nm, ".") - 2)))
        if (cols(p) < lag * step + 1) p = p, J(1, lag * step + 1 - cols(p), 0)
        p[lag * step + 1] = (kind == "ar" ? -b[i] : b[i])
    }
    return(p)
}

void _parfc(real scalar H, real scalar d, real scalar D, real scalar s)
{
    real matrix b
    string matrix cs
    real rowvector a, m, psi
    real scalar j, i, sig, acc
    b = st_matrix("e(b)")
    cs = st_matrixcolstripe("e(b)")
    a = polymult(_parfc_poly("ARMA", "ar", 1, b, cs),
                 _parfc_poly("ARMA" + strofreal(s), "ar", s, b, cs))
    m = polymult(_parfc_poly("ARMA", "ma", 1, b, cs),
                 _parfc_poly("ARMA" + strofreal(s), "ma", s, b, cs))
    for (i = 1; i <= d; i++) a = polymult(a, (1, -1))
    for (i = 1; i <= D; i++) a = polymult(a, (1, J(1, s - 1, 0), -1))
    a = Re(a), J(1, H, 0)
    m = Re(m), J(1, H, 0)
    psi = J(1, H, 0)
    psi[1] = 1
    for (j = 2; j <= H; j++) {
        acc = m[j]
        for (i = 2; i <= j; i++) acc = acc - a[i] * psi[j - i + 1]
        psi[j] = acc
    }
    sig = b[cols(b)]
    st_matrix("_parfc_se", (sig * sqrt(runningsum(psi:^2)))')
}

void _parfc_exact(real scalar H, real scalar d, real scalar D, real scalar s, real scalar n)
{
    real matrix b, G, E, C
    string matrix cs
    real rowvector a, m, u, psi, gam
    real scalar J, i, j
    b = st_matrix("e(b)")
    cs = st_matrixcolstripe("e(b)")
    a = Re(polymult(_parfc_poly("ARMA", "ar", 1, b, cs), _parfc_poly("ARMA" + strofreal(s), "ar", s, b, cs)))
    m = Re(polymult(_parfc_poly("ARMA", "ma", 1, b, cs), _parfc_poly("ARMA" + strofreal(s), "ma", s, b, cs)))
    // psi weights of the differenced series until they vanish
    J = 5000
    psi = m, J(1, J + n + H - cols(m), 0)
    for (j = 2; j <= cols(psi); j++)
        for (i = 2; i <= min((j, cols(a))); i++) psi[j] = psi[j] - a[i] * psi[j - i + 1]
    gam = J(1, n + H, .)
    for (j = 0; j < n + H; j++) gam[j + 1] = b[cols(b)]^2 * (psi[|1 \ J|] * psi[|1 + j \ J + j|]')
    G = Toeplitz(gam', gam)
    E = G[|n + 1, n + 1 \ n + H, n + H|] - G[|n + 1, 1 \ n + H, n|] * invsym(G[|1, 1 \ n, n|]) * G[|1, n + 1 \ n, n + H|]
    // level = differenced series filtered by 1/((1-B)^d (1-B^s)^D)
    u = 1
    for (i = 1; i <= d; i++) u = polymult(u, (1, -1))
    for (i = 1; i <= D; i++) u = polymult(u, (1, J(1, s - 1, 0), -1))
    u = u, J(1, H, 0)
    C = luinv(Toeplitz(u[|1 \ H|]', (1, J(1, H - 1, 0))))
    st_matrix("_parfc_se", sqrt(diagonal(C * E * C')))
}
end
