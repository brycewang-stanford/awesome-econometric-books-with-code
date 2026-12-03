*! parfc -- after arima on a tsset sample: h-step dynamic forecasts of the
*! level of y and their standard errors sigma*(sum_{j<h} psi_j^2)^(1/2),
*! with psi the weights of phi(B)Phi(B^s)(1-B)^d(1-B^s)^D y = theta(B)Theta(B^s)e.
*! Written as f1..fh with the standard error in the se column; the
*! appended observations are dropped afterwards. With last(#) the future
*! observations (with their regressors) are already in the data after
*! observation #, and they are kept.
program define parfc
    version 18
    syntax anything(name=id) , H(integer) [D(integer 0) SD(integer 0) S(integer 1) Last(integer 0)]
    local n = cond(`last' > 0, `last', _N)
    tempvar f
    if `last' == 0 quietly tsappend, add(`h')
    quietly predict double `f', y dynamic(`=`n'+1')
    mata: _parfc(`h', `d', `sd', `s')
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
end
