* Hayashi, Econometrics, Chapter 6: forward exchange rates (ch06.do).
clear all
do hy_setup.do
parity_open ch06

capture program drop trunc4
program define trunc4
    * OLS of ds on fp with the truncated-kernel S (4 lags), no small-sample factor
    args id
    quietly regress ds fp
    tempvar e
    quietly predict double `e', resid
    mata: _trunc4("`e'")
    file write pfile "`id',fp," %21.0g (_b[fp]) "," %21.0g (sqrt(V[1,1])) _n
    file write pfile "`id',_cons," %21.0g (_b[_cons]) "," %21.0g (sqrt(V[2,2])) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
mata:
void _trunc4(string scalar ev)
{
    X = st_data(., "fp"), J(st_nobs(), 1, 1)
    e = st_data(., ev)
    n = rows(X)
    G = X :* e
    S = G' * G / n
    for (j = 1; j <= 4; j++) {
        Gj = G[(j+1)..n, .]' * G[1..(n-j), .] / n
        S = S + Gj + Gj'
    }
    Sxxi = invsym(X' * X / n)
    st_matrix("V", Sxxi * S * Sxxi / n)
}
end

foreach c in yen dm pound {
    import delimited using "$csv/`c'.csv", clear asdouble
    gen week = _n
    tsset week
    gen double s = 100*ln(spot_rate)
    gen double f = 100*ln(forward_30)
    gen double s30 = 100*ln(spot_30)
    gen double err = s30 - f
    gen double ds = s30 - s
    gen double fp = f - s
    psum sec6_8_summ_`c' err ds fp
    if "`c'" == "yen" {
        pacq sec6_8_acf err 40 noq
        gen double dlev = spot_30 - spot_rate
        gen double flev = forward_30 - spot_rate
        regress dlev flev
        pex sec6_8_vig
        * the vignette's vcovHAC(): quadratic-spectral kernel, Andrews bandwidth (qshac.ado)
        qshac
        pex sec6_8_vig_qs
    }
    newey ds fp, lag(4)
    pex sec6_8_`c'
    test (_cons = 0) (fp = 1)
    psc sec6_8_`c'_wald r(F)
    trunc4 sec6_8_`c'_trunc
}

parity_close
