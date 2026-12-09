*! parmaw.ado -- psi-weights, pi-weights, theoretical ACF and PACF of an ARMA model (book-local)
* Copied from books/shumway-stoffer-time-series-data-analysis/stata/parmaw.ado; adds what(cpsi),
* the cumulated psi-weights 1 + psi_1 + ... + psi_h (the response to a permanent change).
* parmaw <id> , [ar(numlist) ma(numlist)] lags(#) what(psi|cpsi|pi|acf|pacf) [steps(#)]
* ar() and ma() give the coefficients at lags 1, 2, ... (zeros allowed), in R's
* convention: x_t = sum ar_j x_(t-j) + w_t + sum ma_j w_(t-j). Stata fits arima
* to a dummy series with every ARMA coefficient fixed by constraints (only
* sigma is free), then irf gives the psi-weights (simple IRF). pi-weights: the
* psi-weights of the inverted model (ar = -ma, ma = -ar), with the sign of R's
* ARMAtoAR. ACF: sum psi_j psi_(j+h) / sum psi_j^2 over steps(#) psi-weights;
* PACF: Durbin-Levinson on that ACF. Terms <what>1..<what>K (lags 1..K).
* Every model is fitted with diffuse, so a nonstationary one (a random walk) is accepted.
program define parmaw
    version 18
    syntax name(name=id), lags(integer) what(string) [ar(numlist) ma(numlist) steps(integer 0)]
    if "`what'" == "pi" {
        local a `ar'
        local ar
        local ma2
        foreach v of local a {
            local ma2 `ma2' `=-(`v')'
        }
        foreach v of local ma {
            local ar `ar' `=-(`v')'
        }
        local ma `ma2'
    }
    local S = cond(`steps' > 0, `steps', `lags')
    preserve
    quietly {
        clear
        set obs 200
        generate t = _n
        tsset t
        generate double x = sin(t) + cos(3 * t)
        constraint drop _all
        local c = 0
        local arl
        local mal
        local j = 0
        foreach v of local ar {
            local ++j
            if `v' != 0 {
                local ++c
                constraint `c' [ARMA]L`j'.ar = `v'
                local arl `arl' `j'
            }
        }
        local j = 0
        foreach v of local ma {
            local ++j
            if `v' != 0 {
                local ++c
                constraint `c' [ARMA]L`j'.ma = `v'
                local mal `mal' `j'
            }
        }
        local opts
        if "`arl'" != "" local opts `opts' ar(`arl')
        if "`mal'" != "" local opts `opts' ma(`mal')
        if `c' > 0 local opts `opts' constraints(1/`c')
        arima x, `opts' noconstant diffuse
        tempfile irff
        irf create m, set("`irff'", replace) step(`S')
        use "`irff'.irf", clear
        keep if irfname == "m"
        sort step
        mata: _parmaw_psi = st_data(., "irf")
    }
    restore
    tempname M
    mata: st_matrix("`M'", _parmaw_out("`what'", `lags', _parmaw_psi))
    forvalues h = 1/`lags' {
        file write pfile "`id',`what'`h'," %21.0g (`M'[`h', 1]) ",0" _n
    }
end

mata:
real colvector _parmaw_out(string scalar what, real scalar K, real colvector psi)
{
    real colvector r, out, phi, prev
    real scalar h, k, j, num, den, g0, fh
    if (what == "psi" | what == "pi") {
        out = psi[|2 \ K + 1|]
        if (what == "pi") out = -out
    }
    else if (what == "cpsi") {
        out = runningsum(psi)[|2 \ K + 1|]
    }
    else {
        g0 = psi' * psi
        r = J(K, 1, .)
        for (h = 1; h <= K; h++) r[h] = (psi[|1 \ rows(psi) - h|]' * psi[|h + 1 \ rows(psi)|]) / g0
        if (what == "acf") out = r
        else {
            out = J(K, 1, .)
            phi = J(0, 1, .)
            for (k = 1; k <= K; k++) {
                if (k == 1) fh = r[1]
                else {
                    num = r[k] - phi' * r[(k - 1)::1]
                    den = 1 - phi' * r[|1 \ k - 1|]
                    fh = num / den
                }
                if (k > 1) phi = (phi - fh * phi[(k - 1)::1]) \ fh
                else phi = fh
                out[k] = fh
            }
        }
    }
    return(out)
}
end
