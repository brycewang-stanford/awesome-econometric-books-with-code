*! parima.ado -- export an arima/arch estimation in e(b) order (book-local, from the Shumway-Stoffer port)
* parima <id>: terms are the names of e(b), "." replaced by "_", sigma as "sig"
* (arima's sigma is a standard deviation; with condition arima reports the
* variance, exported as "sig2"), seasonal terms prefixed by their
* equation (ARMA12_L_ma), then _N.
program define parima
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "sigma" local nm sig
        else if inlist("`e'", "sigma2", "SIGMA2") local nm sig2
        else local nm = subinstr("`nm'", ".", "_", .)
        * seasonal terms (equations ARMA12, ...) would repeat the names
        if substr("`e'", 1, 4) == "ARMA" & "`e'" != "ARMA" local nm `e'_`nm'
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
