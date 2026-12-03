*! parima.ado -- export an arima fit: regressors, _cons, AR, MA, sigma (as "sig"), N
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
        else if "`e'" == "ARMA" local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
