*! parima.ado -- export an arima fit in a fixed order (book-local parity helper)
* parima <id>: regressors and _cons (mean equation), then AR and MA terms of
* every ARMA equation (named ar<lag>, ma<lag>, sar<lag>, sma<lag>), then sig.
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
        local lag = cond(substr("`nm'",1,2)=="L.", "1", substr("`nm'",2,strpos("`nm'",".")-2))
        local kind = substr("`nm'", strpos("`nm'",".")+1, .)
        if "`e'" == "sigma" local t sig
        else if "`e'" == "ARMA" local t `kind'`lag'
        else if substr("`e'",1,4) == "ARMA" local t s`kind'`lag'
        else local t `nm'
        if (`b'[1,`j'] == 0 & `V'[`j',`j'] == 0) continue
        file write pfile "`id',`t'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
