*! pxall.ado -- export every estimated coefficient of e(b), all equations
* pxall <id>: terms of the first equation keep their names (the constant is
* _cons); an auxiliary parameter is named after its equation (sigma_u,
* ln_r, ...) or, in Stata's "/" equation, after itself. Omitted and base
* terms (b = 0 with a zero or missing standard error) are skipped.
program define pxall
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    local eq1 : word 1 of `eqs'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        local bj = `b'[1, `j']
        local sj = sqrt(`V'[`j', `j'])
        if (`bj' == 0 & (`sj' == 0 | missing(`sj'))) continue
        if "`e'" == "`eq1'" | "`e'" == "_" local t "`nm'"
        else if "`e'" == "/" local t "`nm'"
        else if "`nm'" == "_cons" local t "`e'"
        else local t "`e'_`nm'"
        file write pfile "`id',`t'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
