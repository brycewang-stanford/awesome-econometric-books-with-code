*! pexall.ado -- like pex, but every equation: term <eq>_<name>, or <eq> for
* a parameter that is an equation's only constant (nl's {b1}, ml's /sigma)
program define pexall
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        local bj = `b'[1, `j']
        local sj = sqrt(`V'[`j', `j'])
        if (`bj' == 0 & (`sj' == 0 | missing(`sj'))) continue
        if "`e'" == "_" local t "`nm'"
        else if "`nm'" == "_cons" local t "`e'"
        else local t "`e'_`nm'"
        local t = subinstr("`t'", ".", "_", .)
        local t = subinstr("`t'", "#", "X", .)
        file write pfile "`id',`t'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
