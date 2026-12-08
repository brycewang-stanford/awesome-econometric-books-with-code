*! pall.ado -- like pex, but every equation of e(b) (coefficients and cut points)
* pall <id>: terms are written as eq:name; base levels (b = 0, se = 0) are skipped
program define pall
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
        file write pfile "`id',`e':`nm'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
