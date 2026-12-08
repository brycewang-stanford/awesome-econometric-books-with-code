*! pexz.ado -- pex for every equation of e(b), terms "eq:name"; |b| < 1e-10 written as 0
* pexz <id> [, single]: with single, terms are plain names (one-equation fits)
program define pexz
    syntax name(name=id) [, single]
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
        if abs(`bj') < 1e-10 local bj = 0
        local term = cond("`single'" != "", "`nm'", "`e':`nm'")
        file write pfile "`id',`term'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
