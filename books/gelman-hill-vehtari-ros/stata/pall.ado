*! pall.ado -- export every coefficient of e(b) (all equations) with its s.e.
* pall <id>: terms of the first equation by name, ancillary parameters
* (equation "/") as /name (/cut1, /lnalpha), others as eq:name.
program define pall
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    local first : word 1 of `eqs'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if "`e'" == "/" local nm "/`nm'"
        else if "`e'" != "`first'" local nm "`e':`nm'"
        local bj = `b'[1, `j']
        local sj = sqrt(`V'[`j', `j'])
        if (`bj' == 0 & (`sj' == 0 | missing(`sj'))) continue
        file write pfile "`id',`nm'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
