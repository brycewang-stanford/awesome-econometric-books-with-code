*! pall.ado -- write every estimated element of e(b) (all equations) with its s.e.
* pall <id>: one row per element of e(b), named eq:name as colfullnames gives
* it; omitted terms (b = 0 and V = 0) are skipped.
program define pall
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colfullnames `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        if `b'[1, `j'] == 0 & `V'[`j', `j'] == 0 continue
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
