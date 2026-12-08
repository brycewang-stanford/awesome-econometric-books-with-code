*! pall.ado -- export every coefficient of e(b), whatever its equation
* pall <id>: terms <eq>_<name> (omitted and constrained terms, whose
* variance is zero, skipped), then N.
program define pall
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if strpos("`nm'", "o.") == 1 continue
        if `V'[`j',`j'] == 0 continue
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
