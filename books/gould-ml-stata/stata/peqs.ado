*! peqs.ado -- export the coefficients of the named equations of e(b)
* peqs <id> <eq> [<eq> ...]: terms eq_name, then N (ancillary equations
* such as /sigma1_1 are left out)
program define peqs
    gettoken id eqlist : 0
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if !`: list e in eqlist' continue
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
