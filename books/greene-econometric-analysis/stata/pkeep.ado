*! pkeep.ado -- export the coefficients of the named equations of e(b)
* pkeep <id> <eq> [<eq> ...]: terms <eq>_<name> as pall writes them, then N.
program define pkeep
    gettoken id keep : 0
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if !`: list e in keep' continue
        if `V'[`j',`j'] == 0 continue
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
