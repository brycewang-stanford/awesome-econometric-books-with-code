*! pnzx.ado -- pnz without the terms named after the id (eq_name, as pnz
* writes them): for coefficients that run off to infinity, whose values are
* arbitrary points on a flat likelihood.
program define pnzx
    gettoken id skip : 0
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if (`b'[1, `j'] == 0 & (`V'[`j', `j'] == 0 | missing(`V'[`j', `j']))) continue
        if `: list posof "`e'_`nm'" in skip' continue
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
