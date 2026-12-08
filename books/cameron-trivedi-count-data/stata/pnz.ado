*! pnz.ado -- export all estimated coefficients of e(b), any equation, skipping
* omitted/base ones (b = 0 with no variance): terms eq_name, then N.
program define pnz
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if (`b'[1, `j'] == 0 & (`V'[`j', `j'] == 0 | missing(`V'[`j', `j']))) continue
        file write pfile "`id',`e'_`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
