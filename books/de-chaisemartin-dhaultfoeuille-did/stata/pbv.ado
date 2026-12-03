*! pbv.ado -- export a coefficient vector and the square roots of a covariance diagonal
* pbv <id> <b matrix> <V matrix> [, n(#)]: one term per column (named as the column)
program define pbv
    syntax anything [, n(string)]
    tokenize `anything'
    local id `1'
    tempname b V
    matrix `b' = `2'
    matrix `V' = `3'
    local names : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    if "`n'" != "" file write pfile "`id',_N," %21.0g (`n') "," _n
end
