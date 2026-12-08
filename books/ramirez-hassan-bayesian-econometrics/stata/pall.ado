*! pall.ado -- export every element of e(b) as <eq>:<name> (no equation: <name>)
program define pall
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colfullnames `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local sj = sqrt(`V'[`j', `j'])
        if (`b'[1, `j'] == 0 & (`sj' == 0 | missing(`sj'))) continue
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
