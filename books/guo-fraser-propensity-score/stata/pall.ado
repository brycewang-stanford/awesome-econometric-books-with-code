*! pall.ado -- export every coefficient of e(b) as <eq>:<name> (free parameters "/x" as x), SEs and e(N)
program define pall
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colfullnames `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        if substr("`nm'", 1, 1) == "/" local nm = substr("`nm'", 2, .)
        local nm = subinstr("`nm'", "1.", "", .)
        if "`nm'" == "lnsigma" local nm lnsig
        local bj = `b'[1, `j']
        local sj = sqrt(`V'[`j', `j'])
        if (`bj' == 0 & (`sj' == 0 | missing(`sj'))) continue
        file write pfile "`id',`nm'," %21.0g (`bj') "," %21.0g (`sj') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
