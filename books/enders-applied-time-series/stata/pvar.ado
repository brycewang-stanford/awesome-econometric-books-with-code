*! pvar.ado -- export every equation of a var fit, named as sp.var names them
* (<eq>:L<k>.<var>, <eq>:_cons), then N.
program define pvar
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if substr("`nm'",1,2) == "L." local nm = "L1." + substr("`nm'",3,.)
        file write pfile "`id',`e':`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
