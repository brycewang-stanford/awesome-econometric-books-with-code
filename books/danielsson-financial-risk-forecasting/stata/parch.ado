*! parch.ado -- export an arch fit in Stata's order (book-local parity helper)
* parch <id>: every element of e(b), named <eq>_<kind><lag> (ARCH_arch1,
* ARCH_garch1, ARCH_cons, lndfm2_cons); copied from the Tsay book, with the
* constant of the ARCH equation kept as ARCH_cons when there is no mean
* equation (noconstant).
program define parch
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if strpos("`nm'", ".") {
            local kind = substr("`nm'", strpos("`nm'",".")+1, .)
            local lag = cond(substr("`nm'",1,2)=="L.", "1", substr("`nm'",2,strpos("`nm'",".")-2))
            local t `e'_`kind'`lag'
        }
        else local t `e'_`nm'
        local t = subinstr("`t'", "__cons", "_cons", .)
        file write pfile "`id',`t'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
