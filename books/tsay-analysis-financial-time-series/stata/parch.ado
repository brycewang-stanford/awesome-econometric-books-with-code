*! parch.ado -- export an arch fit in Stata's order (book-local parity helper)
* parch <id>: every element of e(b), named <eq>_<kind><lag> (ARCH_arch1,
* ARCH_garch1, ARMA_ar3, ARCHM_sigma2, lndfm2_cons, ...); the constant of
* the mean equation is _cons. Terms omitted by a constraint (b = 0, V = 0)
* are left out.
program define parch
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    local first : word 1 of `eqs'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if strpos("`nm'", ".") {
            local kind = substr("`nm'", strpos("`nm'",".")+1, .)
            local lag = cond(substr("`nm'",1,2)=="L.", "1", substr("`nm'",2,strpos("`nm'",".")-2))
            local t `e'_`kind'`lag'
        }
        else if "`e'" == "`first'" & "`nm'" == "_cons" local t _cons
        else local t `e'_`nm'
        local t = subinstr("`t'", "_cons", "cons", .)
        if "`t'" == "cons" local t _cons
        * an omitted term (held at zero by a constraint) is not exported
        if (`b'[1,`j'] == 0 & `V'[`j',`j'] == 0) continue
        file write pfile "`id',`t'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
