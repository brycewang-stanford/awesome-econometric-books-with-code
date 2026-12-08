*! pgarch.ado -- export an arch fit as mu, ar#, alpha#, beta#, omega, nu (book-local; from books/shumway-stoffer-time-series/stata/ch05.do)
program define pgarch
    * pgarch <id>: arch estimates as mu, ar#, alpha#, beta#, omega, nu (the t
    * degrees of freedom, exp(lndfm2) + 2, delta-method standard error), then _N
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        local est = `b'[1,`j']
        local se = sqrt(`V'[`j',`j'])
        if "`e'" == "`e(depvar)'" local t mu
        else if "`e'" == "ARMA" local t = "ar" + cond("`nm'" == "L.ar", "1", substr("`nm'", 2, strpos("`nm'", ".") - 2))
        else if "`e'" == "ARCH" & "`nm'" == "_cons" local t omega
        else if "`e'" == "ARCH" {
            local k = cond(substr("`nm'", 1, 2) == "L.", "1", substr("`nm'", 2, strpos("`nm'", ".") - 2))
            local t = cond(strpos("`nm'", "garch"), "beta", "alpha") + "`k'"
        }
        else if "`e'" == "lndfm2" {
            local t nu
            local se = exp(`est') * `se'
            local est = exp(`est') + 2
        }
        file write pfile "`id',`t'," %21.0g (`est') "," %21.0g (`se') _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
