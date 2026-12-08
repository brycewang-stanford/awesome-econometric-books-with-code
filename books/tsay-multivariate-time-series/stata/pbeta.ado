*! pbeta.ado -- export the free elements of the cointegrating vectors after vec (book-local)
* pbeta <id>: terms _ce<k>_<var>, with standard errors from e(V_beta), and N.
program define pbeta
    args id
    tempname b V
    matrix `b' = e(beta)
    matrix `V' = e(V_beta)
    local eqs : coleq `b'
    local nms : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local e : word `j' of `eqs'
        local n : word `j' of `nms'
        if substr("`e'",1,3) == "_ce" & `V'[`j',`j'] > 0 & !missing(`V'[`j',`j']) {
            file write pfile "`id',`e'_`n'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
