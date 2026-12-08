*! pfactor.ado -- export a factor fit: uniquenesses (book-local)
* pfactor <id>: terms psi_<var> from e(Psi).
program define pfactor
    args id
    tempname P
    matrix `P' = e(Psi)
    local names : colnames `P'
    forvalues j = 1/`=colsof(`P')' {
        local v : word `j' of `names'
        file write pfile "`id',psi_`v'," %21.0g (`P'[1,`j']) ",0" _n
    }
end
