*! pbscale.ado -- the coefficients of the first equation times a factor, without standard errors (book-local)
* pbscale <id> <factor>: e.g. average partial effects by hand (coefficient x mean density)
program define pbscale
    args id factor
    tempname b
    matrix `b' = e(b)
    local names : colnames `b'
    local eqs   : coleq `b'
    local eq : word 1 of `eqs'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if "`e'" != "`eq'" continue
        if `b'[1, `j'] == 0 continue
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']*`factor') ",0" _n
    }
end
