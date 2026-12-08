*! pmat.ado -- export a row vector, one term per column named by its column name (book-local parity helper)
program define pmat
    args id M
    tempname A
    matrix `A' = `M'
    local names : colnames `A'
    forvalues j = 1/`=colsof(`A')' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`A'[1,`j']) ",0" _n
    }
end
