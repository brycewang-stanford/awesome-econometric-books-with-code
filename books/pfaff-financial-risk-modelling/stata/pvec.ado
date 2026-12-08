*! pvec.ado -- export the elements of a row or column vector (book-local parity helper)
* pvec <id> <prefix> <matrix>: terms <prefix>1, <prefix>2, ...
program define pvec
    args id prefix M
    tempname A
    matrix `A' = `M'
    if rowsof(`A') > 1 & colsof(`A') == 1 matrix `A' = `A''
    forvalues j = 1/`=colsof(`A')' {
        file write pfile "`id',`prefix'`j'," %21.0g (`A'[1,`j']) ",0" _n
    }
end
