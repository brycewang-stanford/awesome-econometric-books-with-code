*! pmat.ado -- export a row or column vector: terms v1, v2, ...
* pmat <id> <matrix>: exact zeros (the base levels of factor variables) are skipped.
program define pmat
    args id M
    tempname A
    matrix `A' = `M'
    if rowsof(`A') > 1 & colsof(`A') == 1 matrix `A' = `A''
    local k = 0
    forvalues j = 1/`=colsof(`A')' {
        if `A'[1, `j'] == 0 continue
        local ++k
        file write pfile "`id',v`k'," %21.0g (`A'[1, `j']) ",0" _n
    }
end
