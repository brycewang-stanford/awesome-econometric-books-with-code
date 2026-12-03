*! pmx.ado -- export every cell of a matrix, row by row: terms r1c1, r1c2, ...
* Missing cells are skipped.
program define pmx
    args id M
    tempname A
    matrix `A' = `M'
    forvalues i = 1/`=rowsof(`A')' {
        forvalues j = 1/`=colsof(`A')' {
            if missing(`A'[`i', `j']) continue
            file write pfile "`id',r`i'c`j'," %21.0g (`A'[`i', `j']) ",0" _n
        }
    }
end
