*! pvec.ado -- export the elements of a matrix as one example
* pvec <id> <prefix> <matrix>: terms <prefix>1, <prefix>2, ... in row-major order
program define pvec
    args id prefix M
    local k = 0
    forvalues i = 1/`=rowsof(`M')' {
        forvalues j = 1/`=colsof(`M')' {
            local ++k
            file write pfile "`id',`prefix'`k'," %21.0g (`M'[`i',`j']) ",0" _n
        }
    }
end
