*! pmat.ado -- export the lower triangle of a square matrix as one example
* pmat <id> <prefix> <matrix> <names>: terms <prefix>_<row>_<col>, column <= row
program define pmat
    gettoken id 0 : 0
    gettoken prefix 0 : 0
    gettoken M 0 : 0
    local names `0'
    local k : word count `names'
    forvalues i = 1/`k' {
        forvalues j = 1/`i' {
            local a : word `i' of `names'
            local b : word `j' of `names'
            file write pfile "`id',`prefix'_`a'_`b'," %21.0g (`M'[`i',`j']) ",0" _n
        }
    }
end
