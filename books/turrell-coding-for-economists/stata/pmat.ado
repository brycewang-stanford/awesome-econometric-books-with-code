*! pmat.ado -- export a matrix in row-major order (book-local parity helper)
* pmat <id> <matrix> [<prefix>]: terms <prefix>1, <prefix>2, ... (default v).
program define pmat
    args id M prefix
    if "`prefix'" == "" local prefix v
    local k = 0
    forvalues i = 1/`=rowsof(`M')' {
        forvalues j = 1/`=colsof(`M')' {
            local ++k
            file write pfile "`id',`prefix'`k'," %21.0g (`M'[`i',`j']) ",0" _n
        }
    }
end
