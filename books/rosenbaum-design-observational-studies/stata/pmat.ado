*! pmat.ado -- export a Stata matrix cell by cell as one example
* pmat <id> <matrix> [<prefix>]: terms <prefix><row>_<col>, 1-based (prefix d).
program define pmat
    args id mat prefix
    if "`prefix'" == "" local prefix d
    forvalues i = 1/`=rowsof(`mat')' {
        forvalues j = 1/`=colsof(`mat')' {
            file write pfile "`id',`prefix'`i'_`j'," %21.0g (`mat'[`i',`j']) ",0" _n
        }
    }
end
