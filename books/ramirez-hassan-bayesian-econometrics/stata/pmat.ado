*! pmat.ado -- export a Stata or Mata-filled matrix row vector as one example
* pmat <id> <matrix> : names are the column names, se 0
program define pmat
    args id M
    local names : colnames `M'
    local k = colsof(`M')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`M'[1, `j']) ",0" _n
    }
end
