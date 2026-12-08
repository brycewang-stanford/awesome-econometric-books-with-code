*! pmat.ado -- export a k x 2 matrix as one example: row name, b (col 1), se (col 2)
* pmat <id> <matrix> [, n(#)]: one row per matrix row; n() adds the N row.
program define pmat
    syntax anything(name=args) [, n(string)]
    gettoken id args : args
    local m = strtrim("`args'")
    local names : rownames `m'
    local k = rowsof(`m')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`m'[`j', 1]) "," %21.0g (`m'[`j', 2]) _n
    }
    if "`n'" != "" file write pfile "`id',_N," %21.0g (`n') "," _n
end
