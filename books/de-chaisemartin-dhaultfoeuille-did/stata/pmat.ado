*! pmat.ado -- export a matrix column (estimates) and optionally another (se)
* pmat <id> <matrix> <bcol> [<secol>] [, prefix(str) rows(numlist)]: one term per row,
* named <prefix><row>; se 0 when no se column is given.
program define pmat
    syntax anything [, prefix(string) rows(numlist)]
    tokenize `anything'
    local id `1'
    local M `2'
    local bc `3'
    local sc `4'
    if "`prefix'" == "" local prefix "r"
    if "`rows'" == "" numlist "1/`=rowsof(`M')'"
    if "`rows'" == "" local rows `r(numlist)'
    foreach r of local rows {
        local b = `M'[`r', `bc']
        if "`sc'" == "" local s 0
        else local s = `M'[`r', `sc']
        file write pfile "`id',`prefix'`r'," %21.0g (`b') "," %21.0g (`s') _n
    }
end
