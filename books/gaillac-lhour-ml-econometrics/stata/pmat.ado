*! pmat.ado -- export the elements of a matrix as one example, row by row:
* pmat <id> <matrix> [, prefix(v) se(<matrix of the same shape>)]
program define pmat
    syntax anything(name=args) [, prefix(string) se(string)]
    gettoken id args : args
    local M = strtrim("`args'")
    if "`prefix'" == "" local prefix v
    local r = rowsof(`M')
    local c = colsof(`M')
    local k 0
    forvalues i = 1/`r' {
        forvalues j = 1/`c' {
            local ++k
            local s 0
            if "`se'" != "" local s = `se'[`i', `j']
            file write pfile "`id',`prefix'`k'," %21.0g (`M'[`i', `j']) "," %21.0g (`s') _n
        }
    }
end
