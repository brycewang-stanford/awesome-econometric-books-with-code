*! pmatrix.ado -- export every cell of a matrix (book-local parity helper)
* pmatrix <id> <matrix> [, cols(numlist)]: terms r<i>c<j>, row by row; no s.e.
program define pmatrix
    syntax anything [, cols(numlist)]
    gettoken id M : anything
    local M = strtrim("`M'")
    tempname A
    matrix `A' = `M'
    if "`cols'" == "" numlist "1/`=colsof(`A')'"
    if "`cols'" == "" local cols `r(numlist)'
    forvalues i = 1/`=rowsof(`A')' {
        foreach j of local cols {
            file write pfile "`id',r`i'c`j'," %21.0g (`A'[`i', `j']) ",0" _n
        }
    }
end
