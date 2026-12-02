*! prtab.ado -- export the coefficients of a stored table (book-local parity helper)
* prtab <id> <matrix> <N>: terms from the column names, b from row 1, se from
* row 2 (as in r(table)), then N. Use it for commands that leave r(table) but
* no e(b), such as dfuller, regress.
program define prtab
    args id M N
    local names : colfullnames `M'
    forvalues j = 1/`=colsof(`M')' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`M'[1, `j']) "," %21.0g (`M'[2, `j']) _n
    }
    file write pfile "`id',_N," %21.0g (`N') "," _n
end
