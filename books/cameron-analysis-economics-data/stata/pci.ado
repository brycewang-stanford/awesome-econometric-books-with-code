*! pci.ado -- export the confidence limits of every coefficient: terms lb_x, ub_x
program define pci
    args id
    tempname T
    matrix `T' = r(table)
    local names : colnames `T'
    local k = colsof(`T')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',lb_`nm'," %21.0g (`T'[5,`j']) ",0" _n
        file write pfile "`id',ub_`nm'," %21.0g (`T'[6,`j']) ",0" _n
    }
end
