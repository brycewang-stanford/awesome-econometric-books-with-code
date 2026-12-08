*! pmean.ado -- export the last mean (one variable): mean (se), lb, ub from r(table)
program define pmean
    args id
    tempname T
    matrix `T' = r(table)
    file write pfile "`id',mean," %21.0g (`T'[1,1]) "," %21.0g (`T'[2,1]) _n
    file write pfile "`id',lb," %21.0g (`T'[5,1]) ",0" _n
    file write pfile "`id',ub," %21.0g (`T'[6,1]) ",0" _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
