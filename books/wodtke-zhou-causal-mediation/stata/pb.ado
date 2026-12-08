*! pb.ado -- export the point estimates in e(b) (by name, no standard errors)
* pb <id>: cmed bootstraps only for its standard errors; the parity run uses
* reps(2), so only the point estimates (e(b) of the full sample) are compared.
program define pb
    args id
    tempname b
    matrix `b' = e(b)
    local names : colnames `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) ",0" _n
    }
end
