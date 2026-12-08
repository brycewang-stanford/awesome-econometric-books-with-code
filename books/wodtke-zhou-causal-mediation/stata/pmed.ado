*! pmed.ado -- export Stata 18 -mediate-'s NIE, NDE and TE with their standard errors
program define pmed
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local j = 1
    foreach nm in NIE NDE TE {
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
        local ++j
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
