*! pkeep.ado -- export some coefficients of e(b) (LSDV fits with many dummies)
* pkeep <id> <names>: terms in the order given, then N.
program define pkeep
    gettoken id 0 : 0
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    foreach nm of local 0 {
        local j = colnumb(`b', "`nm'")
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
