*! pexk.ado -- export the listed coefficients of the last estimation, and e(N)
* pexk <id> <term> [<term> ...]: names as in e(b), e.g. L.lemp
program define pexk
    gettoken id 0 : 0
    foreach t of local 0 {
        file write pfile "`id',`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
