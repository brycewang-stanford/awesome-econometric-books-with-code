*! pkeep.ado -- export only the named coefficients (and their SEs) and N
* pkeep <id> <coefficient names, e.g. value cap _cons>
program define pkeep
    gettoken id 0 : 0
    foreach t of local 0 {
        file write pfile "`id',`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
