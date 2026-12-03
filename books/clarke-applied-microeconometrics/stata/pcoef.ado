*! pcoef.ado -- export selected coefficients (and SEs) of the last estimation
* pcoef <id> <term> [<term> ...] : b and se of each term, then e(N)
program define pcoef
    gettoken id 0 : 0
    foreach t of local 0 {
        file write pfile "`id',`t'," %21.0g (_b[`t']) "," %21.0g (_se[`t']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
