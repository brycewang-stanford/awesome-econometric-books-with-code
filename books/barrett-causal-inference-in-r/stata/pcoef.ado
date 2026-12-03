*! pcoef.ado -- export chosen coefficients of the last estimation
* pcoef <id> <name>=<coef> [<name>=<coef> ...]: b and se of each, then N
program define pcoef
    gettoken id 0 : 0
    foreach pair of local 0 {
        gettoken name c : pair, parse("=")
        local c = substr("`c'", 2, .)
        file write pfile "`id',`name'," %21.0g (_b[`c']) "," %21.0g (_se[`c']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
