*! ptcase.ado -- export named coefficients, with the number of cases as N
* ptcase <id> <name> <coef> [<name> <coef> ...]; <coef> as in _b[<coef>]
program define ptcase
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken coef 0 : 0
        file write pfile "`id',`name'," %21.0g (_b[`coef']) "," %21.0g (_se[`coef']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N_case)) "," _n
end
