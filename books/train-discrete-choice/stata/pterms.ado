*! pterms.ado -- export named coefficients in a chosen order
* pterms <id> <name> <coef> [<name> <coef> ...]; <coef> as in _b[<coef>]
program define pterms
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken coef 0 : 0
        file write pfile "`id',`name'," %21.0g (_b[`coef']) "," %21.0g (_se[`coef']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
