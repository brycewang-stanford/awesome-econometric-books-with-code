*! pnse.ado -- export named estimates with standard errors as one example
* pnse <id> <name> <b expression> <se expression> [<name> <b> <se> ...]; expressions without spaces
program define pnse
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken b 0 : 0
        gettoken se 0 : 0
        file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
    }
end
