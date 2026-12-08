*! pse.ado -- export named numbers with standard errors as one example
* pse <id> <name> <b> <se> [<name> <b> <se> ...]; expressions without spaces
program define pse
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken b 0 : 0
        gettoken se 0 : 0
        file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
    }
end
