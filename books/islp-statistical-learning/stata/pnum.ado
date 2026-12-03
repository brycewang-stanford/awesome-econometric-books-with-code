*! pnum.ado -- export several named numbers as one example
* pnum <id> <name> <expression> [<name> <expression> ...]; expressions without spaces
program define pnum
    gettoken id 0 : 0
    while `"`0'"' != "" {
        gettoken name 0 : 0
        if `"`name'"' == "" continue, break
        gettoken expr 0 : 0
        file write pfile "`id',`name'," %21.0g (`expr') ",0" _n
    }
end
