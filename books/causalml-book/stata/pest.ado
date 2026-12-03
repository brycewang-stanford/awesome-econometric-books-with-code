*! pest.ado -- export an estimate, its standard error and named extras as one example
* pest <id> <b> <se> [<name> <expression> ...]: term "b" with its se, the
* extras with se 0 (matches cmfit.est in the chapter scripts)
program define pest
    gettoken id 0 : 0
    gettoken b 0 : 0
    gettoken se 0 : 0
    file write pfile "`id',b," %21.0g (`b') "," %21.0g (`se') _n
    while `"`0'"' != "" {
        gettoken name 0 : 0
        gettoken expr 0 : 0
        file write pfile "`id',`name'," %21.0g (`expr') ",0" _n
    }
end
