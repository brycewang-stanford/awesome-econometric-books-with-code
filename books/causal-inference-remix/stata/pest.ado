*! pest.ado -- export one estimate with its standard error (term est)
* pest <id> <b> <se> [<N>]
program define pest
    args id b se n
    file write pfile "`id',est," %21.0g (`b') "," %21.0g (`se') _n
    if "`n'" != "" file write pfile "`id',_N," %21.0g (`n') "," _n
end
