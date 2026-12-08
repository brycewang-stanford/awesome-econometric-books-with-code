*! pest.ado -- export an estimate and its standard error as term est
* pest <id> <estimate expression> <se expression> [<N expression>]
program define pest
    args id b se n
    file write pfile "`id',est," %21.0g (`b') "," %21.0g (`se') _n
    if "`n'" != "" file write pfile "`id',_N," %21.0g (`n') ",0" _n
end
