*! pbse.ado -- export one estimate with its standard error (and N)
* pbse <id> <term> <b> <se> [<N>]
program define pbse
    args id term b se n
    file write pfile "`id',`term'," %21.0g (`b') "," %21.0g (`se') _n
    if "`n'" != "" file write pfile "`id',_N," %21.0g (`n') "," _n
end
