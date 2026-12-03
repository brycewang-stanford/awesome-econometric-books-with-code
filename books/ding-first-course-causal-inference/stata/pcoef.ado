*! pcoef.ado -- export one coefficient and its standard error as term est
* pcoef <id> <term> [<se expression>]
program define pcoef
    gettoken id 0 : 0
    gettoken term 0 : 0
    local se `0'
    if "`se'" == "" local se _se[`term']
    file write pfile "`id',est," %21.0g (_b[`term']) "," %21.0g (`se') _n
end
