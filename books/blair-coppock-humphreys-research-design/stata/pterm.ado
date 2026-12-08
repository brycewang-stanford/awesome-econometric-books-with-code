*! pterm.ado -- export one coefficient (b, se) and N of the last estimation
* pterm <id> <term> [<name>]
program define pterm
    args id term name
    if "`name'" == "" local name "`term'"
    file write pfile "`id',`name'," %21.0g (_b[`term']) "," %21.0g (_se[`term']) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
