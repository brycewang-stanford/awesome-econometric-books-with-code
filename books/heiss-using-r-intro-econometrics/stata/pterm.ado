*! pterm.ado -- one term with its standard error, e.g. sigma from var(e.y) or lnsigma (book-local)
* pterm <id> <name> <estimate> <standard error>; expressions without spaces
program define pterm
    args id name b se
    file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
