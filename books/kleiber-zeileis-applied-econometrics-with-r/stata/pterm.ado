*! pterm.ado -- export one term: pterm <id> <name> <b-expression> <se-expression> (no spaces)
program define pterm
    args id name b se
    file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
end
