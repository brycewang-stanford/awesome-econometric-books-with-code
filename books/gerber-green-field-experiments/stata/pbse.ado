*! pbse.ado -- export one named estimate with its standard error
* pbse <id> <name> <b expression> <se expression>; expressions without spaces
program define pbse
    args id name b se
    file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
end
