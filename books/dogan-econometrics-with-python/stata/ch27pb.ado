*! ch27pb.ado -- export one named estimate with its standard error (Chapter 27)
* ch27pb <id> <name> <b expression> <se expression>; expressions without spaces
program define ch27pb
    args id name b se
    file write pfile "`id',`name'," %21.0g (`b') "," %21.0g (`se') _n
end
