*! pone.ado -- export one coefficient of the last estimation, with its standard error and N
* pone <id> <coefficient name>
program define pone
    args id name
    file write pfile "`id',`name'," %21.0g (_b[`name']) "," %21.0g (_se[`name']) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
