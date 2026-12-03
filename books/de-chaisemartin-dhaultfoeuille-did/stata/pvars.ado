*! pvars.ado -- export the coefficients of a list of variables
* pvars <id> <varlist>: b and se of each variable (named as the variable), then N
program define pvars
    gettoken id 0 : 0
    foreach v of local 0 {
        file write pfile "`id',`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
