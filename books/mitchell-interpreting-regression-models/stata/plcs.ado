*! plcs.ado -- export several lincom results as terms m1, m2, ...
* plcs <id> "<expression 1>" "<expression 2>" ...
program define plcs
    gettoken id 0 : 0
    local k = 0
    while `"`0'"' != "" {
        gettoken expr 0 : 0
        quietly lincom `expr'
        local ++k
        file write pfile "`id',m`k'," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
    }
end
