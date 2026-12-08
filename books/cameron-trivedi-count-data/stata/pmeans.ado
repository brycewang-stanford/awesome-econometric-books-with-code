*! pmeans.ado -- export the means of a list of variables: one term per variable.
program define pmeans
    gettoken id 0 : 0
    foreach v of varlist `0' {
        quietly summarize `v'
        file write pfile "`id',`v'," %21.0g (r(mean)) ",0" _n
    }
end
