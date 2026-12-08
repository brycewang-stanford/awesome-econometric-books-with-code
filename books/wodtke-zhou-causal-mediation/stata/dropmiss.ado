*! dropmiss.ado -- drop rows with a missing value in any of the variables
* (the authors' "drop if missing(v1, v2, ...)" for a varlist in a global)
program define dropmiss
    syntax varlist
    tempvar nm
    egen `nm' = rowmiss(`varlist')
    drop if `nm' > 0
end
