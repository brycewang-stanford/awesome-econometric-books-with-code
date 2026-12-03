*! circsv.ado -- read one of the CSV files of the cache, as pandas does
* circsv <name> [sim]: double precision, variable names as in the file.
program define circsv
    args name sim
    local dir "$cir"
    if "`sim'" != "" local dir "$cir/sim"
    import delimited using "`dir'/`name'.csv", asdouble case(preserve) clear varnames(1) bindquote(strict)
    quietly ds, has(type numeric)
    if "`r(varlist)'" != "" recast double `r(varlist)'
end
