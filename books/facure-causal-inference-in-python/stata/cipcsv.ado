*! cipcsv.ado -- read one of the book's CSV files from the cache, as pandas does
* cipcsv <file.csv> [sim]: double precision, variable names as in the file.
* Integer columns are stored as double too (cip_data.read makes every number a
* float64), so that `replace x = x + 0.01` does not demote them to float.
program define cipcsv
    args file sim
    local dir "$cip"
    if "`sim'" != "" local dir "$cip/sim"
    import delimited using "`dir'/`file'", asdouble case(preserve) clear varnames(1) bindquote(strict)
    quietly ds, has(type numeric)
    if "`r(varlist)'" != "" recast double `r(varlist)'
end
