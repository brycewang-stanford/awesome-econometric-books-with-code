*! fbcsv.ado -- read one of the book's CSV files from the cache, as pandas does
* fbcsv <file.csv> [sim]: double precision, variable names as in the file.
* Integer columns are stored as double too (fb_data.read makes every number a
* float64), so that `replace x = x + 0.01` does not demote them to float.
program define fbcsv
    args file sim
    local dir "$fb"
    if "`sim'" != "" local dir "$fb/sim"
    import delimited using "`dir'/`file'", asdouble case(preserve) clear varnames(1) bindquote(strict)
    quietly ds, has(type numeric)
    if "`r(varlist)'" != "" recast double `r(varlist)'
end
