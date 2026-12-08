*! pvec.ado -- export the values of a variable, observation by observation,
* as one example with terms p1..pN (the order of the data in memory).
* pvec <id> <var> [if]
program define pvec
    syntax anything [if]
    gettoken id v : anything
    local v = trim("`v'")
    marksample touse, novarlist
    local j = 0
    forvalues i = 1/`=_N' {
        if `touse'[`i'] {
            local ++j
            file write pfile "`id',p`j'," %21.0g (`v'[`i']) ",0" _n
        }
    }
end
