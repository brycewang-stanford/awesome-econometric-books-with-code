*! psum.ado -- export summarize, detail (book-local parity helper)
* psum <id> <varlist> [if]: per variable mean (sd), min, p25, p50, p75, max, N.
program define psum
    gettoken id 0 : 0
    syntax varlist [if]
    foreach v of varlist `varlist' {
        quietly summarize `v' `if', detail
        file write pfile "`id',mean_`v'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        foreach s in min p25 p50 p75 max N {
            file write pfile "`id',`s'_`v'," %21.0g (r(`s')) ",0" _n
        }
    }
end
