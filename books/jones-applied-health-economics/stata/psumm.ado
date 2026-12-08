*! psumm.ado -- export summarize (book-local parity helper)
* psumm <id> <varlist> [if]: per variable mean (sd), min, max, N.
program define psumm
    gettoken id 0 : 0
    syntax varlist [if] [in] [aw fw]
    foreach v of local varlist {
        quietly summarize `v' `if' `in' [`weight'`exp']
        file write pfile "`id',mean_`v'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        foreach s in min max N {
            file write pfile "`id',`s'_`v'," %21.0g (r(`s')) ",0" _n
        }
    }
end
