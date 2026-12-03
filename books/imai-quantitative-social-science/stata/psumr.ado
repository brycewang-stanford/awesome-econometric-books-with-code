*! psumr.ado -- export R's summary() of variables (book-local parity helper)
* psumr <id> <varlist> [if]: per variable min, q1, median, mean (sd), q3, max,
* N, with R's type-7 quantiles.
program define psumr
    gettoken id 0 : 0
    syntax varlist [if]
    marksample touse, novarlist
    foreach v of varlist `varlist' {
        quietly summarize `v' if `touse'
        local mean = r(mean)
        local sd = r(sd)
        local n = r(N)
        local mn = r(min)
        local mx = r(max)
        pq7 `v' 0.25 if `touse'
        local q1 = r(q)
        pq7 `v' 0.5 if `touse'
        local md = r(q)
        pq7 `v' 0.75 if `touse'
        local q3 = r(q)
        file write pfile "`id',min_`v'," %21.0g (`mn') ",0" _n
        file write pfile "`id',q1_`v'," %21.0g (`q1') ",0" _n
        file write pfile "`id',med_`v'," %21.0g (`md') ",0" _n
        file write pfile "`id',mean_`v'," %21.0g (`mean') "," %21.0g (`sd') _n
        file write pfile "`id',q3_`v'," %21.0g (`q3') ",0" _n
        file write pfile "`id',max_`v'," %21.0g (`mx') ",0" _n
        file write pfile "`id',N_`v'," %21.0g (`n') ",0" _n
    }
end
