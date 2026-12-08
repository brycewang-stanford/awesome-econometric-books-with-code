*! psum.ado -- export summarize: N, mean (sd in the se column), min, max per variable
* psum <id> <varlist> [if]
program define psum
    syntax anything(id="id and variables") [if] [in]
    gettoken id vars : anything
    foreach v of local vars {
        quietly summarize `v' `if' `in'
        file write pfile "`id',N_`v'," %21.0g (r(N)) ",0" _n
        file write pfile "`id',mean_`v'," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
        file write pfile "`id',min_`v'," %21.0g (r(min)) ",0" _n
        file write pfile "`id',max_`v'," %21.0g (r(max)) ",0" _n
    }
end
