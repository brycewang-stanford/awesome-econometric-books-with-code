*! pq7.ado -- export R type-7 quantiles (0, 25, 50, 75, 100) of variables
* pq7 <id> <varlist>: terms <var>_q0 ... <var>_q100 (needs q7() from bsm_setup.do)
program define pq7
    gettoken id 0 : 0
    foreach v of varlist `0' {
        foreach p in 0 25 50 75 100 {
            mata: st_numscalar("r(q)", q7(st_data(., "`v'"), `p' / 100))
            file write pfile "`id',`v'_q`p'," %21.0g (r(q)) ",0" _n
        }
    }
end
