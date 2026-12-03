*! ptwfw.ado -- export what twowayfeweights stores in e()
* ptwfw <id>: beta; for the treatment and each other treatment the number and
* sum of positive and of negative weights; the two sensitivity measures when
* stored; the regression of each test_random_weights() variable on the weights
* (coefficient, se, t, correlation). Same order as ddfit.twfw().
program define ptwfw
    args id
    file write pfile "`id',beta," %21.0g (e(beta)) ",0" _n
    local k = cond(missing(e(ot)), 0, e(ot))
    if `k' == 0 {
        tempname M
        matrix `M' = e(M)
        file write pfile "`id',npos," %21.0g (`M'[1,1]) ",0" _n
        file write pfile "`id',spos," %21.0g (`M'[1,2]) ",0" _n
        file write pfile "`id',nneg," %21.0g (`M'[2,1]) ",0" _n
        file write pfile "`id',sneg," %21.0g (`M'[2,2]) ",0" _n
    }
    else {
        forvalues j = 1/`=`k'+1' {
            tempname M
            matrix `M' = e(M`j')
            file write pfile "`id',npos`j'," %21.0g (`M'[1,1]) ",0" _n
            file write pfile "`id',spos`j'," %21.0g (`M'[1,2]) ",0" _n
            file write pfile "`id',nneg`j'," %21.0g (`M'[2,1]) ",0" _n
            file write pfile "`id',sneg`j'," %21.0g (`M'[2,2]) ",0" _n
        }
    }
    if !missing(e(lb_se_te)) file write pfile "`id',sigma_fe," %21.0g (e(lb_se_te)) ",0" _n
    if !missing(e(lb_se_te2)) file write pfile "`id',sigma_fe2," %21.0g (e(lb_se_te2)) ",0" _n
    capture confirm matrix e(randomweightstest1)
    if !_rc {
        tempname R
        matrix `R' = e(randomweightstest1)
        local rn : rownames `R'
        forvalues r = 1/`=rowsof(`R')' {
            local v : word `r' of `rn'
            file write pfile "`id',rw_`v'_b," %21.0g (`R'[`r',1]) ",0" _n
            file write pfile "`id',rw_`v'_se," %21.0g (`R'[`r',2]) ",0" _n
            file write pfile "`id',rw_`v'_t," %21.0g (`R'[`r',3]) ",0" _n
            file write pfile "`id',rw_`v'_corr," %21.0g (`R'[`r',4]) ",0" _n
        }
    }
end
