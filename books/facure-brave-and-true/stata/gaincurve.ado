*! gaincurve.ado -- the cumulative effect curve of sp.cate_gain_curve
* gaincurve <id> <y> <t> <score> [nsteps] [nquantiles]
* Units are ranked by <score>, largest first (stable sort: ties keep the data
* order). At step j the effect is the OLS slope of <y> on <t> among the top
* k = round(N*j/nsteps) units. When the cut at k falls inside a group of tied
* scores, the whole group enters with weight (places left)/(group size), as in
* StatsPAI. Writes <id>,k<k>,effect and, by quantile (xtile) of the score,
* <id>_q,q<g>,effect.
program define gaincurve
    args id y t score nsteps nq
    if "`nsteps'" == "" local nsteps 100
    if "`nq'" == "" local nq 10
    preserve
    quietly keep if !missing(`y', `t', `score')
    tempvar neg w band
    quietly gen double `neg' = -`score'
    sort `neg', stable
    local n = _N
    quietly regress `y' `t'
    local full = _b[`t']
    quietly gen double `w' = 1
    forvalues j = 1/`nsteps' {
        local k = max(2, min(`n', round(`n'*`j'/`nsteps')))
        local plain 1
        if `k' < `n' {
            if `neg'[`k'] == `neg'[`k'+1] local plain 0
        }
        if !`plain' {
            quietly count if `neg' < `neg'[`k']
            local lo = r(N)
            quietly count if `neg' <= `neg'[`k']
            local hi = r(N)
            quietly summarize `y' in `=`lo'+1'/`hi'
            local sy = r(sd)
            quietly summarize `t' in `=`lo'+1'/`hi'
            if `sy' == 0 & r(sd) == 0 local plain 1
        }
        if `plain' {
            quietly regress `y' `t' in 1/`k'
            local b = _b[`t']
        }
        else if `lo' == 0 {
            if `hi' == `n' local b = `full'
            else {
                quietly regress `y' `t' in 1/`hi'
                local b = _b[`t']
            }
        }
        else {
            quietly replace `w' = 1
            quietly replace `w' = (`k' - `lo')/(`hi' - `lo') in `=`lo'+1'/`hi'
            quietly regress `y' `t' [aweight=`w'] in 1/`hi'
            local b = _b[`t']
        }
        file write pfile "`id',k`k'," %21.0g (`b') ",0" _n
    }
    quietly xtile `band' = `score', nquantiles(`nq')
    quietly levelsof `band', local(groups)
    local g 0
    foreach b of local groups {
        local ++g
        quietly regress `y' `t' if `band' == `b'
        file write pfile "`id'_q,q`g'," %21.0g (_b[`t']) ",0" _n
    }
    restore
end
