*! gaincurve.ado -- the cumulative effect curve of sp.cate_gain_curve
* gaincurve <id> <y> <t> <score> [nsteps] [nquantiles]
* Units are ranked by <score>, largest first (stable sort: ties keep the data
* order). At step j the effect is the OLS slope of <y> on <t> among the top k
* units, with k as StatsPAI computes it: NumPy's linspace(N/nsteps, N,
* nsteps), rounded half to even (np.round), at least 2. When the cut at k
* falls inside a group of tied scores, the whole group enters with weight
* (places left)/(group size), as in StatsPAI. Writes <id>,k<k>,effect.
* By quantile: pd.qcut(score, nquantiles, duplicates="drop") -- cut points
* at NumPy's linearly interpolated quantiles, duplicates dropped, bins closed
* on the right; writes <id>_q,q<g>,effect.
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
    tempname start step x fl
    scalar `start' = `n'/`nsteps'
    scalar `step' = (`n' - `start')/(`nsteps' - 1)
    forvalues j = 1/`nsteps' {
        scalar `x' = (`j' - 1)*`step' + `start'
        if `j' == `nsteps' scalar `x' = `n'
        scalar `fl' = floor(`x')
        if `x' - `fl' == 0.5 local k = `fl' + mod(`fl', 2)
        else local k = round(`x')
        local k = max(2, min(`n', `k'))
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
    * quantile bins as pd.qcut
    sort `score', stable
    local m 0
    tempname qstep p pos fr e last
    scalar `qstep' = 1/`nq'
    forvalues g = 0/`nq' {
        scalar `p' = `g'*`qstep'
        if `g' == `nq' scalar `p' = 1
        scalar `pos' = (`n' - 1)*`p' + 1
        local lo = floor(`pos')
        scalar `fr' = `pos' - `lo'
        if `lo' >= `n' scalar `e' = `score'[`n']
        else scalar `e' = `score'[`lo'] + `fr'*(`score'[`lo'+1] - `score'[`lo'])
        local new 1
        if `g' > 0 {
            if `e' == `last' local new 0
        }
        if `new' {
            local ++m
            tempname e`m'
            scalar `e`m'' = `e'
            scalar `last' = `e'
        }
    }
    quietly gen long `band' = 1
    forvalues i = 2/`=`m'-1' {
        quietly replace `band' = `band' + 1 if `score' > `e`i''
    }
    forvalues g = 1/`=`m'-1' {
        quietly regress `y' `t' if `band' == `g'
        * the slope is undefined when the treatment is constant within a band:
        * sp.cate_gain_curve returns NaN there, and cipfit.gain drops it
        if _se[`t'] == 0 continue
        file write pfile "`id'_q,q`g'," %21.0g (_b[`t']) ",0" _n
    }
    restore
end
