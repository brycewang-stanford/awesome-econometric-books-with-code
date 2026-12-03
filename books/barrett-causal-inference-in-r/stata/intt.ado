*! intt.ado -- rsample::int_t from resampled estimates and standard errors:
*   intt b s, theta(#) se(#)  ->  r(lower) r(estimate) r(upper)
program define intt, rclass
    syntax varlist(min=2 max=2), Theta(real) Se(real)
    gettoken b s : varlist
    tempvar z
    quietly gen double `z' = (`b' - `theta')/`s'
    q7 `z', p(0.975)
    local up = r(q)
    q7 `z', p(0.025)
    local dn = r(q)
    quietly summarize `b'
    return scalar estimate = r(mean)
    return scalar lower = `theta' - `up'*`se'
    return scalar upper = `theta' - `dn'*`se'
end
