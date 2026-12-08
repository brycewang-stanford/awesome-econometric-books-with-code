*! tmle_ate.ado -- TMLE by hand from given initial fits (tlverse port)
* tmle_ate y A q0 q1 g [if], ate|ey1 -- leaves r(psi) r(se) r(N); creates ic
program define tmle_ate, rclass
    syntax varlist(min=5 max=5) [if], [ey1 BINary gen(name)]
    marksample touse
    tokenize `varlist'
    local y `1'
    local A `2'
    local q0 `3'
    local q1 `4'
    local g `5'
    if "`gen'" == "" local gen ic
    tempvar ys gb sq0 sq1 sqa lq0 lq1 lqa H qs1 qs0 qsa d
    quietly {
        if "`binary'" != "" {
            local lo = 0
            local rg = 1
        }
        else {
            summarize `y' if `touse'
            local lo = r(min)
            local rg = r(max) - r(min) + 1e-10
        }
        gen double `ys' = (`y' - `lo') / `rg' if `touse'
        gen double `gb' = min(max(`g', 0.025), 0.975) if `touse'
        foreach s in 0 1 {
            gen double `sq`s'' = min(max((`q`s'' - `lo') / `rg', 1e-5), 1 - 1e-5) if `touse'
            gen double `lq`s'' = logit(`sq`s'')
        }
        gen double `lqa' = cond(`A' == 1, `lq1', `lq0') if `touse'
        if "`ey1'" == "" {
            gen double `H' = `A' / `gb' - (1 - `A') / (1 - `gb') if `touse'
            glm `ys' `H' if `touse', family(binomial) link(logit) offset(`lqa') noconstant ltolerance(1e-14) tolerance(1e-12)
            local eps = _b[`H']
            gen double `qs1' = invlogit(`lq1' + `eps' / `gb') * `rg' + `lo'
            gen double `qs0' = invlogit(`lq0' - `eps' / (1 - `gb')) * `rg' + `lo'
            gen double `qsa' = cond(`A' == 1, `qs1', `qs0')
            gen double `d' = `qs1' - `qs0' if `touse'
            summarize `d' if `touse'
            local psi = r(mean)
            capture drop `gen'
            gen double `gen' = `d' + `A' * (`y' - `qsa') / `gb' - (1 - `A') * (`y' - `qsa') / (1 - `gb') - `psi' if `touse'
        }
        else {
            gen double `H' = 1 / `gb' if `touse'
            glm `ys' `H' if `touse' & `A' == 1, family(binomial) link(logit) offset(`lqa') noconstant ltolerance(1e-14) tolerance(1e-12)
            local eps = _b[`H']
            gen double `qs1' = invlogit(`lq1' + `eps' / `gb') * `rg' + `lo' if `touse'
            summarize `qs1' if `touse'
            local psi = r(mean)
            capture drop `gen'
            gen double `gen' = `A' * (`y' - `qs1') / `gb' + `qs1' - `psi' if `touse'
        }
        summarize `gen' if `touse'
    }
    return scalar psi = `psi'
    return scalar se = r(sd) / sqrt(r(N))
    return scalar N = r(N)
    return scalar eps = `eps'
end
