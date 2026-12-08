*! lmtp1: TMLE of E[Y(A + delta)] for one time point and a 0/1 outcome, as sp.lmtp
*! (folds = 1, default learners): logistic density-ratio classifier on the stacked
*! natural/shifted rows, ratios trimmed at their 0.999 quantile (R type 7), logistic
*! Q-bar bounded to [1e-5, 1 - 1e-5], weighted intercept-only logistic fluctuation.
*! lmtp1 y a w..., delta(#) -- leaves r(psi) r(se) r(effect) r(effect_se) r(N)
program define lmtp1, rclass
    syntax varlist(min=2) , Delta(real) [TRim(real 0.999)]
    tokenize `varlist'
    local y `1'
    local a `2'
    macro shift 2
    local w `*'
    preserve
    quietly {
        keep `y' `a' `w'
        keep if !missing(`y', `a')
        local n = _N
        gen long id_ = _n
        * density ratio: natural rows (label 0) against shifted rows (label 1)
        expand 2
        bysort id_: gen byte lab_ = _n == 2
        gen double as_ = cond(lab_, `a' + `delta', `a')
        logit lab_ `w' as_, tolerance(1e-12) ltolerance(1e-14) iterate(200)
        keep if lab_ == 0
        sort id_
        replace as_ = `a'
        predict double p_, pr
        replace p_ = min(max(p_, 1e-12), 1 - 1e-12)
        gen double raw_ = p_ / (1 - p_)
        * R type-7 quantile of the ratios
        sort raw_
        local h = (`n' - 1) * `trim' + 1
        local lo = floor(`h')
        local cap = raw_[`lo'] + (`h' - `lo') * (raw_[min(`lo' + 1, `n')] - raw_[`lo'])
        gen double r_ = min(raw_, `cap')
        sort id_
        * outcome regression at the natural and at the shifted treatment
        rename `a' a_nat_
        gen double `a' = a_nat_
        logit `y' `w' `a', tolerance(1e-12) ltolerance(1e-14) iterate(200)
        predict double qn_, pr
        replace `a' = a_nat_ + `delta'
        predict double qp_, pr
        replace qn_ = min(max(qn_, 1e-5), 1 - 1e-5)
        replace qp_ = min(max(qp_, 1e-5), 1 - 1e-5)
        gen double off_ = logit(qn_)
        glm `y' [iweight = r_], family(binomial) link(logit) offset(off_) ltolerance(1e-14) tolerance(1e-12)
        local eps = _b[_cons]
        gen double qns_ = invlogit(logit(qn_) + `eps')
        gen double qps_ = invlogit(logit(qp_) + `eps')
        summarize qps_
        local psi = r(mean)
        gen double eif_ = qps_ + r_ * (`y' - qns_) - `psi'
        summarize eif_
        local se = r(sd) / sqrt(r(N))
        summarize `y'
        gen double dif_ = eif_ - (`y' - r(mean))
        local effect = `psi' - r(mean)
        summarize dif_
        local effect_se = r(sd) / sqrt(r(N))
    }
    restore
    return scalar psi = `psi'
    return scalar se = `se'
    return scalar effect = `effect'
    return scalar effect_se = `effect_se'
    return scalar eps = `eps'
    return scalar N = `n'
end
