*! pywaic.ado -- R's ar(x) (Yule-Walker, order by AIC) (book-local parity helper)
* pywaic <id> <var>: the order p minimising n log(v_k) + 2k, k = 0..K,
* v_k = c0 prod_{j<=k} (1 - pacf_j^2) (pac, yw), K = min(n - 1,
* floor(10 log10 n)); then term order and pyw's ar1..arp, var_pred.
program define pywaic
    args id v
    quietly summarize `v'
    local n = r(N)
    local c0 = r(Var) * (r(N) - 1) / r(N)
    local K = min(`n' - 1, floor(10 * log10(`n')))
    tempvar pc
    quietly pac `v', yw lags(`K') generate(`pc') nograph
    local best = `n' * ln(`c0')
    local p 0
    local vk = `c0'
    forvalues k = 1/`K' {
        local vk = `vk' * (1 - (`pc'[`k'])^2)
        local aic = `n' * ln(`vk') + 2 * `k'
        if `aic' < `best' {
            local best = `aic'
            local p = `k'
        }
    }
    file write pfile "`id',order," %21.0g (`p') ",0" _n
    pyw `id' `v' `p'
end
