*! pyw.ado -- Yule-Walker AR(p) as R's ar.yw (book-local parity helper)
* pyw <id> <var> <p>: terms ar1..ar<p> (no s.e.), then var_pred =
* c0 prod(1 - pacf^2) n / (n - p - 1), R's innovation variance.
program define pyw
    args id v p
    quietly corrgram `v', lags(`p')
    tempname AC
    matrix `AC' = r(AC)
    tempvar pc
    quietly pac `v', yw lags(`p') generate(`pc') nograph
    quietly summarize `v'
    local n = r(N)
    local c0 = r(Var) * (r(N) - 1) / r(N)
    mata: _pyw(st_matrix("`AC'"), `p')
    forvalues j = 1/`p' {
        file write pfile "`id',ar`j'," %21.0g (PHI[1,`j']) ",0" _n
    }
    local prod 1
    forvalues j = 1/`p' {
        local prod = `prod' * (1 - (`pc'[`j'])^2)
    }
    file write pfile "`id',var_pred," %21.0g (`c0' * `prod' * `n' / (`n' - `p' - 1)) ",0" _n
end

mata:
void _pyw(real rowvector r, real scalar p)
{
    real matrix R
    real scalar i, j
    rho = 1, r
    R = J(p, p, .)
    for (i = 1; i <= p; i++) for (j = 1; j <= p; j++) R[i, j] = rho[abs(i - j) + 1]
    st_matrix("PHI", lusolve(R, rho[|2 \ p + 1|]')')
}
end
