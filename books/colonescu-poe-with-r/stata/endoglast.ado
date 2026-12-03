*! endoglast.ado -- repost e(b), e(V) of ivregress in the order of rpfit.exog_first
* (exogenous, instrumented, _cons), so that pex exports matching terms.
program define endoglast, eclass
    tempname b V P b2 V2
    matrix `b' = e(b)
    matrix `V' = e(V)
    local N = e(N)
    local names : colnames `b'
    local endog `e(instd)'
    local cons _cons
    local exog : list names - endog
    local exog : list exog - cons
    local order `exog' `endog'
    if `: list cons in names' local order `order' _cons
    local k : word count `order'
    matrix `P' = J(`k', `k', 0)
    forvalues j = 1/`k' {
        local nm : word `j' of `order'
        matrix `P'[colnumb(`b', "`nm'"), `j'] = 1
    }
    matrix `b2' = `b' * `P'
    matrix `V2' = `P'' * `V' * `P'
    matrix colnames `b2' = `order'
    matrix colnames `V2' = `order'
    matrix rownames `V2' = `order'
    ereturn post `b2' `V2', obs(`N')
end

