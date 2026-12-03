*! swamy.ado -- Swamy's random-coefficients GLS as plm's pvcm(model = "random")
* swamy <depvar> <indepvars>, id(<panel var>) [firstterm]
* OLS unit by unit; Delta = the covariance of the unit coefficients (divisor
* N - 1) minus the mean of their OLS covariance matrices, or the first term
* alone if that is not positive semi-definite or with -firstterm- (Stata's
* xtrc always uses the first term). A coefficient a unit cannot estimate is
* replaced by the mean of the others in Delta and gets no weight in that unit
* (plm; xtrc refuses such panels). Posts b and V; e(Delta) holds Delta.
program define swamy, eclass
    syntax varlist(min=2), id(varname) [firstterm]
    gettoken y xs : varlist
    quietly levelsof `id', local(ids)
    tempname B V O
    local n 0
    foreach i of local ids {
        quietly regress `y' `xs' if `id' == `i'
        local ++n
        _ms_omit_info e(b)
        matrix `O' = nullmat(`O') \ r(omit)
        matrix `B' = nullmat(`B') \ e(b)
        matrix `V' = nullmat(`V') \ vec(e(V))'
    }
    local names : colnames e(b)
    local names : subinstr local names "o." "", all
    mata: _swamy("`B'", "`V'", "`O'", "`firstterm'" != "")
    matrix colnames __b = `names'
    matrix colnames __V = `names'
    matrix rownames __V = `names'
    matrix colnames __D = `names'
    matrix rownames __D = `names'
    quietly count if !missing(`y')
    local N = r(N)
    ereturn post __b __V, obs(`N') depname(`y')
    ereturn matrix Delta = __D
    ereturn display
end

mata:
void _swamy(string scalar bn, string scalar vn, string scalar on, real scalar first)
{
    real matrix B, Vv, O, D, D1, D2, S, W, Vi, w, b
    real scalar n, k, i
    real colvector kp
    B = st_matrix(bn); Vv = st_matrix(vn); O = st_matrix(on)
    n = rows(B); k = cols(B)
    for (i = 1; i <= k; i++) {
        kp = select(B[., i], O[., i] :== 0)
        B[., i] = O[., i] :* mean(kp) + (1 :- O[., i]) :* B[., i]
    }
    D = B :- mean(B)
    D1 = D' * D / (n - 1)
    D2 = J(k, k, 0)
    for (i = 1; i <= n; i++) D2 = D2 + rowshape(Vv[i, .], k)
    D2 = D2 / n
    S = D1 - D2
    if (first | min(symeigenvalues(S)) < 0) S = D1
    W = J(k, k, 0); b = J(k, 1, 0)
    for (i = 1; i <= n; i++) {
        kp = selectindex(O[i, .] :== 0)
        Vi = rowshape(Vv[i, .], k) + S
        w = J(k, k, 0)
        w[kp, kp] = invsym(Vi[kp, kp])
        W = W + w
        b = b + w * B[i, .]'
    }
    W = invsym(W)
    st_matrix("__b", (W * b)')
    st_matrix("__V", W)
    st_matrix("__D", S)
}
end
