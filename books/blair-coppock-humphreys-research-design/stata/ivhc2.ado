*! ivhc2.ado -- 2SLS with estimatr's HC2 standard errors (iv_robust default)
* ivhc2 <y> <d> <z> [if]: one endogenous regressor, one instrument, constant.
* Leverage from the second-stage design (fitted D); residuals use D itself.
program define ivhc2, eclass
    syntax varlist(min=3 max=3) [if]
    marksample touse
    gettoken y rest : varlist
    gettoken d z : rest
    tempname b V
    mata: _ivhc2("`y'", "`d'", "`z'", "`touse'", "`b'", "`V'")
    matrix colnames `b' = `d' _cons
    matrix colnames `V' = `d' _cons
    matrix rownames `V' = `d' _cons
    quietly count if `touse'
    local N = r(N)
    ereturn post `b' `V', obs(`N') dof(`=`N' - 2') esample(`touse')
    ereturn display
end

mata:
void _ivhc2(string scalar y, string scalar d, string scalar z, string scalar touse, string scalar bn, string scalar vn)
{
    real colvector Y, e, h
    real matrix X, Zm, Xh, A, B
    Y = st_data(., y, touse)
    X = (st_data(., d, touse), J(rows(Y), 1, 1))
    Zm = (st_data(., z, touse), J(rows(Y), 1, 1))
    Xh = Zm * invsym(Zm' * Zm) * Zm' * X
    A = invsym(Xh' * Xh)
    B = A * Xh' * Y
    e = Y - X * B
    h = rowsum((Xh * A) :* Xh)
    st_matrix(bn, B')
    st_matrix(vn, A * (Xh' * (Xh :* (e:^2 :/ (1 :- h)))) * A)
}
end
