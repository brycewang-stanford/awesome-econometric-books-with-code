*! pacc -- point accuracy (RMSE, MAE, MAPE in %, MASE) of a pbench method
*! fitted on the observations with train==1 and scored on the next h ones.
*! MASE scales by the in-sample mean absolute seasonal difference at lag mase().
program define pacc
    version 18
    syntax anything(name=id) , Var(varname) Train(varname) Method(string) ///
        H(integer) [Period(integer 1) Mase(integer 1)]
    tempname F
    preserve
    quietly keep if `train' == 1
    pbench x, var(`var') method(`method') h(`h') period(`period') noexport
    matrix `F' = r(F)
    restore
    mata: _pacc("`var'", "`train'", `h', `mase', "`F'")
    pnum `id' rmse _pacc_rmse mae _pacc_mae mape _pacc_mape mase _pacc_mase
end

mata:
void _pacc(string scalar v, string scalar tr, real scalar h, real scalar m, string scalar F)
{
    real colvector y, t, ytr, yte, f, e
    y = st_data(., v); t = st_data(., tr)
    ytr = select(y, t :== 1); yte = select(y, t :== 0)[|1 \ h|]
    f = st_matrix(F)[., 1]
    e = yte - f
    st_numscalar("_pacc_rmse", sqrt(mean(e:^2)))
    st_numscalar("_pacc_mae", mean(abs(e)))
    st_numscalar("_pacc_mape", 100 * mean(abs(e :/ yte)))
    st_numscalar("_pacc_mase", mean(abs(e)) / mean(abs(ytr[|m+1 \ rows(ytr)|] - ytr[|1 \ rows(ytr)-m|])))
}
end
