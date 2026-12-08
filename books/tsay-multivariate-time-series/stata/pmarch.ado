*! pmarch.ado -- MTS MarchTest's Q(m) statistic (book-local)
* pmarch <id> <lags> <varlist>: e_t = a_t' C0^-1 a_t - k with a_t centred and
* C0 the sample covariance, then wntestq e, lags(m); terms Q<m>, p<m>.
program define pmarch
    gettoken id 0 : 0
    gettoken m 0 : 0
    syntax varlist
    marksample touse
    tempvar e
    quietly gen double `e' = .
    mata: _pmarch("`varlist'", "`e'", "`touse'")
    quietly wntestq `e', lags(`m')
    pnum `id' Q`m' r(stat) p`m' r(p)
end

mata:
void _pmarch(string scalar vars, string scalar out, string scalar touse)
{
    real matrix X, Xc
    X = st_data(., tokens(vars), touse)
    Xc = X :- mean(X)
    st_store(., out, touse, rowsum((Xc * invsym(variance(X))) :* Xc) :- cols(X))
}
end
