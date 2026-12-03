*! pcd.ado -- the statistics of plm's pcdtest from one variable
* pcd <var>, id(<panel var>) t(<time var>) [w(<Stata matrix>)]
* For every pair of units: the correlation of <var> over their common periods
* (each series centred on those periods) and T_ij; returns r(cd) (Pesaran's CD,
* sqrt(1/#pairs) sum sqrt(T_ij) rho_ij), r(rho) and r(absrho) (averages of
* rho_ij and |rho_ij|), r(pairs). With w(), only pairs with a nonzero weight
* (units in sorted order) count: the local CD test.
program define pcd, rclass
    syntax varname, id(varname) t(varname) [w(name)]
    preserve
    keep `varlist' `id' `t'
    quietly drop if missing(`varlist')
    quietly egen long _u = group(`id')
    quietly egen long _p = group(`t')
    mata: _pcd("`varlist'", "`w'")
    restore
    return scalar cd = r(cd)
    return scalar rho = r(rho)
    return scalar absrho = r(absrho)
    return scalar pairs = r(pairs)
end

mata:
void _pcd(string scalar v, string scalar wname)
{
    real colvector e, u, p
    real matrix E, W
    real scalar N, Tn, i, j, k, s, sr, sa, n
    real colvector m, a, b
    e = st_data(., v); u = st_data(., "_u"); p = st_data(., "_p")
    N = max(u); Tn = max(p)
    E = J(Tn, N, .)
    for (k = 1; k <= rows(e); k++) E[p[k], u[k]] = e[k]
    if (wname != "") W = st_matrix(wname)
    s = 0; sr = 0; sa = 0; n = 0
    for (i = 1; i <= N; i++) {
        for (j = i + 1; j <= N; j++) {
            if (wname != "") {
                if (W[i, j] == 0 & W[j, i] == 0) continue
            }
            m = (E[., i] :< .) :& (E[., j] :< .)
            if (sum(m) < 3) continue
            a = select(E[., i], m); b = select(E[., j], m)
            a = a :- mean(a); b = b :- mean(b)
            r = (a' * b) / sqrt((a' * a) * (b' * b))
            s = s + sqrt(sum(m)) * r; sr = sr + r; sa = sa + abs(r); n++
        }
    }
    st_numscalar("r(cd)", s / sqrt(n))
    st_numscalar("r(rho)", sr / n)
    st_numscalar("r(absrho)", sa / n)
    st_numscalar("r(pairs)", n)
}
end
