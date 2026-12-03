*! crump.ado -- optimal trimming threshold of Crump, Hotz, Imbens and Mitnik
* (2009): crump psvar; r(alpha), r(gamma).
* With g = 1/(e(1-e)), gamma solves gamma = 2 E[g | g <= gamma]; the sample
* equation is solved exactly between consecutive order statistics of g, and
* among several roots the one with the smallest sum(g[1..k])/k^2 is taken.
* alpha = 1/2 - sqrt(1/4 - 1/gamma); alpha = 0 when max g <= 2 mean g.
program define crump, rclass
    syntax varname(numeric)
    mata: _crump("`varlist'")
    return scalar alpha = r_alpha
    return scalar gamma = r_gamma
end

mata:
void _crump(string scalar pv)
{
    real colvector e, g, cm
    real scalar n, k, root, nxt, obj, best, gam
    e = st_data(., pv)
    e = select(e, e :< . :& e :> 0 :& e :< 1)
    g = sort(1 :/ (e :* (1 :- e)), 1)
    n = rows(g)
    if (g[n] <= 2*mean(g)) {
        st_numscalar("r_alpha", 0)
        st_numscalar("r_gamma", .)
        return
    }
    cm = runningsum(g) :/ (1::n)
    best = .
    gam = .
    for (k = 1; k <= n; k++) {
        root = 2*cm[k]
        nxt = (k < n ? g[k+1] : .)
        if (root >= g[k] & root < nxt) {
            obj = cm[k]*k/k^2
            if (obj < best) {
                best = obj
                gam = root
            }
        }
    }
    st_numscalar("r_gamma", gam)
    st_numscalar("r_alpha", 0.5 - sqrt(0.25 - 1/gam))
}
end
