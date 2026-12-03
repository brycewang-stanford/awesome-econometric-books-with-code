*! nnround.ado -- MatchIt's greedy nearest-neighbour matching without
* replacement (method = "nearest", m.order = "largest"):
*   nnround treat distance, ratio(#) generate(newvar) [caliper(#) subclass(newvar)]
* The treated units, in descending order of the distance, each take their
* nearest unused control in turn; with ratio(k) this is repeated k times
* (MatchIt matches in rounds). A caliper is in the units of the distance.
* Distances within 1e-9 of each other are ties (they are equal but for the
* rounding of the fitted scores); a tie goes to the control that comes last
* in the data, which is what MatchIt does (two days of the book's data with
* the same covariates show it). newvar is 1 for the matched units, 0 otherwise; subclass()
* holds the row number of the treated unit of each matched set.
program define nnround
    syntax varlist(min=2 max=2 numeric), Ratio(integer) GENerate(name) [CALiper(real -1) SUBclass(name)]
    gettoken t d : varlist
    quietly gen double `generate' = 0
    if "`subclass'" == "" tempvar subclass
    quietly gen double `subclass' = .
    mata: _nnround("`t'", "`d'", `ratio', `caliper', "`generate'", "`subclass'")
end

mata:
void _nnround(string scalar tv, string scalar dv, real scalar k, real scalar cal, string scalar gv,
    string scalar sv)
{
    real colvector t, d, w, T, C, used, sub
    real scalar r, i, j, best, bd, dist
    t = st_data(., tv)
    d = st_data(., dv)
    w = J(rows(t), 1, 0)
    sub = J(rows(t), 1, .)
    T = selectindex(t :== 1)
    C = selectindex(t :== 0)
    T = T[order(-d[T], 1)]
    used = J(rows(C), 1, 0)
    for (r = 1; r <= k; r++) {
        for (i = 1; i <= rows(T); i++) {
            best = 0
            bd = .
            for (j = 1; j <= rows(C); j++) {
                if (used[j]) continue
                dist = abs(d[C[j]] - d[T[i]])
                if (cal >= 0 & dist > cal) continue
                if (bd >= . | dist <= bd + 1e-9) {
                    bd = dist
                    best = j
                }
            }
            if (best) {
                used[best] = 1
                w[C[best]] = 1
                w[T[i]] = 1
                sub[C[best]] = T[i]
                sub[T[i]] = T[i]
            }
        }
    }
    st_store(., gv, w)
    st_store(., sv, sub)
}
end
