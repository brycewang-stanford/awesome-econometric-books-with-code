*! psenu.ado -- Rosenbaum's U-statistic sensitivity bound for matched pairs
* psenu <id> <var> <m> <m1> <m2> <gamma> [<gamma> ...]
* The one-sided p-value bound of DOS2::senU(d, gamma, m, m1, m2, exact=FALSE)
* (original/R/senU.R): scores q = sum_{l=m1..m2} l C(m,l) p^(l-1) (1-p)^(m-l),
* p = rank(|d|)/n (average ranks, zeros ranked and given score 0); statistic
* T = sum q [d > 0], E = G/(1+G) sum q, V = G/(1+G)^2 sum q^2 under bias G.
* Exports terms g<k> (the k-th gamma) with the p-value bound.
program define psenu
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken m 0 : 0
    gettoken m1 0 : 0
    gettoken m2 0 : 0
    tempvar r
    egen double `r' = rank(abs(`v')) if !missing(`v')
    local k = 0
    foreach g of local 0 {
        local ++k
        mata: _psenu("`v'", "`r'", `m', `m1', `m2', `g')
        pnum `id' g`k' r(p)
    }
end

version 18
mata:
void _psenu(string scalar v, string scalar r, real scalar m, real scalar m1,
            real scalar m2, real scalar g)
{
    real colvector d, pk, q
    real scalar n, l, pr, t, e, va
    d = st_data(., v, r); pk = st_data(., r, r)
    n = rows(d)
    pk = pk / n
    q = J(n, 1, 0)
    for (l = m1; l <= m2; l++) q = q + l * comb(m, l) * pk:^(l - 1) :* (1 :- pk):^(m - l)
    q = q :* (abs(d) :> 0)
    pr = g / (1 + g)
    t = sum(q :* (d :> 0)); e = pr * sum(q); va = pr * (1 - pr) * sum(q:^2)
    st_rclear()
    st_numscalar("r(p)", normal(-(t - e) / sqrt(va)))
}
end
