* Imai, Quantitative Social Science, Chapter 5 -- discovery (ch05.do).
* The term frequencies of the Federalist Papers and the Twitter adjacency
* matrix are written by ch05_discovery.py (<cache>/sim/); Stata has no network
* commands, so the centralities are computed in Mata below.
clear all
do qss_setup.do
parity_open ch05

* 5.1.4 authorship prediction: Hamilton = 1, Madison = -1
import delimited using "$qss/sim/ch05_tfm.csv", varnames(1) asdouble clear
gen double author = 1 if inlist(essay, 1, 6, 7, 8, 9, 11, 12, 13, 15) | inlist(essay, 16, 17) ///
    | inrange(essay, 21, 36) | inrange(essay, 59, 61) | inrange(essay, 65, 85)
replace author = -1 if inlist(essay, 10, 14, 58) | inrange(essay, 37, 48)
gen byte grp = cond(author == 1, 1, cond(author == -1, 2, ///
    cond(inrange(essay, 49, 57) | inlist(essay, 62, 63), 3, 4)))
sort grp essay
regress author upon there consequently whilst
pex sec5_1_fit
predict double fit
summarize fit if author < .
local sd = r(sd)
summarize author if author == 1 & fit > 0
local h = r(N)
summarize author if author == -1 & fit < 0
local m = r(N)
count if author == 1
local h = `h'/r(N)
count if author == -1
pnum sec5_1_fitted sd `sd' hamilton `h' madison `m'/r(N)

* 5.1.5 leave-one-out cross-validation, disputed essays
gen double loo = .
forvalues i = 1/66 {
    quietly regress author upon there consequently whilst if author < . & _n != `i'
    quietly replace loo = _b[_cons] + _b[upon]*upon + _b[there]*there ///
        + _b[consequently]*consequently + _b[whilst]*whilst in `i'
}
count if author == 1 & loo > 0
local h = r(N)
count if author == -1 & loo < 0
local m = r(N)
count if author == 1
local h = `h'/r(N)
count if author == -1
pnum sec5_1_loo hamilton `h' madison `m'/r(N)
forvalues i = 1/66 {
    pnum sec5_1_loo_pred e`i' loo[`i']
}
forvalues i = 1/11 {
    pnum sec5_1_disputed d`i' fit[`=66+`i'']
}

* Mata: degree, closeness (Wasserman-Faust, out-paths), betweenness
* (Brandes, unnormalized), PageRank (power iteration, dangling nodes spread
* uniformly), and the book's PageRank loop
mata:
void qss_bfs(real matrix A, real scalar s, real colvector dist, real colvector sigma)
{
    real scalar d
    real colvector flow, nxt, idx
    dist = J(rows(A), 1, .)
    sigma = J(rows(A), 1, 0)
    dist[s] = 0
    sigma[s] = 1
    d = 0
    while (1) {
        flow = A' * (sigma :* (dist :== d))
        nxt = (flow :> 0) :& (dist :== .)
        if (!any(nxt)) break
        idx = selectindex(nxt)
        dist[idx] = J(rows(idx), 1, d + 1)
        sigma[idx] = flow[idx]
        d++
    }
}

real colvector qss_closeness(real matrix A)
{
    real scalar n, i, r, T
    real colvector c, dist, sigma, reach
    n = rows(A)
    c = J(n, 1, 0)
    for (i = 1; i <= n; i++) {
        qss_bfs(A, i, dist, sigma)
        reach = selectindex((dist :> 0) :& (dist :< .))
        r = rows(reach)
        if (r > 0) {
            T = sum(dist[reach])
            c[i] = (r/T)*(r/(n - 1))
        }
    }
    return(c)
}

real colvector qss_betweenness(real matrix A)
{
    real scalar n, s, k, w
    real colvector bc, dist, sigma, delta, reach, o, pred
    n = rows(A)
    bc = J(n, 1, 0)
    for (s = 1; s <= n; s++) {
        qss_bfs(A, s, dist, sigma)
        delta = J(n, 1, 0)
        reach = selectindex((dist :> 0) :& (dist :< .))
        if (rows(reach) == 0) continue
        o = reach[order(dist[reach], -1)]
        for (k = 1; k <= rows(o); k++) {
            w = o[k]
            pred = selectindex((A[., w] :!= 0) :& (dist :== dist[w] - 1))
            delta[pred] = delta[pred] + sigma[pred]/sigma[w]*(1 + delta[w])
            bc[w] = bc[w] + delta[w]
        }
    }
    return(bc)
}

real colvector qss_pagerank(real matrix A, real scalar a)
{
    real scalar n, diff
    real colvector out, p, pn
    n = rows(A)
    out = rowsum(A)
    p = J(n, 1, 1/n)
    do {
        pn = (1 - a)/n :+ a*(A' * (p :/ (out + (out :== 0))) :+ sum(p :* (out :== 0))/n)
        diff = max(abs(pn - p))
        p = pn
    } while (diff > 1e-15)
    return(p)
}

real colvector qss_book_pagerank(real matrix A, real scalar d)
{
    real scalar n, j, diff
    real colvector deg, pr, pre
    n = rows(A)
    deg = rowsum(A)
    pr = J(n, 1, 1/n)
    diff = 100
    while (diff > 0.001) {
        pre = pr
        for (j = 1; j <= n; j++) pr[j] = (1 - d)/n + d*sum(A[., j] :* pr :/ deg)
        diff = max(abs(pr - pre))
    }
    return(pr)
}
end

* 5.2.1-5.2.2 Florentine marriages (undirected: betweenness counted once per pair)
qssimport DISCOVERY florentine.csv
putmata F = (acciaiuol-tornabuon), replace
mata: st_matrix("D", rowsum(F))
mata: st_matrix("C", qss_closeness(F))
mata: st_matrix("B", qss_betweenness(F)/2)
forvalues j = 1/16 {
    pnum sec5_2_flo_degree v`j' D[`j',1]
}
forvalues j = 1/16 {
    pnum sec5_2_flo_closeness v`j' C[`j',1]
}
forvalues j = 1/16 {
    pnum sec5_2_flo_betweenness v`j' B[`j',1]
}

* 5.2.3-5.2.4 Twitter: rows follow columns
import delimited using "$qss/sim/ch05_twitter_adj.csv", varnames(nonames) asdouble clear
putmata T = (v*), replace
mata: U = (T + T') :> 0
mata: st_matrix("IN", colsum(T)')
mata: st_matrix("OUT", rowsum(T))
mata: st_matrix("CO", qss_closeness(T))
mata: st_matrix("CI", qss_closeness(T'))
mata: st_matrix("BD", qss_betweenness(T))
mata: st_matrix("BU", qss_betweenness(U)/2)
mata: st_matrix("PR", qss_pagerank(T, 0.85))
foreach m in IN OUT CI CO BD BU PR {
    local id = cond("`m'" == "IN", "indegree", cond("`m'" == "OUT", "outdegree", ///
        cond("`m'" == "CI", "close_in", cond("`m'" == "CO", "close_out", ///
        cond("`m'" == "BD", "btw_directed", cond("`m'" == "BU", "btw_undirected", "pagerank"))))))
    forvalues j = 1/91 {
        pnum sec5_2_tw_`id' v`j' `m'[`j',1]
    }
}

* the book's PageRank loop on four nodes, and the converged PageRank
mata: toy = (0, 1, 0, 1 \ 1, 0, 1, 0 \ 0, 1, 0, 0 \ 0, 1, 0, 0)
mata: st_matrix("BK", qss_book_pagerank(toy, 0.85))
mata: st_matrix("TY", qss_pagerank(toy, 0.85))
forvalues j = 1/4 {
    pnum sec5_2_book_pagerank v`j' BK[`j',1]
}
forvalues j = 1/4 {
    pnum sec5_2_toy_pagerank v`j' TY[`j',1]
}

parity_close
