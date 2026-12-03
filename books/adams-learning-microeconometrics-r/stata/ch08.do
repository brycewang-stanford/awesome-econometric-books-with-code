* Adams, Learning Microeconometrics with R -- Chapter 8, auctions (ch08.do).
* The simulated draws are the ones ch08_auctions.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch08

mata:
real colvector sealed(real colvector b, real scalar N, real scalar eps)
{
    real scalar i
    real colvector H, h
    H = J(rows(b), 1, .); h = H
    for (i = 1; i <= rows(b); i++) {
        H[i] = mean(b :< b[i])
        h[i] = (mean(b :< b[i] + eps) - mean(b :< b[i] - eps))/(2*eps)
    }
    return(b + H:^(N - 1):/((N - 1)*h:*H:^(N - 2)))
}
real matrix english(real colvector p, real scalar N)
{
    real scalar K, eps, step, mn, mx, gp, k
    real matrix F
    K = 100; eps = 1e-8
    step = (max(p) - min(p))/K
    F = J(K, 2, .)
    mn = min(p) - eps; mx = mn + step
    F[1, 1] = (mn + mx)/2
    gp = mean((p :> mn) :& (p :< mx))
    F[1, 2] = (gp/N)^(1/(N - 1))
    for (k = 2; k <= K; k++) {
        mn = mx - eps; mx = mn + step
        F[k, 1] = (mn + mx)/2
        gp = mean((p :> mn) :& (p :< mx))
        F[k, 2] = gp/(N*(N - 1)*F[k-1, 2]^(N - 2)*(1 - F[k-1, 2])) + F[k-1, 2]
    }
    return(F)
}
// R's summary(): min, q1, median, mean, q3, max, without the missing values
real rowvector summ(real colvector v)
{
    v = select(v, v :< .)
    return((min(v), rq7(v, .25), rq7(v, .5), mean(v), rq7(v, .75), max(v)))
}
void fv_post(real matrix F) st_matrix("F", (F[10, 2], F[25, 2], F[50, 2], F[75, 2], F[100, 2], F[50, 1]))
end

* 8.2 sealed-bid simulation: two-bidder auctions
import delimited "$adm/sim/ch08_sealed.csv", asdouble clear
keep if n == 2
mata: b = 0.5*(st_data(., "v1") \ st_data(., "v2")); st_matrix("S", (rows(b), summ(sealed(b, 2, 0.5))))
pnum sec8_2_sealed n S[1,1] min S[1,2] q1 S[1,3] med S[1,4] mean S[1,5] q3 S[1,6] max S[1,7]

* 8.3 English simulation: the price is the second-highest value
import delimited "$adm/sim/ch08_english.csv", asdouble clear
mata:
V = st_data(., "v1 v2 v3 v4 v5 v6 v7 v8 v9 v10"); nb = st_data(., "n")
p = J(0, 1, .)
for (i = 1; i <= rows(V); i++) {
    if (nb[i] == 2) p = p \ sort(V[i, 1..2]', -1)[2]
}
fv_post(english(p, 2)); st_numscalar("np", rows(p))
end
pnum sec8_3_english n np F10 F[1,1] F25 F[1,2] F50 F[1,3] F75 F[1,4] F100 F[1,5] x50 F[1,6]

* 8.4 timber auctions
import delimited "$adm/auctions.csv", varnames(1) clear
destring log_value, replace force
gen double salvY = salvage == "Y"
regress log_amount salvY acres salesize log_value haul roadconstruction i.species i.region i.forest i.district
predict double norm_bid if e(sample), residuals
matrix b = e(b)
matrix V = e(V)
matrix b = b[1, "salvY".."roadconstruction"]
matrix V = V["salvY".."roadconstruction", "salvY".."roadconstruction"]
local N = e(N)
ereturn post b V, obs(`N')
pex sec8_4_lm1

mata:
st_view(nbid = ., ., "norm_bid"); st_sview(meth = ., ., "methodofsale")
nb = st_data(., "num_bidders"); rk = st_data(., "rank")
b = select(nbid, (nb :== 2) :& (meth :== "S"))
st_matrix("B", summ(b)); st_matrix("S", summ(sealed(b, 2, 0.5)))
p = select(nbid, (nb :== 2) :& (meth :== "A") :& (rk :== 2))
fv_post(english(p, 2)); st_numscalar("np", rows(p))
end
pnum sec8_4_bids min B[1,1] q1 B[1,2] med B[1,3] mean B[1,4] q3 B[1,5] max B[1,6]
pnum sec8_4_values min S[1,1] q1 S[1,2] med S[1,3] mean S[1,4] q3 S[1,5] max S[1,6]
pnum sec8_4_english n np F10 F[1,1] F25 F[1,2] F50 F[1,3] F75 F[1,4] F100 F[1,5] x50 F[1,6]

* 8.5 large auctions
foreach N in 6 3 2 {
    mata: fv_post(english(select(nbid, (nb :> 5) :& (meth :== "A") :& (rk :== 2)), `N'))
    pnum sec8_5_english`N' F10 F[1,1] F25 F[1,2] F50 F[1,3] F75 F[1,4] F100 F[1,5] x50 F[1,6]
}
mata:
b = select(nbid, (nb :> 5) :& (meth :== "S"))
v = sealed(b, 6, 3)
st_matrix("S", (rows(b), missing(v), summ(v)))
end
pnum sec8_5_sealed6 n S[1,1] nan S[1,2] min S[1,3] q1 S[1,4] med S[1,5] mean S[1,6] q3 S[1,7] max S[1,8]

parity_close
