* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 11 (ch11.do).
clear all
do pf_setup.do
parity_open ch11

* Listing 11.1: SPI sectors (the SPI itself dropped), last value carried forward, covariance of discrete returns (%)
import delimited using "$csv/SPISECTOR.csv", clear asdouble case(preserve)
local sec BASI INDU CONG HLTH CONS TELE UTIL FINA TECH
foreach v of local sec {
    quietly replace `v' = `v'[_n-1] if missing(`v')
    gen double r`v' = 100 * (`v' / `v'[_n-1] - 1)
}
drop in 1
local rsec
foreach v of local sec {
    local rsec `rsec' r`v'
}
quietly correlate `rsec', covariance
matrix C = r(C)
display "N = " r(N)
forvalues j = 1/9 {
    forvalues i = `j'/9 {
        local a : word `i' of `sec'
        local b : word `j' of `sec'
        file write pfile "ex11_1_cov,c`a'_`b'," %21.0g (C[`i',`j']) ",0" _n
    }
}

* Listing 11.3: INDTRACK6, weeks 1-260 in sample (259 returns), 260-290 out of sample
import delimited using "$csv/INDTRACK6.csv", clear asdouble case(preserve)
mata: P = st_data(., (st_varindex("Index")..st_varindex("S457")))
keep if obs <= 260
gen double rM = 100 * (Index / Index[_n-1] - 1)
forvalues j = 1/457 {
    quietly gen double r`j' = 100 * (S`j' / S`j'[_n-1] - 1)
}
drop in 1
matrix TAU = J(1, 457, .)
forvalues j = 1/457 {
    quietly ktau r`j' rM
    matrix TAU[1, `j'] = r(tau_b)
}

mata:
RM = st_data(., "rM")
RA = st_data(., (st_varindex("r1")..st_varindex("r457")))
n = rows(RM)
k = cols(RA)
names = J(k, 1, "")
for (j = 1; j <= k; j++) names[j] = "S" + strofreal(j)
dm = RM :- mean(RM)
beta = ((RA :- mean(RA))' * dm / (n - 1) / variance(RM))
tau = st_matrix("TAU")'
theta = 2 * tau :/ (1 :- tau)
lam = 2 :^ (-1 :/ theta)
mb = sort(beta, 1)[(k + 1) / 2]
ml = sort(lam, 1)[(k + 1) / 2]
sb = selectindex(beta :< mb)
st = selectindex(lam :< ml)
wb = -ln(abs(beta[sb]))
wb = wb / sum(wb) * 100
wt = -ln(lam[st])
wt = wt / sum(wt) * 100
inter = rows(selectindex((beta :< mb) :& (lam :< ml))) / rows(sb) * 100

void putvec(string scalar mname, real colvector v, string colvector nm)
{
    st_matrix(mname, v')
    st_matrixcolstripe(mname, (J(rows(nm), 1, ""), nm))
}
putvec("B", beta, names)
putvec("T", tau, names)
putvec("LAM", lam, names)
putvec("WB", wb, names[sb])
putvec("WT", wt, names[st])
st_numscalar("nb", rows(sb)); st_numscalar("nt", rows(st)); st_numscalar("inter", inter)
st_numscalar("mb", mb); st_numscalar("ml", ml)

// out of sample: prices of weeks 260..290
Po = P[260..290, .]
T = rows(Po)
R = Po[2..T, .] :/ Po[1..T-1, .]
eq = J(T, 3, .)
eq[1, 1] = 100
eq[1, 2] = sum(wb)
eq[1, 3] = sum(wt)
Elb = J(T, rows(sb), .); Elb[1, .] = wb'
Etd = J(T, rows(st), .); Etd[1, .] = wt'
for (t = 2; t <= T; t++) {
    eq[t, 1] = eq[t - 1, 1] * R[t - 1, 1]
    Elb[t, .] = Elb[t - 1, .] :* R[t - 1, 1 :+ sb']
    Etd[t, .] = Etd[t - 1, .] :* R[t - 1, 1 :+ st']
}
eq[., 2] = rowsum(Elb)
eq[., 3] = rowsum(Etd)
st_matrix("EQ", eq')

// Listing 11.5: key measures
real rowvector risk(real matrix X, real colvector w)
{
    real colvector pr, wv
    real matrix S
    real scalar sd, es
    pr = X * (w / 100)
    sd = sqrt(variance(pr))
    es = abs(mean(pr) - sd * normalden(invnormal(0.95)) / 0.05)
    S = variance(X)
    wv = w :* sqrt(diagonal(S))
    return((sd * 100, es * 100, sum(wv) / sqrt(w' * S * w), sum(wv :^ 2) / sum(wv)^2))
}
RAdec = RA / 100
rl = risk(RAdec[., sb], wb)
rt = risk(RAdec[., st], wt)
st_matrix("RL", rl); st_matrix("RT", rt)

real scalar ann(real colvector r) return(exp(sum(ln(1 :+ r)))^(52 / rows(r)) - 1)
real rowvector km(real colvector e, real colvector bm)
{
    real colvector ra
    ra = e[2..rows(e)] :/ e[1..rows(e) - 1] :- 1
    return((ann(ra) * 100, (ann(ra) - ann(bm)) / (sqrt(variance(ra - bm)) * sqrt(52)),
            mean(select(ra, bm :> 0)) / mean(select(bm, bm :> 0)),
            mean(select(ra, bm :<= 0)) / mean(select(bm, bm :<= 0))))
}
bm = R[., 1] :- 1
kl = km(eq[., 2], bm)
kt = km(eq[., 3], bm)
st_matrix("KL", kl); st_matrix("KT", kt)
end

pmat ex11_3_beta B
pmat ex11_3_tau T
pmat ex11_3_lambda LAM
pmat ex11_3_wbeta WB
pmat ex11_3_wtd WT
pnum ex11_3_select n_beta nb n_td nt intersection inter median_beta mb median_lambda ml
matrix E1 = EQ[1, 1...]
matrix E2 = EQ[2, 1...]
matrix E3 = EQ[3, 1...]
pvec ex11_3_equity_bm w E1
pvec ex11_3_equity_lb w E2
pvec ex11_3_equity_td w E3
pnum ex11_5_risk lb_sd RL[1,1] td_sd RT[1,1] lb_es95 RL[1,2] td_es95 RT[1,2] lb_dr RL[1,3] td_dr RT[1,3] lb_cr RL[1,4] td_cr RT[1,4]
pnum ex11_5_km lb_return KL[1,1] lb_ir KL[1,2] lb_up KL[1,3] lb_down KL[1,4] td_return KT[1,1] td_ir KT[1,2] td_up KT[1,3] td_down KT[1,4]

parity_close
