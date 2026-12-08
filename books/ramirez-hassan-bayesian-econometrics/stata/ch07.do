* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 7 (ch07.do).
clear all
do bh_setup.do
parity_open ch07
* bayesmh samples the coefficients by adaptive Metropolis-Hastings (Gibbs is
* not available for them with an mvnormal likelihood): 50,000 draws after 10,000
local mclong mcmcsize(50000) burnin(10000) rseed(10101)

* 7.1 multivariate regression: institutions
import delimited using "$app/4Institutions.csv", clear asdouble case(preserve)
mvreg logpcGDP95 PAER = logMort Africa Asia Other
pex ex7_1_ols_gdp, eq(logpcGDP95)
pex ex7_1_ols_paer, eq(PAER)
gen double one = 1
mata:
X = st_data(., ("one", "logMort", "Africa", "Asia", "Other"))
Y = st_data(., ("logpcGDP95", "PAER"))
N = rows(X); K = cols(X); M = cols(Y)
Bhat = invsym(X'X) * X'Y
S = (Y - X*Bhat)' * (Y - X*Bhat)
Vn = invsym(I(K)/100 + X'X)
Bn = Vn * (X'X * Bhat)
Psin = 5*I(M) + S + Bhat'X'X*Bhat - Bn'*invsym(Vn)*Bn
an = 5 + N
Sm = Psin / (an - M - 1)
sdB = sqrt(diagonal(Vn) * diagonal(Sm)')
st_matrix("B1", Bn[., 1]'); st_matrix("S1", sdB[., 1]')
st_matrix("B2", Bn[., 2]'); st_matrix("S2", sdB[., 2]')
st_matrix("SIG", (Sm[1,1], Sm[1,2], Sm[2,2], an))
end
local names _cons logMort Africa Asia Other
foreach e in 1 2 {
    local id = cond(`e' == 1, "ex7_1_gdp", "ex7_1_paer")
    forvalues j = 1/5 {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (B`e'[1,`j']) "," %21.0g (S`e'[1,`j']) _n
    }
    file write pfile "`id',_N,64," _n
}
matrix colnames SIG = s11 s12 s22 a_n
pmat ex7_1_sigma SIG

* 7.2 SUR: utilities with all three bills positive
import delimited using "$app/Utilities.csv", clear asdouble case(preserve)
keep if Electricity != 0 & Water != 0 & Gas != 0
gen double ly1 = ln(Electricity)
gen double ly2 = ln(Water)
gen double ly3 = ln(Gas)
local p LnPriceElect LnPriceWater LnPriceGas IndSocio1 IndSocio2
local X1 `p' Altitude Nrooms HouseholdMem Lnincome
local X2 `p' Nrooms HouseholdMem
local X3 `p' Altitude Nrooms HouseholdMem
sureg (ly1 `X1') (ly2 `X2') (ly3 `X3')
pex ex7_2_fgls_e, eq(ly1)
pex ex7_2_fgls_w, eq(ly2)
pex ex7_2_fgls_g, eq(ly3)
* Bayesian SUR: bayesmh (mvnormal likelihood, iwishart prior) does not mix here
* (adaptive MH on 27 coefficients: "invalid initial state", efficiency .001, chains
* that do not move), so the book's Gibbs sampler (bayesm rsurGibbs) is written in
* Mata: beta | Sigma normal, Sigma | beta ~ IW(3 + N, 5 I + E'E); prior beta ~ N(0, 100 I).
* 10,000 draws after 2,000; MCSE by batch means (50 batches of 200).
set seed 10101
gen double one = 1
mata:
y = st_data(., ("ly1", "ly2", "ly3"))
Xa = st_data(., tokens(st_local("X1") + " one"))
Xb = st_data(., tokens(st_local("X2") + " one"))
Xc = st_data(., tokens(st_local("X3") + " one"))
Xp = (&Xa, &Xb, &Xc)
N = rows(y); M = 3
k = (cols(*Xp[1]), cols(*Xp[2]), cols(*Xp[3])); K = sum(k)
lo = (1, 1 + k[1], 1 + k[1] + k[2]); hi = lo + k :- 1
XtX = J(K, K, 0); XtY = J(K, M, 0)
for (i = 1; i <= M; i++) {
    for (j = 1; j <= M; j++) XtX[|lo[i], lo[j] \ hi[i], hi[j]|] = (*Xp[i])' * (*Xp[j])
    XtY[|lo[i], 1 \ hi[i], M|] = (*Xp[i])' * y
}
b = J(K, 1, 0)
for (i = 1; i <= M; i++) b[|lo[i] \ hi[i]|] = invsym((*Xp[i])' * (*Xp[i])) * (*Xp[i])' * y[., i]
E = J(N, M, .)
for (i = 1; i <= M; i++) E[., i] = y[., i] - (*Xp[i]) * b[|lo[i] \ hi[i]|]
Sigma = E'E / N
S = 10000; B = 2000
D = J(S, K, .)
for (s = 1; s <= S + B; s++) {
    Si = invsym(Sigma)
    P = I(K) / 100; v = J(K, 1, 0)
    for (i = 1; i <= M; i++) {
        for (j = 1; j <= M; j++) P[|lo[i], lo[j] \ hi[i], hi[j]|] = P[|lo[i], lo[j] \ hi[i], hi[j]|] + Si[i, j] * XtX[|lo[i], lo[j] \ hi[i], hi[j]|]
        v[|lo[i] \ hi[i]|] = v[|lo[i] \ hi[i]|] + XtY[|lo[i], 1 \ hi[i], M|] * Si[i, .]'
    }
    V = invsym(P); V = (V + V') / 2
    b = V * v + cholesky(V) * rnormal(K, 1, 0, 1)
    for (i = 1; i <= M; i++) E[., i] = y[., i] - (*Xp[i]) * b[|lo[i] \ hi[i]|]
    Sc = invsym(5 * I(M) + E'E); Sc = (Sc + Sc') / 2
    Z = rnormal(3 + N, M, 0, 1) * cholesky(Sc)'
    Sigma = invsym(Z'Z)
    if (s > B) D[s - B, .] = b'
}
mb = mean(D)'
bm = J(50, K, .)
for (g = 1; g <= 50; g++) bm[g, .] = mean(D[|(g - 1) * 200 + 1, 1 \ g * 200, K|])
mc = sqrt(diagonal(variance(bm)) / 50)
st_matrix("SURb", mb'); st_matrix("SURse", mc')
end
local names
foreach e in 1 2 3 {
    foreach v of local X`e' {
        local names `names' `=cond(`e' == 1, "`v'", "ly`e':`v'")'
    }
    local names `names' `=cond(`e' == 1, "_cons", "ly`e':_cons")'
}
local K : word count `names'
forvalues j = 1/`K' {
    local nm : word `j' of `names'
    file write pfile "ex7_2,`nm'," %21.0g (SURb[1,`j']) "," %21.0g (SURse[1,`j']) _n
}
file write pfile "ex7_2,_N,`=_N'," _n

* 7.3 instrumental variables (simulated)
import delimited using "$sim/iv.csv", clear asdouble
ivregress 2sls y (x = z), small
pex ex7_3_2sls
matrix V3 = 3*I(2)
bayesmh (y x) (x z), likelihood(mvnormal({Sigma,m})) ///
    prior({y:} {x:}, normal(0, 1000)) prior({Sigma,m}, iwishart(2, 3, V3)) ///
    block({y:}) block({x:}) block({Sigma,m}, gibbs) `mclong'
pmcmc ex7_3, params({y:})

* 7.4 bivariate probit
import delimited using "$app/7HealthMed.csv", clear asdouble case(preserve)
gen long obs = _n
bysort id (obs): gen j = _n
drop obs Constant
reshape wide y, i(id) j(j)
biprobit y1 y2 Female Age Fair Good Excellent PTL
pex ex7_4_mle_y1, eq(y1)
pex ex7_4_mle_y2, eq(y2)
pnum ex7_4_rho rho_errors e(rho)

parity_close
