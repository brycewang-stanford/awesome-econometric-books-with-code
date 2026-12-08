* QuantEcon, "Hansen and Singleton (1982)": two-step GMM of the Euler
* equation, Table I by lag length (ch05.do).
clear all
do qel_setup.do
parity_open ch05

import delimited using "$csv/hansen_singleton_1982.csv", clear asdouble case(preserve)
gen double d = date(date, "YMD")
keep if d >= td(28feb1959) & d <= td(31dec1978)
gen m = mofd(d)
tsset m, monthly
rename gross_real_return R
rename gross_cons_growth gc

* Lecture's variance (D' S(b2)^-1 D)^-1 / T and J = T g' S(b2)^-1 g, with S
* uncentred, evaluated at Stata's two-step estimate (Mata).
capture mata mata drop hsvar()
mata:
void hsvar(string scalar touse, string scalar zlist, real scalar gam, real scalar bet)
{
    real colvector R, g, e, c
    real matrix Z, M, S, D, Si, V
    real rowvector gbar
    real scalar n
    R = st_data(., "R", touse)
    g = st_data(., "gc", touse)
    Z = J(rows(R), 1, 1), st_data(., zlist, touse)
    n = rows(R)
    c = bet :* g:^(-gam) :* R
    e = c :- 1
    M = e :* Z
    S = M' * M / n
    Si = invsym(S)
    D = Z' * (-c :* ln(g), g:^(-gam) :* R) / n
    V = invsym(D' * Si * D) / n
    gbar = colsum(M) / n
    st_numscalar("se_g", sqrt(V[1, 1]))
    st_numscalar("se_b", sqrt(V[2, 2]))
    st_numscalar("Jlec", n * gbar * Si * gbar')
}
end

foreach p in 1 2 4 6 {
    gmm ({beta=0.99} * gc^(-{gamma=1}) * R - 1), instruments(L(1/`p').R L(1/`p').gc) ///
        winitial(identity) twostep wmatrix(robust) conv_maxiter(1000) conv_ptol(1e-12) ///
        conv_vtol(1e-16)
    tempvar touse
    gen byte `touse' = e(sample)
    local N = e(N)
    scalar gam = _b[gamma:_cons]
    scalar bet = _b[beta:_cons]
    * gmm's own vce(robust): the weight of the final round with S at the estimate
    pse sec5_1_nlag`p'_vcerobust gamma gam _se[gamma:_cons] beta bet _se[beta:_cons]
    file write pfile "sec5_1_nlag`p'_vcerobust,_N," %21.0g (`N') "," _n
    estat overid
    scalar Jst`p' = r(J)
    scalar df`p' = r(J_df)
    local zl
    forvalues j = 1/`p' {
        local zl `zl' L`j'.R L`j'.gc
    }
    fvrevar `zl'
    mata: hsvar("`touse'", "`r(varlist)'", st_numscalar("gam"), st_numscalar("bet"))
    pse sec5_1_nlag`p' gamma gam se_g beta bet se_b
    file write pfile "sec5_1_nlag`p',_N," %21.0g (`N') "," _n
    scalar J`p' = Jlec
}
* J as estat overid reports it (the weight matrix of the final round); the
* lecture's J with S re-estimated at b2 (Jlec) is in the log only
pnum sec5_1_j J1 Jst1 J2 Jst2 J4 Jst4 J6 Jst6 df1 df1 df2 df2 df4 df4 df6 df6
display "lecture's J: " J1 " " J2 " " J4 " " J6

parity_close
