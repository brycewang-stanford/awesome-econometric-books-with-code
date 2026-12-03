* FPP, the Pythonic Way -- Chapter 3, time series decomposition (ch03.do).
* Run ch03_decomposition.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch03

* 3.1 Guerrero's lambda for gas production (season 4), lambda in [-1, 2]
fpload ch03_gas
mata:
real scalar guer(real scalar lam, real colvector x, real scalar m)
{
    real scalar n, ny, j
    real matrix X
    real rowvector mu, sd, rat
    n = rows(x)
    ny = floor(n / m)
    X = colshape(x[|n - ny * m + 1 \ n|], m)'
    mu = colsum(X) :/ m
    sd = sqrt(colsum((X :- mu):^2) :/ (m - 1))
    rat = sd :/ mu:^(1 - lam)
    return(sqrt(variance(rat')) / mean(rat'))
}
real scalar golden(real colvector x, real scalar m)
{
    real scalar a, b, g, c, d, fc, fd
    a = -1
    b = 2
    g = (sqrt(5) - 1) / 2
    c = b - g * (b - a)
    d = a + g * (b - a)
    fc = guer(c, x, m)
    fd = guer(d, x, m)
    while (b - a > 1e-12) {
        if (fc < fd) {
            b = d
            d = c
            fd = fc
            c = b - g * (b - a)
            fc = guer(c, x, m)
        }
        else {
            a = c
            c = d
            fc = fd
            d = a + g * (b - a)
            fd = guer(d, x, m)
        }
    }
    return((a + b) / 2)
}
st_numscalar("lam", golden(st_data(., "y"), 4))
end
pnum sec3_1_gas_lambda gas_lambda lam

* 3.3 Moving averages
fpload ch03_exports
gen double ma5 = (L2.Exports + L.Exports + Exports + F.Exports + F2.Exports) / 5
mata: st_matrix("M", select(st_data(., "ma5"), st_data(., "ma5") :< .))
forvalues j = 1/`=rowsof(M)' {
    pnum sec3_3_exports_ma5 m`j' M[`j',1]
}
fpload ch03_beer
gen double ma2x4 = (L2.Beer / 2 + L.Beer + Beer + F.Beer + F2.Beer / 2) / 4
mata: st_matrix("M", select(st_data(., "ma2x4"), st_data(., "ma2x4") :< .))
forvalues j = 1/`=rowsof(M)' {
    pnum sec3_3_beer_ma2x4 m`j' M[`j',1]
}

* 3.4 Classical additive decomposition of retail employment
fpload ch03_retail
gen double tr = (L6.y / 2 + L5.y + L4.y + L3.y + L2.y + L.y + y + F.y + F2.y + F3.y + F4.y + F5.y + F6.y / 2) / 12
mata: st_matrix("M", select(st_data(., "tr"), st_data(., "tr") :< .))
forvalues j = 1/`=rowsof(M)' {
    pnum sec3_3_retail_ma2x12 m`j' M[`j',1]
    pnum sec3_4_retail_trend m`j' M[`j',1]
}
gen double detr = y - tr
gen month = mod(t - 1, 12) + 1
bysort month: egen double sbar = mean(detr)
sort t
quietly summarize sbar if t <= 12
gen double seas = sbar - r(mean)
forvalues j = 1/12 {
    pnum sec3_4_retail_seasonal s`j' seas[`j']
}
gen double rem = y - tr - seas
mata: st_matrix("M", select(st_data(., "rem"), st_data(., "rem") :< .))
forvalues j = 1/`=rowsof(M)' {
    pnum sec3_4_retail_remainder r`j' M[`j',1]
}

parity_close
