* Zivot, Chapter 5 (ch05.do): descriptive statistics of MSFT and S&P 500 returns.
clear all
do zcf_setup.do
parity_open ch05

capture program drop pshape
program define pshape
    * pshape <id>: mean, variance, sd, skewness, excess kurtosis of R_MSFT and R_SP500
    args id
    local args
    foreach v in MSFT SP500 {
        quietly summarize R_`v', detail
        local args `args' mean_`v' `r(mean)' var_`v' `r(Var)' sd_`v' `r(sd)' skew_`v' `r(skewness)' ekurt_`v' `=r(kurtosis)-3'
    }
    pnum `id' `args'
end

* monthly simple returns, 1998-02 to 2012-05
zprices msft sp500, monthly from(1998m1) to(2012m5)
zret MSFT SP500

quietly count if R_MSFT <= 0
psc ex5_1_fhat0 r(N)/_N

* type-7 quantiles, median, IQR, historical VaR
local args
local iqr
local var
foreach v in MSFT SP500 {
    mata: x = st_data(., "R_`v'")
    foreach c in min p25 p50 p75 max p1 p5 {
        if "`c'" == "min" local p = 0
        else if "`c'" == "max" local p = 1
        else local p = real(substr("`c'", 2, .))/100
        mata: st_local("q", strofreal(q7(x, `p'), "%21.0g"))
        local args `args' `c'_`v' `q'
        local `c'`v' = `q'
    }
    local iqr `iqr' iqr_`v' `=`p75`v''-`p25`v'''
    local var `var' var01_`v' `=-100000*`p1`v''' var05_`v' `=-100000*`p5`v'''
}
pnum ex5_1_quant `args'
pnum ex5_1_iqr `iqr'
pnum ex5_1_var `var'

pshape ex5_1_shape_m

* autocorrelations of monthly MSFT returns
quietly corrgram R_MSFT, lags(5)
matrix A = r(AC)
pnum ex5_2_acf_m ac1 A[1,1] ac2 A[1,2] ac3 A[1,3] ac4 A[1,4] ac5 A[1,5]

* covariance and correlation
quietly correlate R_SP500 R_MSFT, covariance
local cov = r(cov_12)
local vm = r(Var_2)
local vs = r(Var_1)
quietly correlate R_SP500 R_MSFT
pnum ex5_3_cov_m cov `cov' cor r(rho) var_MSFT `vm' var_SP500 `vs'

* cross-lag correlations (R's acf of the bivariate series: divisor n, full-sample means)
quietly summarize R_MSFT
gen double xm = R_MSFT - r(mean)
quietly summarize R_SP500
gen double xs = R_SP500 - r(mean)
gen double p11 = xm*xm
gen double p22 = xs*xs
gen double p12 = xm*xs
gen double l11 = F.xm*xm
gen double l12 = F.xm*xs
gen double l21 = F.xs*xm
gen double l22 = F.xs*xs
foreach v in p11 p22 p12 l11 l12 l21 l22 {
    quietly summarize `v'
    local `v' = r(sum)
}
local d = sqrt(`p11'*`p22')
pnum ex5_3_xcorr c0_12 `p12'/`d' c1_11 `l11'/`p11' c1_12 `l12'/`d' c1_21 `l21'/`d' c1_22 `l22'/`p22'

* rolling 24-month means, sds and correlations: ranges over the windows
mata:
X = st_data(., ("R_MSFT", "R_SP500"))
n = rows(X); w = 24; k = n - w + 1
M = J(k, 2, .); S = J(k, 2, .); C = J(k, 1, .)
for (i = 1; i <= k; i++) {
    Z = X[|i, 1 \ i + w - 1, 2|]
    V = variance(Z)
    M[i, .] = mean(Z)
    S[i, .] = sqrt(diagonal(V))'
    C[i] = V[1, 2] / sqrt(V[1, 1] * V[2, 2])
}
f = "%21.0g"
a = "mumin_MSFT " + strofreal(colmin(M)[1], f) + " mumax_MSFT " + strofreal(colmax(M)[1], f)
a = a + " sdmin_MSFT " + strofreal(colmin(S)[1], f) + " sdmax_MSFT " + strofreal(colmax(S)[1], f)
a = a + " mumin_SP500 " + strofreal(colmin(M)[2], f) + " mumax_SP500 " + strofreal(colmax(M)[2], f)
a = a + " sdmin_SP500 " + strofreal(colmin(S)[2], f) + " sdmax_SP500 " + strofreal(colmax(S)[2], f)
a = a + " rhomin " + strofreal(min(C), f) + " rhomax " + strofreal(max(C), f) + " nwin " + strofreal(k)
st_local("args", a)
end
pnum ex5_4_roll `args'

* daily simple returns, 1998-01-05 to 2012-05-31
zprices msft sp500, dfrom(1998-01-01) dto(2012-05-31)
zret MSFT SP500
pshape ex5_1_shape_d
local args
foreach v in MSFT SP500 {
    quietly summarize R_`v'
    local args `args' mean20_`v' `=20*r(mean)' sd20_`v' `=sqrt(20)*r(sd)'
}
pnum ex5_1_scale `args'
quietly corrgram R_MSFT, lags(5)
matrix A = r(AC)
pnum ex5_2_acf_d ac1 A[1,1] ac2 A[1,2] ac3 A[1,3] ac4 A[1,4] ac5 A[1,5]
quietly correlate R_SP500 R_MSFT, covariance
local cov = r(cov_12)
local vm = r(Var_2)
local vs = r(Var_1)
quietly correlate R_SP500 R_MSFT
pnum ex5_3_cov_d cov `cov' cor r(rho) var_MSFT `vm' var_SP500 `vs'

parity_close
