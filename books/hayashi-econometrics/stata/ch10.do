* Hayashi, Econometrics, Chapter 10: cointegration in US money demand (ch10.do).
clear all
do hy_setup.do
parity_open ch10

capture program drop adfbic
program define adfbic
    * adfbic <id> <var> <pmax>: ADF with constant and trend, p by BIC on the common sample
    args id v pmax
    local best = .
    local pbest = 0
    forvalues p = 0/`pmax' {
        if `p' == 0 quietly regress D.`v' L.`v' t if t > `pmax' + 1
        else quietly regress D.`v' L.`v' L(1/`p')D.`v' t if t > `pmax' + 1
        quietly estat ic
        matrix S = r(S)
        if S[1,6] < `best' {
            local best = S[1,6]
            local pbest = `p'
        }
    }
    quietly dfuller `v', trend lags(`pbest')
    local zt = r(Zt)
    if `pbest' == 0 quietly regress D.`v' L.`v' t
    else quietly regress D.`v' L.`v' L(1/`pbest')D.`v' t
    pnum `id' stat `zt' lags `pbest' b_lag _b[L.`v'] se_lag _se[L.`v']
end

import delimited using "$csv/moneydemand.csv", clear asdouble
gen t = _n
tsset t
gen double mp = log_m1 - log_p
gen double y = log_nnp
gen double R = interest_rate
psum sec10_5_summ mp y R

adfbic sec10_5_ur_mp mp 11
adfbic sec10_5_ur_y y 11
adfbic sec10_5_ur_R R 11

regress mp y R
pex sec10_5_ols
predict double e, resid
dfuller e, noconstant lags(1)
psc sec10_5_eg r(Zt)

gen double dy = D.y
gen double dR = D.R
newey mp y R F2.dy F.dy dy L.dy L2.dy F2.dR F.dR dR L.dR L2.dR, lag(2)
pex sec10_5_dols

vecrank mp y R, lags(2) trend(constant)
matrix TR = e(trace)
matrix LA = e(lambda)
pnum sec10_5_trace trace0 TR[1,1] trace1 TR[1,2] trace2 TR[1,3] lambda1 LA[1,1] lambda2 LA[1,2] lambda3 LA[1,3]

vec mp y R, lags(2) rank(1) trend(constant)
psc sec10_5_vec_ll e(ll)
pex sec10_5_vec_mp, eq(D_mp)
pex sec10_5_vec_y, eq(D_y)
pex sec10_5_vec_R, eq(D_R)
matrix B = e(beta)
matrix VB = e(V_beta)
matrix list B
file write pfile "sec10_5_beta,y," %21.0g (B[1,2]) "," %21.0g (sqrt(VB[2,2])) _n
file write pfile "sec10_5_beta,R," %21.0g (B[1,3]) "," %21.0g (sqrt(VB[3,3])) _n
file write pfile "sec10_5_beta,_N," %21.0g (e(N)) "," _n

parity_close
