* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 15 -- estimation of dynamic causal effects (ch15.do). R's three
* HAC estimators: vcovHAC() is qshac.ado (Mata); NeweyWest(lag = L,
* prewhite = F) is newey, lag(L) without the N/(N-K) factor (hc0.ado), and
* with adjust = T plain newey; the automatic lag is nwbw.ado. Simulated
* data are the ones ch15_dynamic_causal_effects.py writes to $hk/sim.
clear all
do hk_setup.do
parity_open ch15

import delimited "$hk/FrozenJuice.csv", asdouble clear
gen t = tm(1950m1) + _n - 1
format t %tm
tsset t
gen double lp = ln(price/ppi)
gen double pctc = 100*D.lp
gen double dfdd = D.fdd
forvalues k = 1/18 {
    gen double fdd`k' = L`k'.fdd
}
forvalues k = 1/18 {
    gen double dfdd`k' = L`k'.dfdd
}
gen month = month(dofm(t))

* 15.1 and 15.3 with vcovHAC
regress pctc fdd
qshac
pex sec15_1_SR
regress pctc fdd fdd1-fdd6
qshac
pex sec15_1_DLM
regress pctc dfdd dfdd1-dfdd5 fdd6
qshac
pex sec15_3_cum

* 15.6 distributed lags with 18 lags, Newey-West with 7 and 14 lags
newey pctc fdd fdd1-fdd18, lag(7)
hc0
pex sec15_6_DM
newey pctc dfdd dfdd1-dfdd17 fdd18, lag(7)
hc0
pex sec15_6_CM1
newey pctc dfdd dfdd1-dfdd17 fdd18, lag(14)
hc0
pex sec15_6_CM1_14
newey pctc i.month dfdd dfdd1-dfdd17 fdd18, lag(7)
hc0
pex sec15_6_CM2
testparm i.month
psc sec15_6_F_season r(F)
regress pctc dfdd dfdd1-dfdd17 fdd18 if tin(1950m1, 1966m12)
pex sec15_6_CM1950
regress pctc dfdd dfdd1-dfdd17 fdd18 if tin(1967m1, 1983m12)
pex sec15_6_CM1967
regress pctc dfdd dfdd1-dfdd17 fdd18 if tin(1984m1, 2000m12)
pex sec15_6_CM1984

* QLR: break dummy and its interactions with the 19 FDD terms
gen double tdec = 1950 + (_n - 1)/12
local fd fdd fdd1 fdd2 fdd3 fdd4 fdd5 fdd6 fdd7 fdd8 fdd9 fdd10 fdd11 fdd12 fdd13 fdd14 fdd15 fdd16 fdd17 fdd18
scalar qlr = 0
scalar qdate = .
forvalues i = `=round(612/100*15)'/`=round(612/100*85)' {
    scalar tau = tdec[`i']
    capture drop D D_*
    gen double D = tdec > scalar(tau)
    foreach v of local fd {
        gen double D_`v' = D*`v'
    }
    quietly newey pctc D `fd' D_*, lag(7)
    hc0
    quietly test D D_fdd D_fdd1 D_fdd2 D_fdd3 D_fdd4 D_fdd5 D_fdd6 D_fdd7 D_fdd8 D_fdd9 D_fdd10 D_fdd11 D_fdd12 D_fdd13 D_fdd14 D_fdd15 D_fdd16 D_fdd17 D_fdd18
    if r(F) > scalar(qlr) {
        scalar qlr = r(F)
        scalar qdate = scalar(tau)
    }
}
pnum sec15_6_qlr QLR scalar(qlr) date scalar(qdate)

* 15.4 HAC standard error by hand and with newey (adjust = T), lag m - 1 = 2
import delimited "$hk/sim/ch15_hac.csv", asdouble case(preserve) clear
gen t = _n
tsset t
regress Y X
predict double res, residuals
quietly summarize X
gen double xd = X - r(mean)
gen double v = xd*res
gen double a = xd^2*res^2
gen double c = xd^2
quietly summarize a
scalar A = r(sum)
quietly summarize c
scalar C = r(sum)
scalar N = _N
scalar var_b = 1/N*(1/(N - 2)*A)/(1/N*C)^2
scalar m = floor(0.75*N^(1/3))
gen double v2 = v^2
quietly summarize v2
scalar vv = r(sum)
scalar f = 1
forvalues j = 1/`=m - 1' {
    gen double vl`j' = v*L`j'.v
    quietly summarize vl`j'
    scalar f = f + 2*(m - `j')/m*r(sum)/vv
}
psc sec15_4_by_hand sqrt(var_b*f)
newey Y X, lag(`=m - 1')
pex sec15_4_nw

* 15.5 the simulated distributed-lag data
import delimited "$hk/sim/ch15_dlm.csv", asdouble case(preserve) clear
gen t = _n
tsset t
gen double X1 = L.X
gen double X2 = L2.X
gen double Y1 = L.Y
regress Y X X1
nwbw
newey Y X X1, lag(`r(lag)')
pex sec15_5_dlm
regress Y Y1 X X1 X2
pex sec15_5_adl
pnum sec15_5_effects beta1 _b[X] beta2 _b[X1]+_b[X]*_b[Y1]
gen double Yq = Y - 0.5*Y1
gen double Xq = X - 0.5*X1
gen double X1q = X1 - 0.5*X2
regress Yq Xq X1q
pex sec15_5_iGLS
rename (Y X X1) (Y_t X_t X_l1)
keep if t >= 2
prais Y_t X_t X_l1, corc
pex sec15_5_corc
* at the default tolerance arima stops slightly short of the maximum;
* tsfine.ado takes the last steps with accurate derivatives
tsfine arima Y_t X_t X_l1, ar(1)
pnum sec15_5_ml X_t _b[Y_t:X_t] X_l1 _b[Y_t:X_l1] intercept _b[Y_t:_cons] phi _b[ARMA:L.ar] sigma2 _b[sigma:_cons]^2

parity_close
