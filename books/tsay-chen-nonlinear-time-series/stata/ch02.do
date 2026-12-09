* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 2 (ch02.do).
clear all
do nts_setup.do
parity_open ch02

capture program drop pkeenan
program define pkeenan
    args id v m
    quietly regress `v' L(1/`m').`v', noconstant
    tempvar f f2
    quietly predict double `f' if e(sample), xb
    quietly gen double `f2' = `f'^2
    quietly regress `v' L(1/`m').`v' `f2', noconstant
    quietly test `f2'
    local df2 = e(df_r)
    local F = r(F) * (`df2' - 1) / `df2'
    pnum `id' F `F' p Ftail(1,`df2'-1,`F') N e(N)
end

capture program drop pthr
program define pthr
    * pthr <id> <names...>: threshold fit, per region the regressors and _cons
    gettoken id 0 : 0
    local names `0'
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local m : word count `names'
    forvalues k = 1/2 {
        forvalues j = 1/`m' {
            local c = (`k'-1)*`m' + `j'
            local nm : word `j' of `names'
            file write pfile "`id',`nm'_r`k'," %21.0g (`b'[1,`c']) "," %21.0g (sqrt(`V'[`c',`c'])) _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* 2.2 copper: AR(12), ARMA(3,2) without a mean, Ljung-Box(10) with 5 df
ldcsv copper
arima copper, ar(1/12) $tight
parima ex2_1_copper_ar12
* from Stata's default start the likelihood is not concave and the iterations stall
* (-230.28 after 100); start from R's estimates (the book's)
matrix a0 = (-.5852, .3070, .6622, 1.5709, .9630, sqrt(.5769))
arima copper, ar(1/3) ma(1/2) noconstant from(a0, copy) $tight
parima ex2_3_copper_arma32
predict double e, residuals
quietly wntestq e, lags(10)
pnum ex2_3_copper_lb Q10 r(stat) p10 chi2tail(5,r(stat))

* 2.2 copper: AR with lags 1, 2, 6, 11, 12 and no constant (R's fixed = c1)
arima copper, ar(1 2 6 11 12) noconstant $tight
parima ex2_1_copper_subset
psc ex2_1_copper_subset_ll e(ll)

* 2.2 copper: TAR(2), threshold variable x(t-1)
threshold copper, threshvar(L.copper) regionvars(L(1/2).copper)
pthr ex2_4_copper_tar L1 L2 cons
matrix T = e(thresholds)
pnum ex2_4_copper_thd thd T[1,2] ssr e(ssr)

* 2.2 London precipitation: Keenan, TAR(4) with delay 4
ldcsv precip
pkeenan ex2_5_precip_keenan precip 4
threshold precip, threshvar(L4.precip) regionvars(L(1/4).precip)
pthr ex2_6_precip_tar L1 L2 L3 L4 cons
matrix T = e(thresholds)
pnum ex2_6_precip_thd thd T[1,2] ssr e(ssr)

* 2.3 Markov switching, simulated data
ldcsv ms_sim
mswitch dr xt, switch(zt L.xt) varswitch
pms ex2_7_ms_sim z1 ar_L1 cons

* 2.3 Markov switching, three states, GDP growth (start: StatsPAI's estimates, see below)
import delimited using "$csv/GDPC1.csv", clear asdouble
gen double g = ln(rgdp) - ln(rgdp[_n-1])
drop in 1
gen t = _n
tsset t
* from its default start mswitch stops at a lower maximum; start it from StatsPAI's
* estimates: per state L1-L3 and the constant, ln sigma, then Stata's (and StatsPAI's)
* transition parameters q_ij = ln(p_i3/p_ij), order p11 p12 p21 p22 p31 p32. StatsPAI
* reaches this maximum (log likelihood 944.80) from 6 of its 20 starts.
global ms3start 1.222406096979017 0.4496670692345833 0.2498337680109172 -0.016785699805403852 0.2778788688800162 0.2893702729445232 -0.11811241542986134 0.004027268156996441 0.2527761111025057 0.13931979069601869 -0.1514875352893732 0.007122056779889001 -7.642924474482005 -5.372348315992008 -4.553246185159873 15.566733195687924 1.5848717557640482 -11.865062958867128 -15.83978564551396 2.278520421641437 15.727485672636666
quietly mswitch dr g, states(3) switch(L(1/3).g) varswitch iterate(0)
matrix b0 = e(b)
local j = 0
foreach v in $ms3start {
    local ++j
    matrix b0[1,`j'] = `v'
}
* p11 and p32 are on the boundary (1e-7): StatsPAI holds them fixed there, and so
* does this run (constraints), else Stata's Hessian is singular.
constraint 11 [p11]_cons = 15.566733195687924
constraint 12 [p32]_cons = 15.727485672636666
mswitch dr g, states(3) switch(L(1/3).g) varswitch from(b0) emiterate(0) ///
    constraints(11 12) difficult tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-10) iterate(20)
pms ex2_8_ms_gdp3 ar_L1 ar_L2 ar_L3 cons

* 2.4 seasonal ARIMA(4,0,2)x(1,0,1)12 for the changes in industrial production
import delimited using "$csv/INDPRO.csv", clear asdouble
gen double dip = value - value[_n-1]
drop in 1
gen t = _n
tsset t
arima dip, ar(1/4) ma(1/2) mar(1,12) mma(1,12) $tight
parima ex2_10_indpro_sarima

* 2.4 LSTAR(8) by nonlinear least squares from the book's estimates
ldcsv adip
forvalues k = 1/8 {
    gen double L`k' = L`k'.adip
}
local lo {cL=.3115624}
local hi {cH=-.3474566}
local sl .6870931 -.4545742 .2301197 .2654436 .2460963 -.2653893 -.2528939 .0281774
local sh -.6539442 .7211033 -.0691959 -.2485699 -.1878756 .3911484 .2913649 .0579544
forvalues k = 1/8 {
    local a : word `k' of `sl'
    local c : word `k' of `sh'
    local lo `lo' + {l`k'=`a'}*L`k'
    local hi `hi' + {h`k'=`c'}*L`k'
}
nl (adip = `lo' + (`hi')/(1 + exp(-{g=2.7217}*(L5 - {th=-.48605})))) if !missing(L8), eps(1e-12) iterate(1000)
* nl puts each named parameter in its own equation: export them by name
tempname b V
matrix `b' = e(b)
matrix `V' = e(V)
local eqs : coleq `b'
forvalues j = 1/`=colsof(`b')' {
    local e : word `j' of `eqs'
    file write pfile "ex2_11_lstar,`e'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
}
file write pfile "ex2_11_lstar,_N," %21.0g (e(N)) "," _n

* 2.4 linear models with interactions of lags
foreach j in 2 3 4 6 7 8 {
    gen double L1x`j' = L1*L`j'
}
foreach j in 1 2 3 7 {
    gen double L4x`j' = L4*L`j'
}
regress adip L1 L2 L3 L4 L6 L7 L8 L1x2 L1x3 L1x4 L1x6 L1x7 L1x8
pex ex2_12_lm1
predict double e1 if e(sample), residuals
quietly wntestq e1, lags(24)
pnum ex2_12_lm1_lb Q24 r(stat) p24 r(p)
regress adip L6 L8 L4 L1 L2 L3 L7 L4x1 L4x2 L4x3 L4x7
pex ex2_12_lm2
predict double e2 if e(sample), residuals
quietly wntestq e2, lags(24)
pnum ex2_12_lm2_lb Q24 r(stat) p24 r(p)

* 2.5 local-level model for the log realized volatility of Alcoa (diffuse level)
import delimited using "$csv/aa_3rv.csv", clear asdouble
gen double lrv = ln(v2)
gen t = _n
tsset t
constraint 1 [lrv]mu = 1
constraint 2 [mu]L.mu = 1
sspace (mu L.mu, state noconstant) (lrv mu, noconstant), constraints(1 2) method(dejong) ///
    technique(nr) nrtolerance(1e-10) tolerance(1e-12)
foreach v in lrv mu {
    local s = sqrt(_b[/var(`v')])
    local nm = cond("`v'" == "lrv", "sd_obs", "sd_level")
    file write pfile "ex2_13_rv_level,`nm'," %21.0g (`s') "," %21.0g (_se[/var(`v')] / (2*`s')) _n
}
file write pfile "ex2_13_rv_level,_N," %21.0g (e(N)) "," _n
psc ex2_13_rv_ll e(ll)

parity_close
