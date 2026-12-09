* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 7 (ch07.do).
clear all
do ts_setup.do
do tsml.do
parity_open ch07

capture program drop prm
program define prm
    * prm <id> <mu> <sigma> [nu]: the book's RMeasure, VaR and ES at 95% and 99%
    args id mu s nu
    foreach p in 0.95 0.99 {
        local k = round(`p'*100)
        if "`nu'" == "" {
            local q = invnormal(`p')
            pnum `id' VaR`k' `mu'+`q'*`s' ES`k' `mu'+normalden(`q')*`s'/(1-`p')
        }
        else {
            local c = sqrt((`nu'-2)/`nu')
            local q = invt(`nu',`p')*`c'
            local d = tden(`nu',`q'/`c')/`c'
            pnum `id' VaR`k' `mu'+`q'*`s' ES`k' `mu'+`s'*`d'/(1-`p')*((`nu'-2)+`q'^2)/(`nu'-1)
        }
    }
end

import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double xt = -ln(return+1)
gen t = _n
tsset t
local T = _N

* 7.4 empirical quantiles (R type 7) and expected shortfall
sort xt
foreach p in 0.9 0.95 0.99 0.999 {
    local h = (`T'-1)*`p' + 1
    local lo = floor(`h')
    local q = xt[`lo'] + (`h'-`lo')*(xt[`lo'+1]-xt[`lo'])
    local k = subinstr("`p'", "0.", "", 1)
    if "`k'" == "9" local k 90
    pnum sec7_4_quantiles q`k' `q'
}
quietly summarize xt in 2390/2515
pnum sec7_4_quantiles es95 r(mean)
sort t

* 7.3 GARCH(1,1), normal: forecasts and risk measures
arch xt, arch(1) garch(1) $tight
parch sec7_3_garch
local mu = _b[_cons]
tsappend, add(15)
predict double h, variance dynamic(`=`T'+1')
pnum sec7_3_forecast sd1 sqrt(h[`T'+1]) sd2 sqrt(h[`T'+2]) sd3 sqrt(h[`T'+3])
prm sec7_3_risk `mu' sqrt(h[`T'+1])
pnum sec7_3_var_sp VaR95 `mu'+invnormal(0.95)*sqrt(h[`T'+1]) VaR99 `mu'+invnormal(0.99)*sqrt(h[`T'+1])
quietly summarize h if t > `T'
local pvar = r(sum)
pnum sec7_3_15day pmean 15*`mu' pvar `pvar' pstd sqrt(`pvar')
prm sec7_3_15day 15*`mu' sqrt(`pvar')
drop h

* standardised Student t
arch xt, arch(1) garch(1) distribution(t) $tight
parch sec7_3_garch_t
local mu = _b[_cons]
local nu = e(tdf)
predict double h, variance dynamic(`=`T'+1')
pnum sec7_3_forecast_t sd1 sqrt(h[`T'+1]) sd2 sqrt(h[`T'+2]) sd3 sqrt(h[`T'+3])
prm sec7_3_risk_t `mu' sqrt(h[`T'+1]) `nu'

* 7.5 quantile regression of the loss on volatility and the VIX
import delimited using "$csv/d-ibm-rq.csv", clear asdouble
replace vix = vix/100
qreg nibm vol vix, quantile(0.95)
pex sec7_5_qreg95
qreg nibm vol vix, quantile(0.99)
pex sec7_5_qreg99

* 7.2 RiskMetrics: IGARCH(1,1) without mean or variance constant (RMfit.R)
capture program drop prmfit
program define prmfit
    * prmfit <id> <var>: fit, then RMfit's one-step volatility, VaR and ES
    args id v
    preserve
    constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1
    constraint 2 [ARCH]_cons = 0
    arch `v', noconstant arch(1) garch(1) constraints(1 2) $tight
    pex `id', eq(ARCH)
    local T = _N
    tsappend, add(1)
    predict double h_rm, variance dynamic(`=`T'+1')
    local s = sqrt(h_rm[`T'+1])
    pnum `id'_risk Vpred `s'
    foreach p in 0.95 0.99 0.999 {
        local k = subinstr("`p'", "0.", "", 1)
        pnum `id'_risk VaR`k' invnormal(`p')*`s' ES`k' normalden(invnormal(`p'))*`s'/(1-`p')
    }
    restore
end
import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double ibm = ln(return+1)*100
gen t = _n
tsset t
prmfit sec7_2_rm_ibm ibm
import delimited using "$csv/d-useu0111.csv", clear asdouble
gen double rt = ln(rate) - ln(rate[_n-1])
drop in 1
gen t = _n
tsset t
prmfit sec7_2_rm_eu rt

* 7.6 Hill estimator (Hill.R) of the returns in percent and of the losses, q = 110
import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double r = ln(return+1)*100
gen double loss = -r
local T = _N
local q = 110
local ist = `T' - `q'
foreach v in r loss {
    sort `v'
    gen double l`v' = ln(`v')
    quietly summarize l`v' in `=`ist'+1'/`T'
    local h = r(sum)/`q' - l`v'[`ist']
    local id = cond("`v'" == "r", "sec7_6_hill_ibm", "sec7_6_hill_loss")
    pnum `id' xi `h' se sqrt(`h'^2/`q')
}

* 7.7 GEV of the maxima of blocks of 21 days of the loss in percent (evir gev):
* mlexp from moment start values, then the 12-block return level and the
* VaR with the book's extremal index 0.72 (evtVaR)
import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double x = -ln(return+1)*100
gen blk = ceil(_n/21)
collapse (max) m = x, by(blk)
quietly summarize m
local s0 = r(sd)*sqrt(6)/_pi
local m0 = r(mean) - 0.5772*`s0'
mlexp (-ln({sig}) - (1+1/{xi})*ln(1+{xi}*(m-{mu})/{sig}) - (1+{xi}*(m-{mu})/{sig})^(-1/{xi})), from(xi=0.1 sig=`s0' mu=`m0') $tight
tsml_repost
pex sec7_7_gev
local xi = _b[xi]
local sg = _b[sig]
local mu = _b[mu]
pnum sec7_7_gev_risk rlevel12 `mu'-`sg'/`xi'*(1-(-ln(1-1/12))^(-`xi')) VaR99 `mu'-`sg'/`xi'*(1-(-21*0.72*ln(0.99))^(-`xi'))

* extremal index, blocks estimator (evir exindex) at threshold 0.01, blocks of 10
import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double x = -ln(return+1)
local n = _N
gen byte e = x > 0.01
quietly count if e
local N = r(N)
gen blk = ceil(_n/10)
collapse (max) e, by(blk)
local b = _N
quietly count if e
local K = r(N)
pnum sec7_7_exindex theta ln(1-`K'/`b')/(10*ln(1-`N'/`n')) N `N' K `K' b `b'

* 7.8 GPD of the excesses of the loss over 0.01 (evir gpd) and riskmeasures
import delimited using "$csv/d-ibm-0110.csv", clear asdouble
gen double x = -ln(return+1)
local n = _N
keep if x > 0.01
gen double y = x - 0.01
quietly summarize y
mlexp (-ln({beta}) - (1+1/{xi})*ln(1+{xi}*y/{beta})), from(xi=0.1 beta=`r(sd)') $tight
tsml_repost
pex sec7_8_gpd
local xi = _b[xi]
local be = _b[beta]
local Nu = _N
foreach p in 0.95 0.99 {
    local k = round(`p'*100)
    local q = 0.01 + `be'/`xi'*((`n'/`Nu'*(1-`p'))^(-`xi') - 1)
    pnum sec7_8_gpd_risk VaR`k' `q' ES`k' `q'/(1-`xi')+(`be'-`xi'*0.01)/(1-`xi')
}

parity_close
